"""
MetaboliteAssayAdapter — reads metabolite_assays_table entries from paperconfig.yaml
files and emits:
  - MetaboliteAssay nodes (one per Experiment x metric_type)
  - publication_has_metabolite_assay edges (Publication -> MetaboliteAssay)
  - experiment_has_metabolite_assay edges (Experiment -> MetaboliteAssay)
  - metabolite_assay_belongs_to_organism edges (MetaboliteAssay -> OrganismTaxon)
  - assay_quantifies_metabolite edges (MetaboliteAssay -> Metabolite, value_kind=numeric)
  - assay_flags_metabolite edges (MetaboliteAssay -> Metabolite, value_kind=boolean)

Sibling of observations_adapter.py — follows the same structural pattern.

Phase 2 of the metabolite scaffold. Reads <stem>_resolved.csv (written by step 6,
build_kegg_metabolism_xrefs.py) to get pre-resolved metabolite_id per row. Falls back
to source CSV if no resolved file is present (in which case all rows resolve to
empty metabolite_id and emit no measurement edges).
"""
from __future__ import annotations

import logging
import re
import statistics
from pathlib import Path
from typing import Iterator

import json

import pandas as pd
import yaml

from multiomics_kg.utils.controlled_vocab import VOCAB
from multiomics_kg.utils.paperconfig_utils import (
    load_paperconfig,
    load_all_paperconfigs,
    get_paper_name,
    get_experiments,
    iter_metabolite_assays_tables,
)

logger = logging.getLogger(__name__)

DEFAULT_NULL_VALUES = {"nd", "ND", "n.d.", "NA", "N/A"}
DEFAULT_MISSING_VALUES = {""}

# PDF-extracted publication metadata cache. omics_adapter populates DOIs here
# when a paperconfig doesn't declare `publication.doi`; we read the same cache
# so the metabolite_assay adapter resolves DOIs identically (otherwise our
# experiment_id formula won't match what omics_adapter built — see Capovilla
# 2023, which has no `doi:` field but a PDF-extracted DOI).
_PDF_EXTRACTION_CACHE = Path(__file__).parent.parent.parent / "cache" / "pdf_extraction_cache.json"


def _resolve_doi(config: dict) -> str:
    pub = config.get("publication") or {}
    doi = pub.get("doi") or ""
    if doi:
        return doi
    pdf_path = pub.get("papermainpdf") or ""
    if pdf_path and _PDF_EXTRACTION_CACHE.exists():
        try:
            with open(_PDF_EXTRACTION_CACHE) as f:
                cache = json.load(f)
        except Exception:
            return ""
        return (cache.get(pdf_path) or {}).get("publication", {}).get("doi", "") or ""
    return ""

_EMBEDDED_PATTERN = re.compile(
    r"^\s*([0-9.+\-eE]+)\s*\(\s*([0-9.+\-eEnNaA/]+)\s*\)\s*,\s*n\s*=\s*(\d+)\s*$"
)


# R5 two-state strings (paperconfig keeps "true"/"false"; the graph carries the pair).
RANKABLE = {"true": "rankable", "false": "not_rankable"}
FLAG_VALUE = {"true": "detected", "false": "not_detected"}  # mirrors detection_status


def _rankable(raw, where: str) -> str:
    key = str(raw).strip().lower()
    if key not in RANKABLE:
        raise ValueError(f"{where}: rankable must be 'true' or 'false' in the paperconfig, got {raw!r}")
    return RANKABLE[key]


def _clean_str(value) -> str:
    """Sanitize string for BioCypher CSV output (CLAUDE.md convention)."""
    if value is None:
        return ""
    if not isinstance(value, str):
        return str(value)
    return value.replace("'", "\u2019").replace("|", ",")


def _make_metabolite_assay_id(
    doi: str, paper_name: str, entry_key: str, metric_type: str
) -> str:
    """MetaboliteAssay node ID: metabolite_assay:{doi_short}:{entry_key}:{metric_type}."""
    if doi:
        doi_short = doi.rstrip("/").rsplit("/", 1)[-1]
    else:
        doi_short = re.sub(r"[^a-z0-9]+", "_", paper_name.lower()).strip("_")
    return f"metabolite_assay:{doi_short}:{entry_key}:{metric_type}"


def _resolve_csv_path(csv_path: str) -> tuple[Path, bool]:
    """Probe for <stem>_resolved.csv (written by step 6).

    Returns (path_to_use, is_resolved). If no _resolved.csv exists, returns
    the source path with is_resolved=False (caller will see no metabolite_id
    column and emit no measurement edges).
    """
    p = Path(csv_path)
    resolved = p.with_name(p.stem + "_resolved.csv")
    if resolved.exists():
        return resolved, True
    return p, False


def _aggregate_replicates(
    raw_values,
    null_values: set[str],
    missing_values: set[str],
) -> tuple[float, float, int, int, list[float], str]:
    """Aggregate replicate cells into (mean, sd, n_replicates, n_non_zero, replicate_values, detection_status).

    null_values  → treated as 0.0 (not-detected, counted in n_replicates).
    missing_values → row excluded from aggregation entirely.
    Anything else → coerced to float; non-numeric cells are skipped.
    """
    parsed: list[float] = []
    for v in raw_values:
        if v is None or (isinstance(v, float) and pd.isna(v)):
            s = ""
        else:
            s = str(v).strip()
        if s in missing_values:
            continue
        if s in null_values:
            parsed.append(0.0)
            continue
        try:
            parsed.append(float(s))
        except (TypeError, ValueError):
            # Bad cell — treat as missing (skip)
            continue

    n_replicates = len(parsed)
    if n_replicates == 0:
        return 0.0, 0.0, 0, 0, [], "not_detected"
    n_non_zero = sum(1 for x in parsed if x != 0.0)
    mean = statistics.fmean(parsed)
    sd = statistics.stdev(parsed) if n_replicates >= 2 else 0.0

    if n_non_zero == 0:
        det = "not_detected"
    elif n_non_zero == n_replicates:
        det = "detected"
    else:
        det = "sporadic"

    return mean, sd, n_replicates, n_non_zero, parsed, det


def _compute_embedded(
    cell, total_replicates: int,
) -> tuple[float, float, int, int, list[float], str]:
    """Aggregate one embedded 'mean (sd), n=N' cell into the edge-property tuple.

    n_replicates is taken from the paperconfig's `total_replicates` (e.g. 3 for
    Biller 2022 S7 "out of 3 biological replicates"). n_non_zero comes from the
    parsed `n=N` (replicates above LOD). When `total_replicates` is missing/0
    (legacy configs), falls back to parsed n — detection_status will then be
    "detected" for every parsed cell (lossy).

    Empty / unparseable cells return n_replicates=0 so the caller's existing
    `if n_rep == 0: continue` skip path drops the row without emitting an edge.
    """
    parsed = parse_embedded_mean_sd_n(cell)
    if parsed is None:
        return 0.0, 0.0, 0, 0, [], "not_detected"
    mean, sd, n_nz = parsed
    n_rep = int(total_replicates) if total_replicates and total_replicates > 0 else n_nz
    if n_rep == 0:
        det = "not_detected"
    elif n_nz == 0:
        det = "not_detected"
    elif n_nz >= n_rep:
        det = "detected"
    else:
        det = "sporadic"
    return mean, sd, n_rep, n_nz, [], det


def parse_embedded_mean_sd_n(cell) -> tuple[float, float, int] | None:
    """Parse cells like '0.00054 (8.8e-05), n=2' or 'nd'.

    Returns (mean, sd, n) or None for empty/unparseable cells. 'nd'/'ND' → (0,0,0).
    Non-numeric sd (e.g. 'NA') → 0.0.
    """
    if cell is None or (isinstance(cell, float) and pd.isna(cell)):
        return None
    s = str(cell).strip()
    if not s:
        return None
    if s.lower() in {"nd", "n.d."}:
        return 0.0, 0.0, 0
    m = _EMBEDDED_PATTERN.match(s)
    if not m:
        return None
    mean = float(m.group(1))
    try:
        sd = float(m.group(2))
    except ValueError:
        sd = 0.0
    n = int(m.group(3))
    return mean, sd, n


class MetaboliteAssayAdapter:
    """Adapter for one paperconfig's metabolite_assays_table entries."""

    def __init__(self, config_file: str, test_mode: bool = False):
        self.config_file = config_file
        self.test_mode = test_mode
        self.config = load_paperconfig(Path(config_file))
        self.paper_name = get_paper_name(self.config, fallback_path=Path(config_file))
        self.doi = _resolve_doi(self.config)
        self._entries = list(iter_metabolite_assays_tables(self.config))
        # Populated by MultiMetaboliteAssayAdapter from cyanobacteria_genomes.csv.
        # Maps OrganismTaxon preferred_name → `insdc.gcf:<GCF_accession>` node ID.
        self._organism_lookup: dict[str, str] = {}

    def _denormalized_fields(self, experiment: dict) -> dict:
        """Denormalized parent-Experiment block on every MetaboliteAssay node.

        Mirrors ObservationsAdapter._denormalized_fields. compartment defaults
        to whole_cell when the Experiment doesn't declare one.
        """
        def _as_list(v):
            if v is None:
                return []
            if isinstance(v, str):
                return [_clean_str(v)] if v else []
            return [_clean_str(x) for x in v]

        return {
            "organism_name": _clean_str(experiment.get("organism", "")),
            "publication_doi": _clean_str(self.doi),
            "compartment": _clean_str(experiment.get("compartment", "whole_cell") or "whole_cell"),
            "omics_type": _clean_str(experiment.get("omics_type", "METABOLOMICS")),
            "treatment_type": _as_list(experiment.get("treatment_type", [])),
            "background_factors": _as_list(experiment.get("background_factors", [])),
            "treatment": _clean_str(experiment.get("treatment_condition", "")),
            "light_condition": _clean_str(experiment.get("light_condition", "")),
            "experimental_context": _clean_str(experiment.get("experimental_context", "")),
        }

    def get_nodes(self) -> Iterator[tuple]:
        """Emit MetaboliteAssay nodes — one per (entry × metric_type)."""
        experiments = get_experiments(self.config)
        for entry_key, entry in self._entries:
            exp_key = entry.get("experiment")
            if not exp_key or exp_key not in experiments:
                logger.warning(
                    f"metabolite_assays_table '{entry_key}' references unknown "
                    f"experiment '{exp_key}' — skipping"
                )
                continue
            exp = experiments[exp_key]
            denorm = self._denormalized_fields(exp)
            organism = entry.get("organism") or exp.get("organism") or ""

            for assay in entry.get("assays", []):
                metric_type = assay.get("metric_type", "")
                value_kind = assay.get("value_kind", "")
                if not metric_type or not value_kind:
                    logger.warning(
                        f"assay in '{entry_key}' missing metric_type or value_kind — skipping"
                    )
                    continue
                node_id = _make_metabolite_assay_id(self.doi, self.paper_name, entry_key, metric_type)
                experiment_id = (
                    f"{self.doi}_{exp_key}" if self.doi else f"{self.paper_name}_{exp_key}"
                )
                props = {
                    "name": _clean_str(assay.get("name", metric_type)),
                    "experiment_id": _clean_str(experiment_id),
                    "metric_type": _clean_str(metric_type),
                    "value_kind": _clean_str(value_kind),
                    "unit": _clean_str(assay.get("unit", "")),
                    "rankable": _rankable(assay.get("rankable", "false"), f"{entry_key}/{metric_type}"),
                    "aggregation_method": _clean_str(
                        assay.get("aggregation_method")
                        or entry.get("aggregation_method", "mean_across_replicates")
                    ),
                    "field_description": _clean_str(assay.get("field_description", "")),
                    **denorm,
                }
                yield node_id, "metabolite_assay", props

    def get_edges(self) -> Iterator[tuple]:
        """Emit measurement + binding edges per (assay, metabolite, condition)."""
        experiments = get_experiments(self.config)
        for entry_key, entry in self._entries:
            exp_key = entry.get("experiment")
            if not exp_key or exp_key not in experiments:
                continue
            csv_str = entry.get("filename", "")
            if not csv_str:
                continue
            csv_path, is_resolved = _resolve_csv_path(csv_str)
            if not csv_path.exists():
                logger.warning(f"metabolite_assays_table CSV not found: {csv_path}")
                continue
            try:
                df = pd.read_csv(csv_path, dtype=str, keep_default_na=False)
            except Exception as e:
                logger.warning(f"Cannot read {csv_path}: {e}")
                continue

            if not is_resolved:
                logger.warning(
                    f"metabolite_assays_table '{entry_key}': no _resolved.csv next to "
                    f"{csv_path} — run step 6 (prepare_data.sh --steps 6 --force). "
                    f"Skipping measurement edges."
                )
                # Still emit binding edges so MetaboliteAssay nodes aren't orphans
                for assay in entry.get("assays", []):
                    metric_type = assay.get("metric_type", "")
                    if not metric_type:
                        continue
                    assay_node_id = _make_metabolite_assay_id(
                        self.doi, self.paper_name, entry_key, metric_type
                    )
                    yield from self._emit_binding_edges(assay_node_id, exp_key, entry)
                continue

            null_values = set(entry.get("null_values") or DEFAULT_NULL_VALUES)
            missing_values = set(entry.get("missing_values") or DEFAULT_MISSING_VALUES)

            for assay in entry.get("assays", []):
                metric_type = assay.get("metric_type", "")
                value_kind = assay.get("value_kind", "")
                if not metric_type or not value_kind:
                    continue
                assay_node_id = _make_metabolite_assay_id(
                    self.doi, self.paper_name, entry_key, metric_type
                )

                if value_kind == "numeric":
                    yield from self._emit_numeric_edges(
                        df, entry, assay, assay_node_id, null_values, missing_values,
                        csv_path=csv_path,
                    )
                elif value_kind == "boolean":
                    yield from self._emit_boolean_edges(df, entry, assay, assay_node_id, csv_path=csv_path)

                yield from self._emit_binding_edges(assay_node_id, exp_key, entry)

    def _emit_numeric_edges(
        self, df, entry, assay, assay_node_id, null_values, missing_values, csv_path=None,
    ):
        sample_cols_block = assay.get("sample_columns", [])
        drop_undetected = bool(entry.get("drop_undetected", False))
        cell_format = entry.get("cell_format", "numeric")
        # total_replicates is required when cell_format=embedded_mean_sd_n; the
        # validator enforces this. Falls back to parsed n when missing (lossy).
        total_replicates = int(assay.get("total_replicates") or 0)
        for row_idx, row in df.iterrows():
            primary = str(row.get("metabolite_id", "") or "").strip()
            if not primary:
                continue
            sa = str(row.get("stereo_assignment", "") or "").strip()
            if not sa:
                raise ValueError(
                    f"{csv_path}: row {row_idx} resolved to {primary} without "
                    "stereo_assignment — re-run prepare_data step 6"
                )
            for sc_idx, sc in enumerate(sample_cols_block):
                rcols = sc.get("replicate_columns") or []
                if not rcols:
                    continue
                if cell_format == "embedded_mean_sd_n":
                    mean, sd, n_rep, n_nz, vals, det = _compute_embedded(
                        row.get(rcols[0], ""), total_replicates,
                    )
                else:
                    raw_values = [row.get(c, "") for c in rcols]
                    mean, sd, n_rep, n_nz, vals, det = _aggregate_replicates(
                        raw_values, null_values=null_values, missing_values=missing_values,
                    )
                if n_rep == 0:
                    continue  # all-missing → no edge regardless of policy
                if drop_undetected and det == "not_detected":
                    continue
                cond_label = _clean_str(sc.get("condition_label", ""))
                edge_id = f"{assay_node_id}|{primary}|{sc_idx}|{row_idx}"
                props = {
                    "metric_type": _clean_str(assay.get("metric_type", "")),
                    "condition_label": cond_label,
                    "time_point": _clean_str(sc.get("time_point", "")),
                    "time_point_order": int(sc.get("time_point_order") or 0),
                    "time_point_hours": float(sc.get("time_point_hours", -1.0) or -1.0),
                    "value": float(mean),
                    "value_sd": float(sd),
                    "n_replicates": int(n_rep),
                    "n_non_zero": int(n_nz),
                    # BioCypher's _write_array_string joins items without coercion;
                    # array properties must be pre-stringified. neo4j-admin parses
                    # them back to floats per the schema's `float[]` type.
                    "replicate_values": [str(v) for v in vals],
                    "detection_status": det,
                    "stereo_assignment": VOCAB.check("Assay_quantifies_metabolite", "stereo_assignment", sa),
                }
                yield edge_id, assay_node_id, primary, "assay_quantifies_metabolite", props

    def _emit_boolean_edges(self, df, entry, assay, assay_node_id, csv_path=None):
        sample_cols_block = assay.get("sample_columns", [])
        for row_idx, row in df.iterrows():
            primary = str(row.get("metabolite_id", "") or "").strip()
            if not primary:
                continue
            sa = str(row.get("stereo_assignment", "") or "").strip()
            if not sa:
                raise ValueError(
                    f"{csv_path}: row {row_idx} resolved to {primary} without "
                    "stereo_assignment — re-run prepare_data step 6"
                )
            for sc_idx, sc in enumerate(sample_cols_block):
                flag_col = sc.get("flag_column")
                if not flag_col:
                    continue
                flag_true_value = str(sc.get("flag_true_value", "yes"))
                cell = str(row.get(flag_col, "") or "").strip()
                is_true = cell == flag_true_value
                cond_label = _clean_str(sc.get("condition_label", ""))
                edge_id = f"{assay_node_id}|{primary}|{sc_idx}|{row_idx}"
                props = {
                    "metric_type": _clean_str(assay.get("metric_type", "")),
                    "condition_label": cond_label,
                    "flag_value": FLAG_VALUE["true"] if is_true else FLAG_VALUE["false"],
                    "n_replicates": 1,
                    "n_positive": 1 if is_true else 0,
                    "stereo_assignment": VOCAB.check("Assay_flags_metabolite", "stereo_assignment", sa),
                }
                yield edge_id, assay_node_id, primary, "assay_flags_metabolite", props

    def _emit_binding_edges(self, assay_node_id, exp_key, entry):
        exp = (get_experiments(self.config) or {}).get(exp_key, {}) or {}
        organism = entry.get("organism") or exp.get("organism") or ""
        experiment_id = (
            f"{self.doi}_{exp_key}" if self.doi else f"{self.paper_name}_{exp_key}"
        )
        # Publication node IDs are namespaced `doi:<doi>` (BioCypher applies the
        # `preferred_id: doi` prefix); plain DOI as edge target gets dropped by
        # neo4j-admin import. Mirrors observations_adapter.py:275.
        pub_id = f"doi:{self.doi}" if self.doi else f"papername:{self.paper_name}"

        yield (
            f"pub__{assay_node_id}", pub_id, assay_node_id,
            "publication_has_metabolite_assay", {},
        )
        yield (
            f"exp__{assay_node_id}", experiment_id, assay_node_id,
            "experiment_has_metabolite_assay", {},
        )
        # OrganismTaxon node IDs are `insdc.gcf:<accession>`, not the
        # preferred_name. Resolve via the registry lookup populated by the
        # Multi-adapter; mirrors observations_adapter.py:566–577.
        org_id = self._organism_lookup.get(organism)
        if org_id:
            yield (
                f"org__{assay_node_id}", assay_node_id, org_id,
                "metabolite_assay_belongs_to_organism", {},
            )


class MultiMetaboliteAssayAdapter:
    """Registry-driven wrapper. Reads paperconfig_files.txt, instantiates one
    MetaboliteAssayAdapter per paperconfig that has at least one
    metabolite_assays_table entry."""

    def __init__(
        self,
        paperconfig_paths=None,
        test_mode: bool = False,
        genome_config_file: str = "data/Prochlorococcus/genomes/cyanobacteria_genomes.csv",
    ):
        if paperconfig_paths is None:
            paperconfigs = load_all_paperconfigs()
            paperconfig_paths = [p for p, _ in paperconfigs]
        self._organism_lookup = self._build_organism_lookup(genome_config_file)
        self.adapters: list[MetaboliteAssayAdapter] = []
        for p in paperconfig_paths:
            try:
                with open(p) as f:
                    cfg = yaml.safe_load(f) or {}
            except OSError:
                continue
            sm = (cfg.get("publication") or {}).get("supplementary_materials") or {}
            if any(
                isinstance(v, dict) and v.get("type") == "metabolite_assays_table"
                for v in sm.values()
            ):
                adapter = MetaboliteAssayAdapter(config_file=str(p), test_mode=test_mode)
                adapter._organism_lookup = self._organism_lookup
                self.adapters.append(adapter)

    @staticmethod
    def _build_organism_lookup(genome_config_file: str) -> dict[str, str]:
        """Build {preferred_name → insdc.gcf:<accession>} from cyanobacteria_genomes.csv.

        Mirrors ObservationsAdapter._build_organism_lookup. neo4j-admin import
        drops binding edges whose target node ID isn't a real OrganismTaxon ID,
        so the adapter must translate paperconfig `organism` names to the
        actual GCF-prefixed node IDs.
        """
        lookup: dict[str, str] = {}
        try:
            df = pd.read_csv(genome_config_file)
            for _, row in df.iterrows():
                name = row.get("preferred_name", "")
                accession = row.get("ncbi_accession", "")
                if name and accession:
                    lookup[str(name)] = f"insdc.gcf:{accession}"
        except Exception:
            pass
        return lookup

    def get_nodes(self):
        for a in self.adapters:
            yield from a.get_nodes()

    def get_edges(self):
        for a in self.adapters:
            yield from a.get_edges()
