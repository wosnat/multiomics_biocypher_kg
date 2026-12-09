"""NCBIfam ontology adapter — InterProScan Phase-2 KG integration (Task 13 of
the InterPro multi-ontology redesign).

Yields:
- NcbifamFamily nodes (observed-only, flat — no hierarchy: the source TSV
  carries no parent/child column, so an ``is_a`` closure is impossible;
  hierarchical context comes via the ``Ncbifam_family_in_interpro_entry``
  bridge instead), with name/family_type/gene_symbol/description from the
  committed reference cache (``cache/data/ncbifam/ncbifam_reference.json``,
  built by prepare_data step 9). Retired accessions absent from the reference
  still get a minimal node (name recovered from any strain's calls.json
  NCBIFAM facet row; ``family_type`` omitted) so their gene edges never
  dangle — same defensive fallback as ``interpro_adapter``.
- Gene_has_ncbifam_family edges (one per gene×accession) carrying evidence
  read DIRECTLY from the strain's faceted Phase-1 calls.json
  ``libraries.NCBIFAM`` rows: start/end envelope, evalue, AND score (both
  kept — single library, homogeneous HMMER bit scale; unlike InterPro's
  Gene_has_interpro_entry, which omits score because entries can be reached
  through multiple heterogeneous-scale member DBs). When an accession has
  more than one facet row on the same protein, the row with the lowest
  evalue (None sorts last) wins. Merged ``ncbifam_ids`` (a per-gene list of
  accessions) is the authority for which edges exist; when an authority
  accession is missing from the calls.json facet rows (skew between merge
  and calls artifacts), the edge is still emitted fail-soft with ``{}``.
- Ncbifam_family_in_interpro_entry bridge edges (NcbifamFamily → InterproEntry)
  connecting the new NCBIfam layer to the existing InterPro layer, derived
  from the calls.json NCBIFAM facet rows' ``ipr`` field. Dangling-proof:
  emitted only when the target InterPro entry is a member of the injected
  ``interpro_kept_ids`` set (Task 12's ``kept_node_accessions()`` — pfam bridge
  precedent); ``None`` (not injected) → emit no bridge edges at all.

Two-class shape mirrors ``interpro_adapter`` (per-strain edges + multi
orchestrator that owns nodes + the ontology-bridge edges). See
``docs/superpowers/specs/2026-08-17-interpro-multi-ontology-redesign-design.md``.
"""
from __future__ import annotations

import csv
import json
import logging
from pathlib import Path
from typing import Iterator

from multiomics_kg.utils.curie_utils import normalize_curie
from multiomics_kg.adapters.interpro_adapter import _interpro_node_id
from multiomics_kg.utils.tigr_roles import load_tigr_roles

logger = logging.getLogger(__name__)


def _clean_str(value: str | None) -> str:
    if value is None:
        return ""
    return value.replace("'", "\u2019").replace("|", "")


def _gene_node_id(locus_tag: str) -> str:
    return normalize_curie(f"ncbigene:{locus_tag}") or f"ncbigene_{locus_tag}"


def _ncbifam_node_id(acc: str) -> str:
    # HOUSE-MINTED colon CURIE (KG-SYNC-002, 2026-08-19). `ncbifam` is NOT a
    # registered prefix anywhere (verified live against bioregistry,
    # identifiers.org and the Biolink prefix map; only `tigrfam` exists and its
    # ^TIGR\d+$ pattern cannot hold the majority-NF accessions), so this
    # deliberately bypasses normalize_curie, which would reject the prefix and
    # fall back to underscore. Colon form is minted anyway because NcbifamFamily
    # is a cross-referenced ontology and all its peers (tcdb/interpro/pfam/
    # merops.*) use colon CURIEs — uniform id grammar for consumers outweighs
    # registry purity. An upstream bioregistry new-prefix request is the
    # follow-up (plans/backlog.md). The underscore convention remains for flat
    # structural vocabularies (psortb_/signalp_).
    return f"ncbifam:{acc}"


def _tigr_role_node_id(code: str) -> str:
    """Must match functional_annotation_adapter._tigr_role_node_id (bridge target)."""
    return f"tigr.role:{code}"


def _best_facet_row(rows: list[dict]) -> dict:
    """Pick the row with the lowest evalue (None sorts last)."""
    return min(rows, key=lambda r: (r.get("evalue") is None, r.get("evalue")))


class NcbifamAnnotationAdapter:
    """Per-strain adapter: Gene_has_ncbifam_family edges with precomputed evidence.

    Reads the merged JSON (locus_tag → {protein_id, ncbifam_ids}) for the gene
    set + protein_id join (authority for which edges exist), and the strain's
    faceted Phase-1 calls.json (WP_ → {libraries: {NCBIFAM: [...]}}) for the
    per-accession evidence — no aggregation happens at merge time for this
    field, so this adapter reads the raw facet rows directly (interpro_adapter
    precedent).
    """

    def __init__(self, genome_dir: Path, test_mode: bool = False) -> None:
        self.genome_dir = Path(genome_dir)
        self.test_mode = test_mode
        from multiomics_kg.utils.annotations_cache import load_merged_annotations
        self._genes = load_merged_annotations(self.genome_dir)
        self._calls = self._load_calls()

    def _load_calls(self) -> dict[str, dict]:
        strain = self.genome_dir.name
        path = self.genome_dir / "interproscan" / f"{strain}.interproscan.calls.json"
        if not path.exists():
            return {}
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
        return {str(k).strip(): v for k, v in data.items() if isinstance(v, dict)}

    def get_all_ncbifam_ids(self) -> set[str]:
        """Distinct NCBIfam accessions observed on this strain's genes."""
        ids: set[str] = set()
        for gene in self._genes.values():
            for acc in gene.get("ncbifam_ids") or []:
                if acc:
                    ids.add(acc)
        return ids

    def get_ncbifam_to_interpro(self) -> dict[str, str]:
        """acc → IPR mapping from this strain's NCBIFAM facet rows (for the bridge)."""
        out: dict[str, str] = {}
        for call in self._calls.values():
            for row in (call.get("libraries") or {}).get("NCBIFAM") or []:
                acc = row.get("accession")
                ipr = row.get("ipr")
                if acc and ipr:
                    out[acc] = ipr
        return out

    def get_facet_names(self) -> dict[str, str]:
        """acc → name observed in this strain's NCBIFAM facet rows — fallback
        naming for accessions retired out of the current reference TSV."""
        out: dict[str, str] = {}
        for call in self._calls.values():
            for row in (call.get("libraries") or {}).get("NCBIFAM") or []:
                acc = row.get("accession")
                name = row.get("name")
                if acc and name and acc not in out:
                    out[acc] = name
        return out

    def get_edges(self):
        count = 0
        for locus_tag, gene in self._genes.items():
            protein_id = (gene.get("protein_id") or "").strip()
            accs = gene.get("ncbifam_ids") or []      # merged = authority
            if not protein_id or not accs:
                continue
            call = self._calls.get(protein_id) or {}
            rows_by_acc: dict[str, list[dict]] = {}
            for row in (call.get("libraries") or {}).get("NCBIFAM") or []:
                acc = row.get("accession")
                if acc:
                    rows_by_acc.setdefault(acc, []).append(row)
            for acc in accs:
                if not acc:
                    continue
                rows = rows_by_acc.get(acc) or []
                # sources/evidence: uniform provenance (KG-SYNC-005). Direct HMM hit
                # against one homogeneous HMMER library -> `signature`.
                props: dict = {"sources": ["interproscan"], "evidence": "signature"}
                if rows:
                    best = _best_facet_row(rows)
                    for k in ("start", "end", "evalue"):
                        if best.get(k) is not None:
                            props[k] = best[k]
                    # HMMER bit score. Named `bit_score`, not `score`: `score` is
                    # PSORTb's confidence on Gene_has_subcellular_localization and
                    # the two scales are unrelated (ONT-011, R4 spirit).
                    if best.get("score") is not None:
                        props["bit_score"] = best["score"]
                yield (f"{locus_tag}-has_ncbifam-{acc}", _gene_node_id(locus_tag),
                       _ncbifam_node_id(acc), "gene_has_ncbifam_family", props)
                count += 1
                if self.test_mode and count >= 100:
                    return
        logger.debug(
            f"NcbifamAnnotationAdapter({self.genome_dir.name}): yielded {count} gene→NCBIfam edges"
        )


class MultiNcbifamAdapter:
    """Multi-strain orchestrator: owns NcbifamFamily nodes + the InterPro bridge.

    Node set is observed-only (union of every strain's ``get_all_ncbifam_ids()``)
    — flat, no ancestor walk (unlike InterPro/TCDB/BRITE pruning: the source TSV
    has no hierarchy column). ``interpro_kept_ids`` is the InterPro adapter's
    kept node-id set (``MultiInterproAnnotationAdapter.kept_node_accessions()``)
    — injected by ``create_knowledge_graph`` so the bridge never references a
    non-existent InterproEntry node; ``None`` → emit no bridge edges.
    """

    def __init__(
        self,
        genome_config_file: str,
        cache_root: str | Path = "cache/data",
        interpro_kept_ids: set[str] | None = None,
        tigr_role_node_ids: set[str] | None = None,
        test_mode: bool = False,
    ) -> None:
        self.test_mode = test_mode
        self.cache_root = Path(cache_root)
        # None = InterPro kept-id set not provided → emit NO bridge edges (can't
        # guarantee the InterproEntry endpoints exist). A provided set (even
        # empty) prunes to it.
        self.interpro_kept_ids = interpro_kept_ids
        # None = TigrRole node-id set not provided → emit NO TigrRole bridge edges.
        self.tigr_role_node_ids = tigr_role_node_ids
        self._tigr_roles: dict | None = None
        self._reference: dict[str, dict] = {}
        self._strain_adapters: list[NcbifamAnnotationAdapter] = []
        self._build_strain_adapters(genome_config_file)

    def _build_strain_adapters(self, genome_config_file: str) -> None:
        with open(genome_config_file, newline="", encoding="utf-8") as fh:
            lines = [line for line in fh if not line.lstrip().startswith("#")]
        reader = csv.DictReader(lines)
        for row in reader:
            data_dir = (row.get("data_dir") or "").strip()
            if not data_dir:
                continue
            self._strain_adapters.append(
                NcbifamAnnotationAdapter(genome_dir=Path(data_dir), test_mode=self.test_mode)
            )
        logger.info(
            f"MultiNcbifamAdapter: loaded {len(self._strain_adapters)} strain adapters"
        )

    def download_data(self, cache: bool = True) -> None:
        """Load the committed NCBIfam reference cache (built by prepare_data step 9)."""
        path = self.cache_root / "ncbifam" / "ncbifam_reference.json"
        if not path.exists():
            raise FileNotFoundError(
                f"NCBIfam reference cache missing: {path}. "
                f"Run `bash scripts/prepare_data.sh --steps 9 --force` first."
            )
        with open(path, encoding="utf-8") as fh:
            self._reference = json.load(fh)
        logger.info(f"MultiNcbifamAdapter: loaded {len(self._reference)} reference entries")

        self._tigr_roles = load_tigr_roles(self.cache_root)
        if self._tigr_roles is None:
            logger.warning("tigr_roles.json missing under %s — no Ncbifam_family_has_tigr_role edges",
                           self.cache_root / "ncbifam")

    def _observed_ids(self) -> set[str]:
        ids: set[str] = set()
        for adapter in self._strain_adapters:
            ids |= adapter.get_all_ncbifam_ids()
        return ids

    def observed_ids(self) -> set[str]:
        """Public: distinct NCBIfam accessions observed across all strains."""
        return self._observed_ids()

    def get_nodes(self) -> Iterator[tuple[str, str, dict]]:
        if not self._reference:
            self.download_data()
        observed = self._observed_ids()
        facet_names: dict[str, str] | None = None
        for acc in sorted(observed):
            ref = self._reference.get(acc)
            if ref is None:
                # Retired accession: absent from the current reference TSV.
                # Fall back to any strain's calls.json facet row name so the
                # gene edge referencing it never dangles.
                if facet_names is None:
                    facet_names = {}
                    for adapter in self._strain_adapters:
                        for a, name in adapter.get_facet_names().items():
                            facet_names.setdefault(a, name)
                    facet_names = facet_names or {}
                name = facet_names.get(acc, "")
                logger.warning(f"NCBIfam accession {acc} not in reference (retired?); emitting minimal node")
                # family_type = 'retired': the one KG-minted sentinel in an otherwise
                # external-verbatim vocabulary (ONT-004) — keeps the property dense so
                # consumers get a closed value set instead of a null.
                props = {"name": _clean_str(name), "ncbifam_id": acc,
                         "family_type": "retired", "level": 0}
            else:
                props = {
                    "name": _clean_str(ref.get("name")),
                    "ncbifam_id": acc,
                    "family_type": _clean_str(ref.get("family_type")),
                    "level": 0,
                }
                gene_symbol = _clean_str(ref.get("gene_symbol"))
                if gene_symbol:
                    props["gene_symbol"] = gene_symbol
                description = _clean_str(ref.get("description"))
                if description:
                    props["description"] = description
            yield _ncbifam_node_id(acc), "ncbifam family", props
        logger.info(
            f"MultiNcbifamAdapter.get_nodes: {len(observed)} NcbifamFamily nodes (observed-only, flat)"
        )

    def get_edges(self):
        if not self._reference:
            self.download_data()

        # 1. NcbifamFamily → InterproEntry bridge edges (dangling-proof BOTH sides)
        # Last-write-wins across strains (mirrors the pf_to_ipr convention): if
        # one NCBIfam accession were ever attributed two different IPR entries
        # across strains' calls.json (cross-release drift), the later strain's
        # attribution silently wins. Re-check after any InterProScan
        # version-bump re-scan.
        acc_to_ipr: dict[str, str] = {}
        for adapter in self._strain_adapters:
            acc_to_ipr.update(adapter.get_ncbifam_to_interpro())
        observed = self._observed_ids()
        bridge = 0
        for acc, ipr in sorted(acc_to_ipr.items()):
            # source-side dangling guard — bridge accs must have an emitted node;
            # mirrors the Pfam-bridge pfam_node_ids contract. Needed pre-Task-18:
            # calls.json facet rows exist independently of merged ncbifam_ids, so
            # a strain with no merged seeds yet can still surface (acc, ipr) pairs
            # here whose acc never gets a node from get_nodes().
            if acc not in observed:
                continue
            # target-side dangling-proof: no set provided → no bridges; set provided → require membership
            if self.interpro_kept_ids is None or ipr not in self.interpro_kept_ids:
                continue
            yield (
                f"{acc}-in_interpro-{ipr}",
                _ncbifam_node_id(acc),
                _interpro_node_id(ipr),
                "ncbifam_family_in_interpro_entry",
                {},
            )
            bridge += 1

        # 1b. NcbifamFamily → TigrRole bridge (TIGRFAMs 15.0 archive; TIGR* only,
        # UNGATED by family_type — ontology→ontology record of JCVI's assignment;
        # the equivalog gate applies only to gene-level inference elsewhere).
        role_bridge = skipped = 0
        family_role = (self._tigr_roles or {}).get("family_role") or {}
        if self.tigr_role_node_ids is not None and family_role:
            for acc in sorted(observed):
                for code in family_role.get(acc) or []:
                    target = _tigr_role_node_id(code)
                    if target not in self.tigr_role_node_ids:
                        skipped += 1
                        continue
                    yield (
                        f"{acc}-has_tigr_role-{code}",
                        _ncbifam_node_id(acc),
                        target,
                        "ncbifam_family_has_tigr_role",
                        {},
                    )
                    role_bridge += 1

        # 2. Gene → NcbifamFamily edges via per-strain delegation
        gene = 0
        for adapter in self._strain_adapters:
            for edge in adapter.get_edges():
                yield edge
                gene += 1
        logger.info(
            f"MultiNcbifamAdapter.get_edges: {bridge} interpro-bridge, "
            f"{role_bridge} tigr-role-bridge ({skipped} skipped: no TigrRole node), {gene} gene edges"
        )
