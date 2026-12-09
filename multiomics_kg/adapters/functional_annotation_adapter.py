"""
Functional annotation adapters: gene→GO, gene→EC, gene→KEGG, gene→COG/role,
and gene→Pfam edges, plus corresponding nodes.

GO section (MultiGoAnnotationAdapter):
- GO nodes (BiologicalProcess, CellularComponent, MolecularFunction) for only the
  ~5K GO terms referenced in gene annotations plus their ancestors (not all 30K).
- gene_involved_in_biological_process / gene_located_in_cellular_component /
  gene_enables_molecular_function edges
- GO-GO hierarchy edges (is_a, part_of, etc.) for the ancestor closure only.
The existing --go flag path is preserved for backward compatibility but should
not be run simultaneously (GO node IDs would conflict).

EC section (MultiEcAnnotationAdapter):
- EC number nodes (full Expasy hierarchy, with rich metadata) cached at
  cache/data/ec/ec_data.json.
- ec_number_is_a_ec_number hierarchy edges.
- gene_catalyzes_ec_number edges from gene annotations.
Replaces the standalone EC adapter in the main pipeline; EC adapter is kept for
backward compatibility.

KEGG section (MultiKeggAnnotationAdapter):
- 4-level KEGG hierarchy: KO → Pathway → Subcategory → Category.
  Data from KEGG REST API, cached at cache/data/kegg/kegg_data.json.
- gene_has_kegg_ko edges from gene annotations (kegg_ko field).
- kegg_term_is_a_kegg_term hierarchy edges.

COG/Role section (MultiCogRoleAnnotationAdapter):
- CogFunctionalCategory nodes (25 standard letters, hardcoded).
- CyanorakRole nodes (full ~172-node tree from data/cyanorak_roles.csv).
- TigrRole nodes: two-level hierarchy (mainrole → subrole) for codes present in
  data ∪ codes reached only through NCBIfam inference.
- gene_in_cog_category edges (all 13 strains, from cog_category field).
- gene_has_cyanorak_role edges (Pro/Syn 6 strains only).
- cyanorak_role_is_a_cyanorak_role hierarchy edges (full tree).
- gene_has_tigr_role edges: Cyanorak curation (Pro/Syn strains) ∪ equivalog
  NCBIfam inference (all strains), merged per (gene, role).

Pfam section (MultiPfamAnnotationAdapter):
- Pfam domain nodes (~2K referenced by genes) with name and short_name.
- PfamClan superfamily nodes (~800 clans referenced by emitted domains).
- gene_has_pfam edges from gene annotations (pfam_ids field).
- pfam_in_pfam_clan edges (domain → clan).
"""

import csv
import json
import logging
from pathlib import Path

from multiomics_kg.utils.curie_utils import normalize_curie
from multiomics_kg.utils.annotation_provenance import annotation_edge_props

from multiomics_kg.adapters.ec_adapter import EC
from multiomics_kg.utils.kegg_utils import load_kegg_data
from multiomics_kg.utils.cyanorak_role_utils import parse_cyanorak_role_tree, full_role_description
from multiomics_kg.utils.tigr_roles import inferred_roles, mainrole_slug, split_role_name
from multiomics_kg.utils.go_utils import (
    compute_ancestry_closure,
    compute_go_levels,
    kg_go_terms,
    load_go_alt_ids,
    load_go_data,
    make_go_go_edge_label,
    read_go_release,
    resolve_go_id,
)
from multiomics_kg.utils.go_plus import CACHE_NAME as GO_TRANSPORT_CACHE, stale_transport_terms
from multiomics_kg.utils.pfam_utils import load_pfam_data

logger = logging.getLogger(__name__)

# ── Uniform provenance on every gene→ontology edge (KG-SYNC-005, ONT-007/008) ──
# These four edge types each have exactly ONE contributing source (see
# config/gene_annotations_config.yaml: kegg_ko + cog_category are eggNOG-only;
# cyanorak_Role + tIGR_Role come only from the Cyanorak GFF), so `sources` is a
# constant list and `evidence` is a constant rung of the shared ladder
# curated > signature > homology > family_inferred > domain_inferred:
#   eggNOG KO / COG   = orthology transfer          -> family_inferred
#   Cyanorak roles    = curator-assigned            -> curated
# Each `sources` value joins a DataSource node via id = 'data_source:' + value (R2).
_KO_EDGE_PROPS = {"sources": ["eggnog"], "evidence": "family_inferred"}
_COG_EDGE_PROPS = {"sources": ["eggnog"], "evidence": "family_inferred"}
_CYANORAK_EDGE_PROPS = {"sources": ["cyanorak"], "evidence": "curated"}

# Inferred TIGR role: an equivalog NCBIfam family (InterProScan NCBIFAM facet)
# whose JCVI role is known from the frozen TIGRFAMs 15.0 archive. Merged with
# the curated Cyanorak edge for the same (gene, role): sources = union,
# evidence = 'curated' when Cyanorak agrees (curated outranks family_inferred
# on the ladder; TCDB eggNOG+diamond precedent).
_INFERRED_TIGR_EDGE_PROPS = {"sources": ["interproscan"], "evidence": "family_inferred"}


# Maps GO namespace string → gene→GO edge label_in_input value
_NS_TO_GENE_EDGE_LABEL: dict[str, str] = {
    "biological_process": "gene_involved_in_biological_process",
    "cellular_component": "gene_located_in_cellular_component",
    "molecular_function": "gene_enables_molecular_function",
}


def _go_node_id(go_id: str) -> str:
    """Normalize a GO term ID to the format BioCypher uses as node ID.

    e.g. "GO:0005737" → "go:0005737"  (matches go_adapter.py output)
    """
    return normalize_curie(f"go:{go_id}") or f"go_{go_id}"


def _gene_node_id(locus_tag: str) -> str:
    """Normalize a locus_tag to the gene node ID format."""
    return normalize_curie(f"ncbigene:{locus_tag}") or f"ncbigene_{locus_tag}"


def _clean_str(value: str) -> str:
    """Sanitize a string for Neo4j CSV import: replace single quotes and pipes."""
    return value.replace("'", "\u2019").replace("|", "")


class GoAnnotationAdapter:
    """
    Per-strain adapter: reads gene_annotations_merged.json and yields gene→GO edges.

    Args:
        genome_dir: directory containing ``gene_annotations_merged.json``
        go_data: full GO data dict from :func:`~multiomics_kg.utils.go_utils.load_go_data`
        test_mode: if True, stop after 100 genes
    """

    def __init__(self, genome_dir: Path, go_data: dict, test_mode: bool = False,
                 alt_ids: dict | None = None) -> None:
        self.genome_dir = Path(genome_dir)
        self.go_data = go_data
        self.alt_ids = alt_ids or {}
        self.remapped_count = 0
        self.dropped_count = 0
        self.test_mode = test_mode
        self._genes: dict = {}
        self._load()

    def _load(self) -> None:
        from multiomics_kg.utils.annotations_cache import load_merged_annotations
        self._genes = load_merged_annotations(self.genome_dir)

    def get_all_go_ids(self) -> set[str]:
        """Return the live GO term IDs referenced by any gene (alt ids mapped to primary)."""
        ids: set[str] = set()
        for gene in self._genes.values():
            for go_id in gene.get("go_terms") or []:
                if go_id:
                    primary = resolve_go_id(go_id, self.go_data, self.alt_ids)
                    if primary is not None:
                        ids.add(primary)
        return ids

    def get_edges(self):
        """
        Yield gene→GO edges as 5-tuples::

            (edge_id, gene_node_id, go_node_id, edge_label, properties)

        Only edges where the GO term is present in *go_data* and has a recognized
        namespace are emitted.  GO terms not found in *go_data* (obsolete/unknown) are
        skipped (counted in ``dropped_count``).  Alt ids of live terms are mapped to
        the primary; several ids resolving to one primary yield ONE edge (provenance of
        the directly-annotated primary if present, else the first alt id sorted).
        """
        count = 0
        self.remapped_count = self.dropped_count = 0
        for locus_tag, gene in self._genes.items():
            resolved: dict[str, str] = {}  # primary -> source id used for provenance
            for raw_id in sorted(set(t for t in (gene.get("go_terms") or []) if t)):
                primary = resolve_go_id(raw_id, self.go_data, self.alt_ids)
                if primary is None:
                    self.dropped_count += 1
                    continue
                if raw_id != primary:
                    self.remapped_count += 1
                if primary not in resolved or raw_id == primary:
                    resolved[primary] = raw_id
            for go_id, src_id in resolved.items():
                entry = self.go_data[go_id]
                edge_label = _NS_TO_GENE_EDGE_LABEL.get(entry["namespace"])
                if edge_label is None:
                    continue

                edge_id = f"{locus_tag}-go-{go_id}"
                yield (
                    edge_id,
                    _gene_node_id(locus_tag),
                    _go_node_id(go_id),
                    edge_label,
                    annotation_edge_props(gene, "go_terms", src_id),
                )
                count += 1

            if self.test_mode and count >= 100:
                break

        logger.info(
            f"GoAnnotationAdapter({self.genome_dir.name}): {count} gene→GO edges, "
            f"{self.remapped_count} alt ids remapped, {self.dropped_count} non-live ids dropped"
        )


class MultiGoAnnotationAdapter:
    """
    Multi-strain adapter: aggregates GO nodes and gene→GO + GO-GO edges across all strains.

    Reads the same ``cyanobacteria_genomes.csv`` as :class:`MultiCyanorakNcbi`.
    Loads the GO data cache once and passes it to per-strain :class:`GoAnnotationAdapter`
    instances.

    Args:
        genome_config_file: path to ``cyanobacteria_genomes.csv``
        cache_root: project-level cache directory (e.g. ``Path("cache/data")``)
        test_mode: passed to each per-strain adapter (stop after 100 genes)
        cache: unused for GO — GO is refreshed only by
            ``multiomics_kg.download.refresh_go_release``, never during a KG build
    """

    def __init__(
        self,
        genome_config_file: str,
        cache_root: Path,
        test_mode: bool = False,
        cache: bool = True,
    ) -> None:
        self.test_mode = test_mode
        self.cache_root = Path(cache_root)
        self.go_data = load_go_data(Path(cache_root))
        self.alt_ids = load_go_alt_ids(Path(cache_root))
        self.go_levels, go_orphans = compute_go_levels(self.go_data)
        if go_orphans:
            logger.warning(
                f"MultiGoAnnotationAdapter: {len(go_orphans)} orphan GO terms "
                f"(not reachable from canonical roots via is_a/part_of): "
                f"{go_orphans[:10]}{'...' if len(go_orphans) > 10 else ''}"
            )
        self.adapters: list[GoAnnotationAdapter] = []
        self.genome_dirs: list[Path] = []
        self._build_adapters(genome_config_file)

    def _build_adapters(self, genome_config_file: str) -> None:
        with open(genome_config_file, newline="", encoding="utf-8") as fh:
            lines = [line for line in fh if not line.lstrip().startswith("#")]
        reader = csv.DictReader(lines)
        for row in reader:
            data_dir = row.get("data_dir", "").strip()
            if not data_dir:
                continue
            adapter = GoAnnotationAdapter(
                genome_dir=Path(data_dir),
                go_data=self.go_data,
                test_mode=self.test_mode,
                alt_ids=self.alt_ids,
            )
            self.adapters.append(adapter)
            self.genome_dirs.append(Path(data_dir))
        logger.info(f"MultiGoAnnotationAdapter: loaded {len(self.adapters)} strain adapters")

    def _all_seed_go_ids(self) -> set[str]:
        """Collect all directly-referenced GO IDs across all strains."""
        seed: set[str] = set()
        for adapter in self.adapters:
            seed |= adapter.get_all_go_ids()
        return seed

    def all_go_terms(self) -> dict[str, str]:
        """Public accessor: ``{raw GO id: schema node label}`` for every node emitted.

        Consumed by MultiTcdbAnnotationAdapter to prune the TcdbFamily→GO bridge to
        existing GO nodes and to pick the right per-namespace edge label. Delegates to
        :func:`~multiomics_kg.utils.go_utils.kg_go_terms`, shared with prepare_data
        step 6, so the node set has one definition.
        """
        return kg_go_terms(self.go_data, self.genome_dirs, self.alt_ids)

    def get_nodes(self):
        """
        Yield GO nodes for all terms in the ancestry closure.

        1. Collect seed GO IDs from gene annotations across all strains.
        2. Compute closure (seed + all transitive ancestors in go_data).
        3. Yield ``(node_id, label, {"name": name})`` for each term in closure
           whose namespace is recognized.
        """
        terms = self.all_go_terms()
        logger.info(f"GO node set (seeds + ancestry closure): {len(terms)} terms")

        count = 0
        for go_id, label in terms.items():
            entry = self.go_data[go_id]
            props = {"name": _clean_str(entry["name"])}
            if go_id in self.go_levels:
                depth, is_best_effort = self.go_levels[go_id]
                props["level"] = depth
                if is_best_effort:
                    props["level_is_best_effort"] = "true"
            yield (_go_node_id(go_id), label, props)
            count += 1

        logger.info(f"MultiGoAnnotationAdapter.get_nodes: yielded {count} GO nodes")

    def get_edges(self):
        """
        Yield both gene→GO edges and GO-GO hierarchy edges.

        GO-GO edges are emitted for each parent relationship where both child and
        parent are in the ancestry closure and the resulting edge label is in the
        allowed schema set.
        """
        # --- gene → GO edges ---
        gene_go_count = 0
        for adapter in self.adapters:
            for edge in adapter.get_edges():
                yield edge
                gene_go_count += 1

        logger.info(f"MultiGoAnnotationAdapter.get_edges: yielded {gene_go_count} gene→GO edges")

        # --- GO-GO hierarchy edges ---
        seed = self._all_seed_go_ids()
        closure = compute_ancestry_closure(seed, self.go_data)

        go_go_count = 0
        seen_edges: set[tuple] = set()
        for go_id in closure:
            entry = self.go_data.get(go_id)
            if entry is None:
                continue
            child_ns = entry.get("namespace", "")

            for parent_id, relation in entry.get("parents", []):
                if parent_id not in closure:
                    continue
                parent_entry = self.go_data.get(parent_id)
                if parent_entry is None:
                    continue
                parent_ns = parent_entry.get("namespace", "")

                edge_label = make_go_go_edge_label(child_ns, relation, parent_ns)
                if edge_label is None:
                    continue

                key = (go_id, parent_id, edge_label)
                if key in seen_edges:
                    continue
                seen_edges.add(key)

                yield (
                    None,
                    _go_node_id(go_id),
                    _go_node_id(parent_id),
                    edge_label,
                    {},
                )
                go_go_count += 1

        logger.info(f"MultiGoAnnotationAdapter.get_edges: yielded {go_go_count} GO-GO edges")

    def get_transport_edges(
        self,
        kegg_data_path: Path,
        metabolite_node_ids: set[str] | None,
        chemical_role_node_ids: set[str] | None,
    ):
        """Yield GO term -> Metabolite / ChemicalRole "transports" edges.

        Reads ``go_transport_substrates`` from ``kegg_data.json`` (prepare_data
        step 6). GO defines the term's primary input as the target -- a term
        definition, not a gene fact; BP is broader than MF. Terms outside
        :meth:`all_go_terms` and targets outside the injected node-id sets are
        skipped (dangling-proof); a ``None`` set emits no edges of that kind.
        """
        kegg = json.loads(Path(kegg_data_path).read_text(encoding="utf-8"))
        pinned = kegg.get("go_transport_release")
        current = read_go_release(self.cache_root)
        if pinned != current:
            logger.warning(
                f"GO transport substrates built against GO release {pinned!r} "
                f"but the loaded GO cache is release {current!r}; rerun prepare_data step 6"
            )
        terms = self.all_go_terms()
        self._warn_stale_transport_terms(kegg, terms)
        prefix = {"molecular function": "molecular_function",
                  "biological process": "biological_process"}
        count = 0
        for go_id, targets in sorted(kegg.get("go_transport_substrates", {}).items()):
            ns = prefix.get(terms.get(go_id, ""))
            if ns is None:
                continue
            for target_id, chebi_ids in sorted(targets.items()):
                if target_id.startswith("chebi.role:"):
                    if chemical_role_node_ids is None or target_id not in chemical_role_node_ids:
                        continue
                    kind = "chemical_role"
                else:
                    if metabolite_node_ids is None or target_id not in metabolite_node_ids:
                        continue
                    kind = "metabolite"
                yield (
                    None,
                    _go_node_id(go_id),
                    target_id,
                    f"{ns}_transports_{kind}",
                    {"go_chebi_ids": [_clean_str(c) for c in chebi_ids]},
                )
                count += 1
        logger.info(f"MultiGoAnnotationAdapter.get_transport_edges: yielded {count} edges")

    def _warn_stale_transport_terms(self, kegg: dict, terms: dict[str, str]) -> None:
        """Warn when KG GO terms carry a go-plus transport axiom step 6 never saw.

        Happens after onboarding a strain whose genes bring new GO terms without
        rerunning prepare_data step 6: those terms silently get no transport edges.
        """
        axioms_path = self.cache_root / "go_terms" / GO_TRANSPORT_CACHE
        if not axioms_path.exists():
            return
        axioms = json.loads(axioms_path.read_text(encoding="utf-8")).get("axioms", {})
        stale = stale_transport_terms(terms, axioms, kegg.get("go_transport_terms_considered"))
        if stale is None:
            logger.warning(
                "kegg_data.json has no go_transport_terms_considered (written before that field "
                "existed); cannot check GO transport terms for staleness -- rerun prepare_data step 6"
            )
        elif stale:
            logger.warning(
                f"{len(stale)} KG GO terms have a GO transport axiom that prepare_data step 6 did "
                f"not consider (e.g. {', '.join(stale[:5])}); they get no transport edges. "
                "Rerun `prepare_data.sh --steps 6 --force`"
            )


# ---------------------------------------------------------------------------
# EC number annotation: gene → EC edges
# ---------------------------------------------------------------------------

def _ec_node_id(ec_number: str) -> str:
    """Normalize EC number to the eccode node ID format (matches ec_adapter.py)."""
    return normalize_curie(f"eccode:{ec_number}") or f"eccode_{ec_number}"


class EcAnnotationAdapter:
    """
    Per-strain adapter: reads gene_annotations_merged.json and yields gene→EC edges.

    Args:
        genome_dir: directory containing ``gene_annotations_merged.json``
        test_mode: if True, stop after 100 edges
    """

    def __init__(self, genome_dir: Path, test_mode: bool = False) -> None:
        self.genome_dir = Path(genome_dir)
        self.test_mode = test_mode
        self._genes: dict = {}
        self._load()

    def _load(self) -> None:
        from multiomics_kg.utils.annotations_cache import load_merged_annotations
        self._genes = load_merged_annotations(self.genome_dir)

    def get_edges(self):
        """
        Yield gene→EC edges as 5-tuples::

            (edge_id, gene_node_id, ec_node_id, edge_label, properties)
        """
        count = 0
        for locus_tag, gene in self._genes.items():
            for ec_num in gene.get("ec_numbers") or []:
                if not ec_num:
                    continue
                yield (
                    f"{locus_tag}-ec-{ec_num}",
                    _gene_node_id(locus_tag),
                    _ec_node_id(ec_num),
                    "gene_catalyzes_ec_number",
                    annotation_edge_props(gene, "ec_numbers", ec_num),
                )
                count += 1
                if self.test_mode and count >= 100:
                    logger.debug(
                        f"EcAnnotationAdapter({self.genome_dir.name}): test_mode stop at {count}"
                    )
                    return
        logger.debug(f"EcAnnotationAdapter({self.genome_dir.name}): yielded {count} gene→EC edges")


class MultiEcAnnotationAdapter:
    """
    Multi-strain adapter: owns all EC graph content (mirrors MultiGoAnnotationAdapter).

    Creates:
    - EC number nodes (full Expasy hierarchy with rich metadata), cached at
      ``cache_dir/ec_data.json``.
    - ``ec_number_is_a_ec_number`` hierarchy edges.
    - ``gene_catalyzes_ec_number`` edges from per-strain gene annotations, pruned
      to the Expasy node universe (dangling-proof — see ``get_edges``).

    Args:
        genome_config_file: path to ``cyanobacteria_genomes.csv``
        cache_dir: directory for EC JSON cache (e.g. ``Path("cache/data/ec")``)
        test_mode: passed to EC adapter and per-strain adapters (stop after 100 items)
        cache: if False, force re-download even if cache exists
    """

    def __init__(
        self,
        genome_config_file: str,
        cache_dir: Path,
        test_mode: bool = False,
        cache: bool = True,
    ) -> None:
        self.test_mode = test_mode
        self._ec = EC(test_mode=test_mode, cache_dir=cache_dir)
        self._ec.download_ec_data(cache=cache)
        self._ec_node_ids: set[str] | None = None
        self._strain_adapters: list[EcAnnotationAdapter] = []
        self._build_strain_adapters(genome_config_file)

    def _build_strain_adapters(self, genome_config_file: str) -> None:
        with open(genome_config_file, newline="", encoding="utf-8") as fh:
            lines = [line for line in fh if not line.lstrip().startswith("#")]
        reader = csv.DictReader(lines)
        for row in reader:
            data_dir = row.get("data_dir", "").strip()
            if not data_dir:
                continue
            self._strain_adapters.append(
                EcAnnotationAdapter(genome_dir=Path(data_dir), test_mode=self.test_mode)
            )
        logger.info(f"MultiEcAnnotationAdapter: loaded {len(self._strain_adapters)} strain adapters")

    def get_nodes(self):
        """Yield EC number nodes (full Expasy hierarchy)."""
        yield from self._ec.get_nodes()

    def all_ec_node_ids(self) -> set[str]:
        """Every EC node id this adapter emits — the authoritative target set for
        anything pointing at an ``EcNumber`` node (see ``get_edges`` and the
        Layer-A router in ``interpro_adapter``). Cached after the first call."""
        if self._ec_node_ids is None:
            self._ec_node_ids = {node_id for node_id, _, _ in self._ec.get_nodes()}
        return self._ec_node_ids

    def get_edges(self):
        """Yield EC hierarchy edges then gene→EC edges for all strains.

        Gene→EC edges are pruned to the Expasy node universe. Genes can carry EC
        numbers that have no node: InterPro's entry-level EC xrefs include
        obsolete numbers (1.2.8.1, deleted before Expasy's transfer map covers it)
        and invalid ones (2.8.3.183), and ``normalize_ec`` remaps neither. Without
        this filter those become dangling edges that ``neo4j-admin import`` skips.
        """
        yield from self._ec.get_edges()
        known = self.all_ec_node_ids()
        count = 0
        dropped: dict[str, int] = {}
        for adapter in self._strain_adapters:
            for edge in adapter.get_edges():
                if edge[2] not in known:
                    dropped[edge[2]] = dropped.get(edge[2], 0) + 1
                    continue
                yield edge
                count += 1
        logger.info(f"MultiEcAnnotationAdapter.get_edges: yielded {count} gene→EC edges")
        if dropped:
            logger.warning(
                "MultiEcAnnotationAdapter: dropped %d gene→EC edges targeting %d EC "
                "number(s) with no Expasy node: %s",
                sum(dropped.values()), len(dropped),
                ", ".join(sorted(dropped)),
            )


# ---------------------------------------------------------------------------
# KEGG annotation: gene→KO edges + 4-level KEGG hierarchy nodes/edges
# ---------------------------------------------------------------------------

def _ko_node_id(ko_id: str) -> str:
    """Normalize a KEGG Orthology ID to the node ID format."""
    return normalize_curie(f"kegg.orthology:{ko_id}") or f"kegg.orthology:{ko_id}"


def _pathway_node_id(pw_id: str) -> str:
    """Normalize a KEGG reference pathway ID to the node ID format."""
    return normalize_curie(f"kegg.pathway:{pw_id}") or f"kegg.pathway:{pw_id}"


def _subcat_node_id(code: str) -> str:
    """Node ID for a KEGG BRITE B-level subcategory."""
    return f"kegg.subcategory:{code}"


def _cat_node_id(code: str) -> str:
    """Node ID for a KEGG BRITE A-level category."""
    return f"kegg.category:{code}"


class KeggAnnotationAdapter:
    """
    Per-strain adapter: reads gene_annotations_merged.json and yields gene→KO edges.

    Args:
        genome_dir: directory containing ``gene_annotations_merged.json``
        test_mode: if True, stop after 100 edges
    """

    def __init__(self, genome_dir: Path, test_mode: bool = False) -> None:
        self.genome_dir = Path(genome_dir)
        self.test_mode = test_mode
        self._genes: dict = {}
        self._load()

    def _load(self) -> None:
        from multiomics_kg.utils.annotations_cache import load_merged_annotations
        self._genes = load_merged_annotations(self.genome_dir)

    def get_all_ko_ids(self) -> set[str]:
        """Return all KO IDs (K#####) directly referenced by any gene in this strain."""
        ids: set[str] = set()
        for gene in self._genes.values():
            for ko_id in gene.get("kegg_ko") or []:
                if ko_id:
                    ids.add(ko_id)
        return ids

    def get_edges(self):
        """
        Yield gene→KO edges as 5-tuples::

            (edge_id, gene_node_id, ko_node_id, edge_label, properties)
        """
        count = 0
        for locus_tag, gene in self._genes.items():
            for ko_id in gene.get("kegg_ko") or []:
                if not ko_id:
                    continue
                yield (
                    f"{locus_tag}-kegg-{ko_id}",
                    _gene_node_id(locus_tag),
                    _ko_node_id(ko_id),
                    "gene_has_kegg_ko",
                    dict(_KO_EDGE_PROPS),
                )
                count += 1
                if self.test_mode and count >= 100:
                    logger.debug(
                        f"KeggAnnotationAdapter({self.genome_dir.name}): test_mode stop at {count}"
                    )
                    return
        logger.debug(
            f"KeggAnnotationAdapter({self.genome_dir.name}): yielded {count} gene→KO edges"
        )


class MultiKeggAnnotationAdapter:
    """
    Multi-strain adapter: owns all KEGG graph content.

    Creates:
    - ``KeggTerm`` nodes with ``level`` property (ko, pathway, subcategory, category).
    - ``gene_has_kegg_ko`` edges from per-strain gene annotations.
    - ``kegg_term_is_a_kegg_term`` hierarchy edges (KO→Pathway→Subcategory→Category).

    Reads the pruned, nested ``kegg_data.json`` written by step 6 of
    ``prepare_data.sh`` (``build_kegg_metabolism_xrefs``). The cache must
    already exist at build time; per-strain pruning is no longer applied
    here — the cache itself is pre-pruned.

    Args:
        genome_config_file: path to ``cyanobacteria_genomes.csv``
        cache_root: project-level cache directory (e.g. ``Path("cache/data")``)
        test_mode: passed to per-strain adapters (stop after 100 gene→KO edges)
        cache: deprecated no-op kept for API stability. Pass-through from
            create_knowledge_graph's --no-cache flag; emits a warning when
            set to False so the user knows to rebuild via prepare_data.sh.
    """

    def __init__(
        self,
        genome_config_file: str,
        cache_root: Path,
        test_mode: bool = False,
        cache: bool = True,
    ) -> None:
        if not cache:
            logger.warning(
                "MultiKeggAnnotationAdapter: cache=False is now a no-op. "
                "To refresh kegg_data.json, run "
                "`bash scripts/prepare_data.sh --steps 6 --force`."
            )
        self.test_mode = test_mode
        self.kegg_data = load_kegg_data(Path(cache_root))
        self._strain_adapters: list[KeggAnnotationAdapter] = []
        self._build_strain_adapters(genome_config_file)

    def _build_strain_adapters(self, genome_config_file: str) -> None:
        with open(genome_config_file, newline="", encoding="utf-8") as fh:
            lines = [line for line in fh if not line.lstrip().startswith("#")]
        reader = csv.DictReader(lines)
        for row in reader:
            data_dir = row.get("data_dir", "").strip()
            if not data_dir:
                continue
            self._strain_adapters.append(
                KeggAnnotationAdapter(genome_dir=Path(data_dir), test_mode=self.test_mode)
            )
        logger.info(f"MultiKeggAnnotationAdapter: loaded {len(self._strain_adapters)} strain adapters")

    def all_ko_ids(self) -> set[str]:
        """Canonical source of KO IDs that will become ``KeggTerm`` nodes in the KG.

        Returned set is the union of KO IDs referenced by any gene across all
        configured strains. Downstream adapters (e.g. ``MultiBriteAdapter``)
        consume this to prune their output to the subhierarchy reachable from
        these KOs — keeping the graph consistent and preventing dangling
        edges that would fail ``neo4j-admin import``.
        """
        return self._cited_ko_ids() & set(self.kegg_data.get("kos", {}))

    def all_pathway_ids(self) -> set[str]:
        """Bare ``ko…`` ids of the pathway ``KeggTerm`` nodes ``get_nodes`` emits (every
        pathway in the pre-pruned cache); downstream adapters prune pathway edges to it."""
        return set(self.kegg_data.get("pathways", {}))

    def _cited_ko_ids(self) -> set[str]:
        """Every KO a gene cites, including ones KEGG has deleted (absent from the cache)."""
        ids: set[str] = set()
        for adapter in self._strain_adapters:
            ids |= adapter.get_all_ko_ids()
        return ids

    def get_nodes(self):
        """
        Yield KeggTerm nodes with ``level`` property, deduplicated.

        Order: KO → Pathway → Subcategory → Category (specific → general).
        Only nodes reachable from KOs referenced in the gene annotations are
        emitted. The cache is already pruned to a gene-reachable subset by
        step 6, so we just iterate it.
        """
        ko_ids = self.all_ko_ids()
        logger.info(f"MultiKeggAnnotationAdapter: {len(ko_ids)} unique KO IDs across all strains")

        kos = self.kegg_data.get("kos", {})
        pathways = self.kegg_data.get("pathways", {})
        subcategories = self.kegg_data.get("subcategories", {})
        categories = self.kegg_data.get("categories", {})

        # The cache is pre-pruned to gene-reachable pathways (Option B: KOs ∪ Rxn-reachable)
        # by step 6. Iterate the cache directly so reaction-only pathways get KeggTerm nodes,
        # preventing dangling Reaction_in_kegg_pathway / Metabolite_in_pathway edges.
        pw_ids: set[str] = set(pathways.keys())

        subcat_ids: set[str] = set()
        for pw_id in pw_ids:
            sc = pathways.get(pw_id, {}).get("subcategory")
            if sc:
                subcat_ids.add(sc)

        cat_ids: set[str] = set()
        for sc in subcat_ids:
            cat = subcategories.get(sc, {}).get("category")
            if cat:
                cat_ids.add(cat)

        # Yield KO nodes. KOs KEGG deleted are not in the cache (step 6 records them in
        # kegg_data["deleted_kos"]) and get no node; get_edges drops their gene edges.
        ko_count = 0
        for ko_id in sorted(ko_ids):
            name = _clean_str(kos[ko_id].get("name", ""))
            yield (_ko_node_id(ko_id), "kegg_term", {"name": name, "level_kind": "ko", "level": 3})
            ko_count += 1
        logger.info(f"MultiKeggAnnotationAdapter.get_nodes: {ko_count} KO nodes")

        # Yield Pathway nodes
        pw_count = 0
        for pw_id in sorted(pw_ids):
            name = _clean_str(pathways.get(pw_id, {}).get("name", ""))
            yield (_pathway_node_id(pw_id), "kegg_term", {"name": name, "level_kind": "pathway", "level": 2})
            pw_count += 1
        logger.info(f"MultiKeggAnnotationAdapter.get_nodes: {pw_count} pathway nodes")

        # Yield Subcategory nodes
        sc_count = 0
        for sc in sorted(subcat_ids):
            name = _clean_str(subcategories.get(sc, {}).get("name", ""))
            yield (_subcat_node_id(sc), "kegg_term", {"name": name, "level_kind": "subcategory", "level": 1})
            sc_count += 1
        logger.info(f"MultiKeggAnnotationAdapter.get_nodes: {sc_count} subcategory nodes")

        # Yield Category nodes
        cat_count = 0
        for cat in sorted(cat_ids):
            name = _clean_str(categories.get(cat, {}).get("name", ""))
            yield (_cat_node_id(cat), "kegg_term", {"name": name, "level_kind": "category", "level": 0})
            cat_count += 1
        logger.info(f"MultiKeggAnnotationAdapter.get_nodes: {cat_count} category nodes")

    def get_edges(self):
        """
        Yield all KEGG edges in order:
        1. gene→KO (gene_has_kegg_ko) from per-strain adapters
        2. KO→Pathway (kegg_term_is_a_kegg_term) from the pruned cache
        3. Pathway→Subcategory (kegg_term_is_a_kegg_term)
        4. Subcategory→Category (kegg_term_is_a_kegg_term)
        """
        kos = self.kegg_data.get("kos", {})
        pathways = self.kegg_data.get("pathways", {})
        subcategories = self.kegg_data.get("subcategories", {})

        # 1. gene → KO edges (KOs KEGG deleted have no node: drop and log them)
        live = {_ko_node_id(k) for k in kos}
        gene_ko_count = 0
        dropped: dict[str, int] = {}
        for adapter in self._strain_adapters:
            for edge in adapter.get_edges():
                if edge[2] not in live:
                    dropped[edge[2]] = dropped.get(edge[2], 0) + 1
                    continue
                yield edge
                gene_ko_count += 1
        logger.info(f"MultiKeggAnnotationAdapter.get_edges: {gene_ko_count} gene→KO edges")
        if dropped:
            logger.warning(
                "MultiKeggAnnotationAdapter: dropped %d gene→KO edges to %d KO(s) deleted from "
                "KEGG: %s", sum(dropped.values()), len(dropped), ", ".join(sorted(dropped)),
            )

        # Collect KOs and pathways actually emitted
        ko_ids = self.all_ko_ids()
        # Cache is pre-pruned (Option B); iterate it directly. See get_nodes for rationale.
        pw_ids: set[str] = set(pathways.keys())

        # 2. KO → Pathway edges
        ko_pw_count = 0
        seen_ko_pw: set[tuple] = set()
        for ko_id in sorted(ko_ids):
            ko_entry = kos.get(ko_id)
            if not ko_entry:
                continue
            for pw_id in ko_entry.get("pathways", []):
                key = (ko_id, pw_id)
                if key in seen_ko_pw:
                    continue
                seen_ko_pw.add(key)
                yield (
                    f"{ko_id}-in-{pw_id}",
                    _ko_node_id(ko_id),
                    _pathway_node_id(pw_id),
                    "kegg_term_is_a_kegg_term",
                    {},
                )
                ko_pw_count += 1
        logger.info(f"MultiKeggAnnotationAdapter.get_edges: {ko_pw_count} KO→Pathway edges")

        # 3. Pathway → Subcategory edges
        pw_sc_count = 0
        seen_pw_sc: set[tuple] = set()
        for pw_id in sorted(pw_ids):
            sc = pathways.get(pw_id, {}).get("subcategory")
            if not sc:
                continue
            key = (pw_id, sc)
            if key in seen_pw_sc:
                continue
            seen_pw_sc.add(key)
            yield (
                f"{pw_id}-in-{sc}",
                _pathway_node_id(pw_id),
                _subcat_node_id(sc),
                "kegg_term_is_a_kegg_term",
                {},
            )
            pw_sc_count += 1
        logger.info(
            f"MultiKeggAnnotationAdapter.get_edges: {pw_sc_count} Pathway→Subcategory edges"
        )

        # 4. Subcategory → Category edges
        subcat_ids: set[str] = set()
        for pw_id in pw_ids:
            sc = pathways.get(pw_id, {}).get("subcategory")
            if sc:
                subcat_ids.add(sc)
        sc_cat_count = 0
        for sc in sorted(subcat_ids):
            cat = subcategories.get(sc, {}).get("category")
            if not cat:
                continue
            yield (
                f"{sc}-in-{cat}",
                _subcat_node_id(sc),
                _cat_node_id(cat),
                "kegg_term_is_a_kegg_term",
                {},
            )
            sc_cat_count += 1
        logger.info(
            f"MultiKeggAnnotationAdapter.get_edges: {sc_cat_count} Subcategory→Category edges"
        )


# ---------------------------------------------------------------------------
# COG category + Cyanorak role + tIGR role annotation
# ---------------------------------------------------------------------------

# Standard COG functional category letter codes and names (NCBI/EggNOG).
COG_FUNCTIONAL_CATEGORIES: dict[str, str] = {
    "J": "Translation, ribosomal structure and biogenesis",
    "A": "RNA processing and modification",
    "K": "Transcription",
    "L": "Replication, recombination and repair",
    "B": "Chromatin structure and dynamics",
    "D": "Cell cycle control, cell division, chromosome partitioning",
    "Y": "Nuclear structure",
    "V": "Defense mechanisms",
    "T": "Signal transduction mechanisms",
    "M": "Cell wall/membrane/envelope biogenesis",
    "N": "Cell motility",
    "Z": "Cytoskeleton",
    "W": "Extracellular structures",
    "U": "Intracellular trafficking, secretion, and vesicular transport",
    "O": "Post-translational modification, protein turnover, chaperones",
    "X": "Mobilome: prophages, transposons",
    "C": "Energy production and conversion",
    "G": "Carbohydrate transport and metabolism",
    "E": "Amino acid transport and metabolism",
    "F": "Nucleotide transport and metabolism",
    "H": "Coenzyme transport and metabolism",
    "I": "Lipid transport and metabolism",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolites biosynthesis, transport and catabolism",
    "R": "General function prediction only",
    "S": "Function unknown",
}


def _cog_cat_node_id(letter: str) -> str:
    """Node ID for a COG functional category letter."""
    return f"cog.category:{letter}"


def _cyanorak_role_node_id(code: str) -> str:
    """Node ID for a Cyanorak role code (unknown to bioregistry; raw string)."""
    return f"cyanorak.role:{code}"


def _tigr_role_node_id(code: str) -> str:
    """Node ID for a tIGR role code (unknown to bioregistry; raw string)."""
    return f"tigr.role:{code}"


def _tigr_mainrole_node_id(mainrole: str) -> str:
    """Node ID for a TIGR mainrole — same house-minted prefix as subroles
    (one prefix per ontology, CyanorakRole precedent); local id is a slug,
    never numeric, so it cannot collide with subrole codes."""
    return f"tigr.role:{mainrole_slug(mainrole)}"


def _role_depth(code: str, role_tree: dict[str, dict]) -> int:
    """
    Compute hierarchy depth for a CyanorakRole code by walking ``parent`` pointers.

    Roots (no parent) → 0. Secondary roles → 1. Sub-roles → 2.
    """
    depth = 0
    cur = code
    while True:
        entry = role_tree.get(cur)
        if entry is None or entry.get("parent") is None:
            return depth
        cur = entry["parent"]
        depth += 1


class CogRoleAnnotationAdapter:
    """
    Per-strain adapter: reads gene_annotations_merged.json and yields
    gene→COG category, gene→CyanorakRole, and gene→TigrRole edges.

    Args:
        genome_dir: directory containing ``gene_annotations_merged.json``
        test_mode: if True, stop after 100 edges per edge type
    """

    def __init__(self, genome_dir: Path, test_mode: bool = False,
                 tigr_roles: dict | None = None, ncbifam_ref: dict | None = None) -> None:
        self.genome_dir = Path(genome_dir)
        self.test_mode = test_mode
        self.tigr_roles = tigr_roles
        self.ncbifam_ref = ncbifam_ref
        self._genes: dict = {}
        self._load()

    def _load(self) -> None:
        from multiomics_kg.utils.annotations_cache import load_merged_annotations
        self._genes = load_merged_annotations(self.genome_dir)

    def get_all_cyanorak_codes(self) -> set[tuple[str, str]]:
        """Return all (code, description) pairs from cyanorak_Role across all genes."""
        codes: set[tuple[str, str]] = set()
        for gene in self._genes.values():
            roles = gene.get("cyanorak_Role") or []
            descs = gene.get("cyanorak_Role_description") or []
            for code, desc in zip(roles, descs):
                if code:
                    codes.add((code, desc or ""))
        return codes

    def get_all_tigr_codes(self) -> set[tuple[str, str]]:
        """Return all (code, description) pairs from tIGR_Role across all genes."""
        codes: set[tuple[str, str]] = set()
        for gene in self._genes.values():
            roles = gene.get("tIGR_Role") or []
            descs = gene.get("tIGR_Role_description") or []
            for code, desc in zip(roles, descs):
                if code:
                    codes.add((code, desc or ""))
        return codes

    def _gene_tigr_roles(self, gene: dict) -> dict[str, dict]:
        """{role_code: edge_props} for one gene — curated (tIGR_Role) merged with
        equivalog-inferred (ncbifam_ids); one entry per role."""
        roles: dict[str, dict] = {}
        for code in gene.get("tIGR_Role") or []:
            if code:
                roles[code] = dict(_CYANORAK_EDGE_PROPS)
        if self.tigr_roles and self.ncbifam_ref:
            for code in inferred_roles(gene.get("ncbifam_ids"), self.tigr_roles, self.ncbifam_ref):
                if code in roles:
                    roles[code] = {
                        "sources": sorted(set(roles[code]["sources"]) | set(_INFERRED_TIGR_EDGE_PROPS["sources"])),
                        "evidence": "curated",
                    }
                else:
                    roles[code] = dict(_INFERRED_TIGR_EDGE_PROPS)
        return roles

    def get_inferred_tigr_codes(self) -> set[str]:
        """Role codes reached by any gene of this strain through the equivalog gate."""
        if not (self.tigr_roles and self.ncbifam_ref):
            return set()
        out: set[str] = set()
        for gene in self._genes.values():
            out.update(inferred_roles(gene.get("ncbifam_ids"), self.tigr_roles, self.ncbifam_ref))
        return out

    def get_edges(self):
        """
        Yield gene→COG category, gene→CyanorakRole, and gene→TigrRole edges.

        Edge 5-tuples: ``(edge_id, src_node_id, tgt_node_id, edge_label, properties)``
        Missing fields (e.g. Alteromonas has no cyanorak/tIGR roles) are silently skipped.
        """
        cog_count = cyr_count = tigr_count = 0
        for locus_tag, gene in self._genes.items():
            # gene → COG functional category
            for letter in gene.get("cog_category") or []:
                if not letter:
                    continue
                yield (
                    f"{locus_tag}-cogcat-{letter}",
                    _gene_node_id(locus_tag),
                    _cog_cat_node_id(letter),
                    "gene_in_cog_category",
                    dict(_COG_EDGE_PROPS),
                )
                cog_count += 1
                if self.test_mode and cog_count >= 100:
                    logger.debug(
                        f"CogRoleAnnotationAdapter({self.genome_dir.name}): test_mode stop (COG)"
                    )
                    return

            # gene → Cyanorak role
            for code in gene.get("cyanorak_Role") or []:
                if not code:
                    continue
                yield (
                    f"{locus_tag}-cyrole-{code}",
                    _gene_node_id(locus_tag),
                    _cyanorak_role_node_id(code),
                    "gene_has_cyanorak_role",
                    dict(_CYANORAK_EDGE_PROPS),
                )
                cyr_count += 1
                if self.test_mode and cyr_count >= 100:
                    logger.debug(
                        f"CogRoleAnnotationAdapter({self.genome_dir.name}): test_mode stop (CyanorakRole)"
                    )
                    return

            # gene → tIGR role (curated ∪ equivalog-inferred, merged per role)
            for code, props in sorted(self._gene_tigr_roles(gene).items()):
                yield (
                    f"{locus_tag}-tigrrole-{code}",
                    _gene_node_id(locus_tag),
                    _tigr_role_node_id(code),
                    "gene_has_tigr_role",
                    props,
                )
                tigr_count += 1
                if self.test_mode and tigr_count >= 100:
                    logger.debug(
                        f"CogRoleAnnotationAdapter({self.genome_dir.name}): test_mode stop (TigrRole)"
                    )
                    return

        logger.debug(
            f"CogRoleAnnotationAdapter({self.genome_dir.name}): "
            f"{cog_count} COG cat + {cyr_count} CyanorakRole + {tigr_count} TigrRole edges"
        )


class MultiCogRoleAnnotationAdapter:
    """
    Multi-strain adapter: owns all COG functional category, CyanorakRole, and
    TigrRole graph content.

    Creates:
    - ``CogFunctionalCategory`` nodes (25 standard letters, hardcoded).
    - ``CyanorakRole`` nodes (full tree from ``role_tree_file``; all ~172 nodes).
    - ``TigrRole`` nodes: two levels — subroles (level 1) from codes present in at
      least one strain's gene annotations ∪ ``extra_tigr_roles``, plus their
      deduped mainroles (level 0).
    - ``gene_in_cog_category`` edges from per-strain adapters (all strains).
    - ``gene_has_cyanorak_role`` edges from per-strain adapters (Pro/Syn only).
    - ``cyanorak_role_is_a_cyanorak_role`` hierarchy edges (full tree).
    - ``gene_has_tigr_role`` edges from per-strain adapters: Cyanorak-curated
      (Pro/Syn strains) ∪ equivalog-NCBIfam-inferred (all strains), merged
      per (gene, role).
    - ``tigr_role_is_a_tigr_role`` hierarchy edges (subrole → mainrole).

    Args:
        genome_config_file: path to ``cyanobacteria_genomes.csv``
        role_tree_file: path to ``data/cyanorak_roles.csv``
        test_mode: passed to per-strain adapters (stop after 100 edges per type)
    """

    def __init__(
        self,
        genome_config_file: str,
        role_tree_file: Path,
        test_mode: bool = False,
        extra_tigr_roles: dict[str, str] | None = None,
        tigr_roles: dict | None = None,
        ncbifam_ref: dict | None = None,
    ) -> None:
        self.test_mode = test_mode
        self.role_tree = parse_cyanorak_role_tree(Path(role_tree_file))
        logger.info(f"MultiCogRoleAnnotationAdapter: loaded {len(self.role_tree)} Cyanorak role nodes")
        # {code: "Main / Sub"} for TIGR roles reached only by NCBIfam inference
        # (bridge or equivalog gene edge) and absent from every strain's Cyanorak data.
        self.extra_tigr_roles: dict[str, str] = dict(extra_tigr_roles or {})
        # Task 6: archive + NCBIfam reference for inferred gene edges.
        self.tigr_roles = tigr_roles
        self.ncbifam_ref = ncbifam_ref
        self._strain_adapters: list[CogRoleAnnotationAdapter] = []
        self._build_strain_adapters(genome_config_file)

    def _build_strain_adapters(self, genome_config_file: str) -> None:
        with open(genome_config_file, newline="", encoding="utf-8") as fh:
            lines = [line for line in fh if not line.lstrip().startswith("#")]
        reader = csv.DictReader(lines)
        for row in reader:
            data_dir = row.get("data_dir", "").strip()
            if not data_dir:
                continue
            self._strain_adapters.append(
                CogRoleAnnotationAdapter(genome_dir=Path(data_dir), test_mode=self.test_mode,
                                         tigr_roles=self.tigr_roles, ncbifam_ref=self.ncbifam_ref)
            )
        logger.info(
            f"MultiCogRoleAnnotationAdapter: loaded {len(self._strain_adapters)} strain adapters"
        )

    def _all_tigr_codes(self) -> dict[str, str]:
        """All (code → compound description) pairs: Cyanorak-observed ∪ extra_tigr_roles.
        Cyanorak's text wins when both name a code (they are identical in practice —
        110/110 measured)."""
        codes: dict[str, str] = {}
        for adapter in self._strain_adapters:
            for code, desc in adapter.get_all_tigr_codes():
                if code not in codes:
                    codes[code] = desc
        for code, desc in self.extra_tigr_roles.items():
            codes.setdefault(code, desc)
        return codes

    def _tigr_nodes(self) -> tuple[list[tuple[str, dict]], list[tuple[str, str]]]:
        """Compute (nodes, is_a pairs) for the TigrRole ontology.

        nodes: [(node_id, props)] — subroles (level 1) then mainroles (level 0, deduped).
        pairs: [(subrole_id, mainrole_id)].
        """
        nodes: list[tuple[str, dict]] = []
        pairs: list[tuple[str, str]] = []
        mainroles: dict[str, str] = {}  # node_id -> mainrole text
        for code, desc in sorted(self._all_tigr_codes().items()):
            main, sub = split_role_name(desc)
            if sub is None or not main:
                nodes.append((_tigr_role_node_id(code),
                              {"code": code, "name": _clean_str(desc),
                               "level": 0, "level_kind": "tigr_mainrole"}))
                continue
            nodes.append((_tigr_role_node_id(code),
                          {"code": code, "name": _clean_str(desc),
                           "level": 1, "level_kind": "tigr_subrole"}))
            mid = _tigr_mainrole_node_id(main)
            mainroles.setdefault(mid, main)
            pairs.append((_tigr_role_node_id(code), mid))
        for mid, main in sorted(mainroles.items()):
            nodes.append((mid, {"code": mainrole_slug(main), "name": _clean_str(main),
                                "level": 0, "level_kind": "tigr_mainrole"}))
        return nodes, pairs

    def tigr_role_node_ids(self) -> set[str]:
        """Every TigrRole node id get_nodes() emits (for bridge dangling guards)."""
        return {nid for nid, _ in self._tigr_nodes()[0]}

    def inferred_tigr_codes(self) -> set[str]:
        """Union of every strain's equivalog-reached role codes."""
        out: set[str] = set()
        for adapter in self._strain_adapters:
            out |= adapter.get_inferred_tigr_codes()
        return out

    def get_nodes(self):
        """
        Yield COG functional category, CyanorakRole, and TigrRole nodes.

        1. 25 COG functional category nodes (always, hardcoded).
        2. All CyanorakRole nodes from the full parsed tree (always all ~172).
        3. TigrRole nodes: two levels — subroles (level 1) from codes present in at
           least one strain's gene annotations ∪ extra_tigr_roles, plus their
           deduped mainroles (level 0); codes with no compound name are roots (level 0).
        """
        # 1. COG functional category nodes
        cog_count = 0
        for letter, name in sorted(COG_FUNCTIONAL_CATEGORIES.items()):
            yield (
                _cog_cat_node_id(letter),
                "cog functional category",
                {"code": letter, "name": _clean_str(name), "level": 0},
            )
            cog_count += 1
        logger.info(f"MultiCogRoleAnnotationAdapter.get_nodes: {cog_count} COG category nodes")

        # 2. CyanorakRole nodes — full tree (all entries, not just leaf codes in data)
        cyr_count = 0
        for code, entry in sorted(self.role_tree.items()):
            yield (
                _cyanorak_role_node_id(code),
                "cyanorak role",
                {
                    "code": code,
                    "name": _clean_str(full_role_description(code, self.role_tree)),
                    "level": _role_depth(code, self.role_tree),
                },
            )
            cyr_count += 1
        logger.info(f"MultiCogRoleAnnotationAdapter.get_nodes: {cyr_count} CyanorakRole nodes")

        # 3. TigrRole nodes — Cyanorak-observed ∪ inference-reached codes, two levels
        tigr_nodes, _ = self._tigr_nodes()
        for node_id, props in tigr_nodes:
            yield (node_id, "tigr role", props)
        logger.info(f"MultiCogRoleAnnotationAdapter.get_nodes: {len(tigr_nodes)} TigrRole nodes "
                    f"({sum(1 for _, p in tigr_nodes if p['level'] == 1)} subroles, "
                    f"{sum(1 for _, p in tigr_nodes if p['level'] == 0)} mainroles/roots)")

    def get_edges(self):
        """
        Yield all COG/role edges:
        1. gene→COG category (all strains)
        2. gene→CyanorakRole (Pro/Syn strains; Alteromonas silently yields nothing)
        3. gene→TigrRole: Cyanorak-curated (Pro/Syn strains) ∪ equivalog-NCBIfam-
           inferred (all strains), merged per (gene, role)
        4. CyanorakRole→parent (full hierarchy tree)
        5. TigrRole→mainrole (subrole → mainrole hierarchy)
        """
        # 1–3. Per-strain gene→* edges
        cog_count = cyr_count = tigr_count = 0
        for adapter in self._strain_adapters:
            for edge in adapter.get_edges():
                label = edge[3]
                if label == "gene_in_cog_category":
                    cog_count += 1
                elif label == "gene_has_cyanorak_role":
                    cyr_count += 1
                elif label == "gene_has_tigr_role":
                    tigr_count += 1
                yield edge

        logger.info(
            f"MultiCogRoleAnnotationAdapter.get_edges: "
            f"{cog_count} gene→COG cat, {cyr_count} gene→CyanorakRole, "
            f"{tigr_count} gene→TigrRole edges"
        )

        # 4. CyanorakRole hierarchy: child → parent
        hier_count = 0
        for code, entry in sorted(self.role_tree.items()):
            parent = entry.get("parent")
            if not parent:
                continue
            yield (
                f"{code}-is_a-{parent}",
                _cyanorak_role_node_id(code),
                _cyanorak_role_node_id(parent),
                "cyanorak_role_is_a_cyanorak_role",
                {},
            )
            hier_count += 1

        logger.info(
            f"MultiCogRoleAnnotationAdapter.get_edges: {hier_count} CyanorakRole hierarchy edges"
        )

        # 5. TigrRole hierarchy: subrole → mainrole
        _, pairs = self._tigr_nodes()
        for sub_id, main_id in pairs:
            yield (
                f"{sub_id.split(':', 1)[1]}-tigr_is_a-{main_id.split(':', 1)[1]}",
                sub_id,
                main_id,
                "tigr_role_is_a_tigr_role",
                {},
            )
        logger.info(f"MultiCogRoleAnnotationAdapter.get_edges: {len(pairs)} TigrRole is_a edges")


# ---------------------------------------------------------------------------
# Pfam domain annotation: gene→Pfam edges + Pfam/PfamClan nodes
# ---------------------------------------------------------------------------

def _pfam_node_id(pf_accession: str) -> str:
    """Normalize a Pfam accession to the node ID format."""
    return normalize_curie(f"pfam:{pf_accession}") or f"pfam:{pf_accession}"


def _pfam_clan_node_id(clan_accession: str) -> str:
    """Normalize a PfamClan accession to the node ID format."""
    return normalize_curie(f"pfam.clan:{clan_accession}") or f"pfam.clan:{clan_accession}"


class PfamAnnotationAdapter:
    """
    Per-strain adapter: reads gene_annotations_merged.json and yields gene→Pfam edges.

    Args:
        genome_dir: directory containing ``gene_annotations_merged.json``
        test_mode: if True, stop after 100 edges
    """

    def __init__(self, genome_dir: Path, test_mode: bool = False) -> None:
        self.genome_dir = Path(genome_dir)
        self.test_mode = test_mode
        self._genes: dict = {}
        self._load()

    def _load(self) -> None:
        from multiomics_kg.utils.annotations_cache import load_merged_annotations
        self._genes = load_merged_annotations(self.genome_dir)

    def get_all_pfam_ids(self) -> set[str]:
        """Return all PF* IDs directly referenced by any gene in this strain."""
        ids: set[str] = set()
        for gene in self._genes.values():
            for pf_id in gene.get("pfam_ids") or []:
                if pf_id:
                    ids.add(pf_id)
        return ids

    def get_edges(self):
        """
        Yield gene→Pfam edges as 5-tuples::

            (edge_id, gene_node_id, pfam_node_id, edge_label, properties)
        """
        count = 0
        for locus_tag, gene in self._genes.items():
            for pf_id in gene.get("pfam_ids") or []:
                if not pf_id:
                    continue
                yield (
                    f"{locus_tag}-has_pfam-{pf_id}",
                    _gene_node_id(locus_tag),
                    _pfam_node_id(pf_id),
                    "gene_has_pfam",
                    annotation_edge_props(gene, "pfam_ids", pf_id),
                )
                count += 1
                if self.test_mode and count >= 100:
                    logger.debug(
                        f"PfamAnnotationAdapter({self.genome_dir.name}): test_mode stop at {count}"
                    )
                    return
        logger.debug(f"PfamAnnotationAdapter({self.genome_dir.name}): yielded {count} gene→Pfam edges")


class MultiPfamAnnotationAdapter:
    """
    Multi-strain adapter: owns all Pfam graph content.

    Creates:
    - ``Pfam`` domain nodes (only those referenced by genes, ~2K).
    - ``PfamClan`` superfamily nodes (only clans referenced by emitted domains).
    - ``gene_has_pfam`` edges from per-strain gene annotations.
    - ``pfam_in_pfam_clan`` edges (domain → clan).

    Args:
        genome_config_file: path to ``cyanobacteria_genomes.csv``
        cache_root: project-level cache directory (e.g. ``Path("cache/data")``)
        test_mode: passed to per-strain adapters (stop after 100 edges)
        cache: ignored (kept for the adapter signature); the Pfam reference is
            built by prepare_data step 9, not at KG build time
    """

    def __init__(
        self,
        genome_config_file: str,
        cache_root: Path,
        test_mode: bool = False,
        cache: bool = True,
    ) -> None:
        self.test_mode = test_mode
        # Read-only: the committed reference is built by prepare_data step 9, never at KG build.
        self.pfam_data = load_pfam_data(cache_root)
        self._strain_adapters: list[PfamAnnotationAdapter] = []
        self._build_strain_adapters(genome_config_file)

    def _build_strain_adapters(self, genome_config_file: str) -> None:
        with open(genome_config_file, newline="", encoding="utf-8") as fh:
            lines = [line for line in fh if not line.lstrip().startswith("#")]
        reader = csv.DictReader(lines)
        for row in reader:
            data_dir = row.get("data_dir", "").strip()
            if not data_dir:
                continue
            self._strain_adapters.append(
                PfamAnnotationAdapter(genome_dir=Path(data_dir), test_mode=self.test_mode)
            )
        logger.info(f"MultiPfamAnnotationAdapter: loaded {len(self._strain_adapters)} strain adapters")

    def _all_pfam_ids(self) -> set[str]:
        """Collect all PF* IDs referenced across all strains."""
        ids: set[str] = set()
        for adapter in self._strain_adapters:
            ids |= adapter.get_all_pfam_ids()
        return ids

    def all_pfam_ids(self) -> set[str]:
        """Public accessor: the exact set of Pfam node IDs this adapter emits.

        Consumed by MultiInterproAnnotationAdapter to prune the Pfam→InterproEntry
        bridge to existing Pfam nodes (mirrors MultiKeggAnnotationAdapter.all_ko_ids()
        feeding BRITE pruning)."""
        return self._all_pfam_ids()

    def get_nodes(self):
        """
        Yield Pfam domain nodes and PfamClan nodes.

        1. Pfam domain nodes — only PF* IDs referenced by at least one gene.
        2. PfamClan nodes — only clans referenced by at least one emitted domain.
        """
        all_pf_ids = self._all_pfam_ids()
        logger.info(f"MultiPfamAnnotationAdapter: {len(all_pf_ids)} unique Pfam IDs across all strains")

        # Track which clans are referenced by emitted domains
        referenced_clans: dict[str, str] = {}  # clan_accession -> clan_name

        # 1. Pfam domain nodes
        pfam_count = 0
        missing_count = 0
        for pf_id in sorted(all_pf_ids):
            entry = self.pfam_data.by_accession.get(pf_id)
            if entry is None:
                missing_count += 1
                # Emit node with just the ID as name
                yield (
                    _pfam_node_id(pf_id),
                    "pfam",
                    {"name": pf_id, "short_name": pf_id, "level": 1},
                )
                pfam_count += 1
                continue

            yield (
                _pfam_node_id(pf_id),
                "pfam",
                {
                    "name": _clean_str(entry.description),
                    "short_name": _clean_str(entry.shortname),
                    "level": 1,
                },
            )
            pfam_count += 1

            if entry.clan_accession and entry.clan_name:
                referenced_clans[entry.clan_accession] = entry.clan_name

        if missing_count:
            logger.warning(
                f"MultiPfamAnnotationAdapter: {missing_count} Pfam IDs not found in reference data"
            )
        logger.info(f"MultiPfamAnnotationAdapter.get_nodes: {pfam_count} Pfam domain nodes")

        # 2. PfamClan nodes
        clan_count = 0
        for clan_acc in sorted(referenced_clans):
            clan_name = referenced_clans[clan_acc]
            yield (
                _pfam_clan_node_id(clan_acc),
                "pfam_clan",
                {"name": _clean_str(clan_name), "level": 0},
            )
            clan_count += 1
        logger.info(f"MultiPfamAnnotationAdapter.get_nodes: {clan_count} PfamClan nodes")

    def get_edges(self):
        """
        Yield all Pfam edges:
        1. gene→Pfam (gene_has_pfam) from per-strain adapters
        2. Pfam→PfamClan (pfam_in_pfam_clan) for domains that have a clan
        """
        # 1. gene → Pfam edges
        gene_pfam_count = 0
        for adapter in self._strain_adapters:
            for edge in adapter.get_edges():
                yield edge
                gene_pfam_count += 1
        logger.info(f"MultiPfamAnnotationAdapter.get_edges: {gene_pfam_count} gene→Pfam edges")

        # 2. Pfam → PfamClan edges
        all_pf_ids = self._all_pfam_ids()
        clan_edge_count = 0
        for pf_id in sorted(all_pf_ids):
            entry = self.pfam_data.by_accession.get(pf_id)
            if entry is None or not entry.clan_accession:
                continue
            yield (
                f"{pf_id}-in_clan-{entry.clan_accession}",
                _pfam_node_id(pf_id),
                _pfam_clan_node_id(entry.clan_accession),
                "pfam_in_pfam_clan",
                {},
            )
            clan_edge_count += 1
        logger.info(
            f"MultiPfamAnnotationAdapter.get_edges: {clan_edge_count} Pfam→PfamClan edges"
        )
