---
name: omics-edge-snapshot
description: Snapshot and compare expression edge counts (Changes_expression_of from Experiment nodes) in the Neo4j knowledge graph. Use before and after omics adapter changes to verify no edges were lost. Detects per-paper regressions (lost edges) vs improvements (gained edges from better ID resolution). Backward compatible with old snapshots that used condition_edges/coculture_edges.
argument-hint: [--save NAME | --compare NAME | --list]
user-invocable: true
allowed-tools: Read, Bash(uv *), Bash(docker exec *), Bash(docker compose *)
---

# Omics Edge Snapshot Skill

Capture and compare expression edge counts per publication before and after changes to the omics adapter or prepare_data pipeline. The graph uses a single edge type for expression data:

- `Changes_expression_of` -- source is an `Experiment` node, target is a `Gene` node

Publications are linked to experiments via `Has_experiment` edges (`Publication -> Experiment`). Ensures that rebuilds don't silently lose valid edges.

## Quick Start

```bash
# Step 1 -- before the rebuild: capture baseline
uv run python .claude/skills/omics-edge-snapshot/omics_edge_snapshot.py --save baseline

# ... rebuild: docker compose up -d --build, or create_knowledge_graph.py + reimport ...
#     (the build uses ~22 GB: run no full unit suite or other heavy job until it is deployed)

# Step 2 -- after the rebuild: compare
uv run python .claude/skills/omics-edge-snapshot/omics_edge_snapshot.py --compare baseline

# List saved snapshots
uv run python .claude/skills/omics-edge-snapshot/omics_edge_snapshot.py --list

# Compare two saved snapshots (no live Neo4j required)
uv run python .claude/skills/omics-edge-snapshot/omics_edge_snapshot.py --compare before --against after
```

## What It Captures

For each snapshot:

| Metric | Description |
|--------|-------------|
| `total_edges` | Count of `Changes_expression_of` edges (Experiment -> Gene) |
| `per_publication` | Edge count per DOI (via `Publication -[:Has_experiment]-> Experiment -[:Changes_expression_of]-> Gene`) |
| `per_publication_by_direction` | Breakdown into `up` / `down` per publication |
| `by_organism` | Counts grouped by the target gene's `organism_name` property |
| `per_publication_genes` | Set of locus_tags with edges per publication (for gene-level diff) |
| `total_Derived_metric_flags_gene` | Total boolean-DM flag edges (Experiment → DM → Gene) |
| `total_Derived_metric_classifies_gene` | Total categorical-DM classify edges |
| `total_Derived_metric_quantifies_gene` | Total numeric-DM quantify edges |
| `dm_edges_per_publication` | Nested dict: `{edge_type: {doi: count}}` per publication |
| `metabolism.nodes` | `{Reaction, Metabolite, MetaboliteClass, ChemicalRole: count}` |
| `metabolism.edges` | `{Gene_catalyzes_reaction, Reaction_has_metabolite, Reaction_in_kegg_pathway, Organism_has_metabolite, Metabolite_in_pathway, Tcdb_family_transports_metabolite, Tcdb_family_transports_chemical_role, Metabolite_is_stereo_form_of, Metabolite_is_enantiomer_of, Metabolite_in_metabolite_class, Assay_quantifies_metabolite, Assay_flags_metabolite: count}` (keys absent from an older snapshot compare as 0) |
| `metabolism.kegg_term_by_level_kind` | `{ko, pathway, subcategory, category: count}` |

## Key Cypher Queries

```cypher
-- Total edges
MATCH ()-[r:Changes_expression_of]->() RETURN count(r) AS total

-- Per publication
MATCH (pub:Publication)-[:Has_experiment]->(e:Experiment)-[r:Changes_expression_of]->(g:Gene)
RETURN pub.doi AS publication, count(r) AS edges

-- By organism
MATCH (e:Experiment)-[r:Changes_expression_of]->(g:Gene)
RETURN g.organism_name AS organism, count(r) AS edges
```

## Interpreting the Report

| Outcome | Meaning | Action |
|---------|---------|--------|
| **No regressions** | All publications kept or gained edges | Proceed |
| **IMPROVED** | Publication gained edges | Better ID resolution -- expected after resolve stage |
| **NEW** | New publication appeared | New data added |
| **LOST** (regression) | Publication lost edges | Investigate -- check `_resolved.csv`, re-run `/check-gene-ids` |
| **GONE** (regression) | Publication disappeared entirely | Investigate -- paperconfig issue or adapter bug |

**Exit code**: 0 if no regressions, 1 if any publication lost edges or disappeared.

### Dangling edge removal is expected

When the `resolve_paper_ids.py` stage (prepare_data step 4) creates `_resolved.csv` files, the omics adapter skips rows where `locus_tag` is NaN instead of creating dangling edges. This means:
- **Total edges may decrease** (dangling edges removed) -- this is correct behaviour
- **Per-publication matched counts should stay the same or increase** (better resolution)

### Gene-set capture (fixed 2026-08-06)

`per_publication_genes` is captured by joining the locus_tags into a single
space-separated string **inside Cypher** (`reduce`), not by returning a Cypher list.

`--format plain` renders a list as `["a", "b", "c"]` — commas *inside* one logical
field — so `run_cypher`'s `csv.reader` split the row mid-list and each publication
kept only its first gene, stored as a malformed token like `'["MIT1002_00065"'`.
Edge counts were never affected, which is why the corruption went unnoticed: the
only symptom was a spurious `lost: 1 / gained: 1` on any publication whose
`collect()` ordering shifted between runs.

Two safeguards now exist:

- The query also returns `size(gs)`, and the parser **exits 1** if the number of
  parsed genes disagrees — a future output-format change fails loudly instead of
  silently truncating.
- Comparisons involving a pre-fix snapshot detect the malformed tokens and **skip**
  the gene-level diff with a warning, rather than reporting every real gene as
  "gained". Edge-count comparison is unaffected; re-capture the baseline to
  re-enable the diff.

Verified: a 5,871-gene publication round-trips as a single ~76 KB CSV field with no
wrapping. Locus_tags contain no whitespace, so the space join is unambiguous, and
`reduce` avoids an APOC dependency.

### Backward compatibility

When comparing against old snapshots that stored `condition_edges` and `coculture_edges` separately (from the pre-Experiment-node era), the tool sums them to compute the old total. The comparison works correctly across format versions.

### DerivedMetric evidence (Plan 3)

Snapshot also captures DerivedMetric edge counts alongside `Changes_expression_of`. Regression detection works the same way: a rebuild that loses DM edges flows into the regressions list + exit code 1. The DerivedMetric totals section is only printed in comparison reports when either snapshot carries DM edges — keeps pre-Plan-3 reports uncluttered.

### Metabolite identity rebuild (2026-10)

The metabolite-identity rebuild legitimately lowers `Metabolite`, `Reaction_has_metabolite`, `Organism_has_metabolite` and `Tcdb_family_transports_metabolite`, so the metabolism block will print regression flags that are expected. Judge them against the expected deltas, not the flags. Approximate figures: `Metabolite` 3,356 -> 3,203; `Tcdb_family_transports_metabolite` 11,263 -> 10,790 (392 edges became role edges, plus merge dedup); new: 111 `ChemicalRole`, 445 `MetaboliteClass`, 392 `Tcdb_family_transports_chemical_role`, 1,151 `Metabolite_in_metabolite_class`, 68 `Metabolite_is_stereo_form_of`, 28 `Metabolite_is_enantiomer_of`. Final numbers: `docs/kg-changes/metabolite-identity-and-classes.md`. Expression-edge regressions are still real regressions.

### Metabolism layer (Phase 1.2 / 1.2.1)

Snapshot also captures Reaction + Metabolite node counts, all 5 metabolism edge counts (`Gene_catalyzes_reaction`, `Reaction_has_metabolite`, `Reaction_in_kegg_pathway`, `Organism_has_metabolite`, `Metabolite_in_pathway`), and the `KeggTerm` count broken down by `level_kind` (catches reaction-only pathway nodes added in 1.2.1). Comparison flags any negative delta as a regression. Increases are reported plainly — they're expected for `Metabolite_in_pathway` (0 in pre-1.2.1 baselines) and a small uptick (~5) on KeggTerm pathway count due to 1.2.1's reverted `91047f9` filter. The metabolism block is only printed when either snapshot carries metabolism data.

## Snapshot Files

Snapshots are saved to `.claude/skills/omics-edge-snapshot/snapshots/<name>.json`.

Suggested naming convention:
- `baseline` -- the current production graph before any changes
- `pre_experiment_redesign` -- last snapshot before the Experiment node migration
- `post_resolve` -- after running prepare_data steps 3+4
- `post_rebuild` -- after a full Docker rebuild

## Workflow

When invoked (e.g., `/omics-edge-snapshot --save baseline`):

1. If `--save NAME`: run the script to query live Neo4j and write `snapshots/NAME.json`
2. If `--compare NAME`: query live Neo4j for current state, load the saved snapshot, print comparison
3. If `--compare NAME --against OTHER`: load both snapshots and compare (no live Neo4j needed)
4. Check exit code: 0 = OK, 1 = regressions found
5. For any LOST/GONE publication, run `/check-gene-ids "Paper Name"` to diagnose

## Connection

Uses `docker exec deploy cypher-shell -u neo4j -p neo4j` (same as `gene-protein-quality` skill). Requires the Docker stack to be running:

```bash
docker compose up -d
```
