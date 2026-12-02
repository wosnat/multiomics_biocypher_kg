"""
Expression edge data quality tests for the multi-omics knowledge graph.

Validates Changes_expression_of edges (from Experiment nodes to Gene nodes),
which carry quantitative data from 28+ differential expression studies.
Bad data types or invalid values would silently break downstream LLM analysis.

Checks:
- log2_fold_change and adjusted_p_value are stored as floats (not strings)
- adjusted_p_value is in [0, 1]
- expression_direction is only 'up' or 'down', and absent exactly when log2_fold_change = 0
- Experiment nodes have required properties (control, name)
- Every Experiment is linked to a Publication via Has_experiment
- All expression edges source from Experiment nodes and target Gene nodes
"""

import pytest

from multiomics_kg.vocab.non_de_evidence import EXTENDED_OMICS_TYPES


pytestmark = pytest.mark.kg


# ---------------------------------------------------------------------------
# Edge existence
# ---------------------------------------------------------------------------

def test_expression_edges_exist(run_query):
    """At least one Changes_expression_of edge must exist."""
    result = run_query(
        "MATCH ()-[e:Changes_expression_of]->() RETURN count(e) AS cnt"
    )
    assert result[0]["cnt"] > 0, "No Changes_expression_of edges found"


def test_expression_edge_count_minimum(run_query):
    """
    With 28+ studies across multiple strains, expect tens of thousands of edges.
    A low count indicates an import failure.
    """
    result = run_query(
        "MATCH ()-[e:Changes_expression_of]->() RETURN count(e) AS cnt"
    )
    cnt = result[0]["cnt"]
    assert cnt > 10_000, (
        f"Only {cnt} expression edges found; expected > 10,000 "
        f"from 28+ differential expression studies"
    )


# ---------------------------------------------------------------------------
# Numeric data types (type correctness)
# ---------------------------------------------------------------------------

def test_log2_fold_change_is_numeric(run_query):
    """
    log2_fold_change must be stored as a float.
    BioCypher imports floats correctly; this catches regressions where
    the adapter emits strings (e.g., '1.23' instead of 1.23).
    """
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.log2_fold_change IS NOT NULL
        WITH e.log2_fold_change AS fc
        WHERE fc <> toFloat(toString(fc))
        RETURN count(*) AS bad_rows
    """)
    assert result[0]["bad_rows"] == 0, (
        f"{result[0]['bad_rows']} expression edges have non-numeric log2_fold_change"
    )


def test_adjusted_p_value_is_numeric(run_query):
    """adjusted_p_value must be stored as a float, not a string."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.adjusted_p_value IS NOT NULL
        WITH e.adjusted_p_value AS padj
        WHERE padj <> toFloat(toString(padj))
        RETURN count(*) AS bad_rows
    """)
    assert result[0]["bad_rows"] == 0, (
        f"{result[0]['bad_rows']} expression edges have non-numeric adjusted_p_value"
    )


# ---------------------------------------------------------------------------
# Value range constraints
# ---------------------------------------------------------------------------

def test_adjusted_p_value_in_valid_range(run_query):
    """adjusted_p_value must be in [0, 1] — it is a probability."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.adjusted_p_value IS NOT NULL
          AND (e.adjusted_p_value < 0 OR e.adjusted_p_value > 1)
        RETURN count(e) AS bad_rows,
               collect(e.adjusted_p_value)[..5] AS examples
    """)
    bad = result[0]["bad_rows"]
    assert bad == 0, (
        f"{bad} expression edges have adjusted_p_value outside [0, 1]. "
        f"Example values: {result[0]['examples']}"
    )


def test_expression_direction_valid_values(run_query):
    """
    expression_direction must be 'up' or 'down'.
    Any other value (e.g., 'UP', 'upregulated', '') indicates a parsing bug.
    """
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.expression_direction IS NOT NULL
          AND NOT e.expression_direction IN ['up', 'down']
        RETURN count(e) AS bad_rows,
               collect(DISTINCT e.expression_direction)[..10] AS bad_values
    """)
    bad = result[0]["bad_rows"]
    assert bad == 0, (
        f"{bad} expression edges have invalid expression_direction. "
        f"Invalid values seen: {result[0]['bad_values']}"
    )


def test_log2_fold_change_direction_consistency(run_query):
    """
    Sanity check: if expression_direction='up', log2_fold_change should be > 0,
    and 'down' should be < 0. A sign flip indicates a parsing error.
    """
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.expression_direction IS NOT NULL
          AND e.log2_fold_change IS NOT NULL
          AND (
            (e.expression_direction = 'up'   AND e.log2_fold_change < 0)
            OR
            (e.expression_direction = 'down' AND e.log2_fold_change > 0)
          )
        RETURN count(e) AS inconsistent,
               collect(e.expression_direction + ':' + toString(e.log2_fold_change))[..5]
               AS examples
    """)
    bad = result[0]["inconsistent"]
    assert bad == 0, (
        f"{bad} expression edges have mismatched direction vs log2FC sign. "
        f"Examples: {result[0]['examples']}"
    )


# ---------------------------------------------------------------------------
# Required property presence (on Experiment nodes, not edges)
# ---------------------------------------------------------------------------

def test_expression_edges_have_publications(run_query):
    """Every Experiment must be linked to a Publication via Has_experiment."""
    result = run_query("""
        MATCH (exp:Experiment)
        WHERE NOT (exp)<-[:Has_experiment]-(:Publication)
        RETURN count(exp) AS missing
    """)
    missing = result[0]["missing"]
    assert missing == 0, (
        f"{missing} Experiment nodes have no Has_experiment edge from a Publication"
    )


def test_experiments_have_control(run_query):
    """Every DE Experiment must have a control property (baseline description).

    Non-DE experiments (e.g., PAIRED_RNASEQ_PROTEOME — only derived metrics,
    no treatment-vs-control contrast) are exempt: they have no Changes_expression_of
    edges, so a control has no meaning.
    """
    result = run_query("""
        MATCH (exp:Experiment)-[:Changes_expression_of]->(:Gene)
        WITH DISTINCT exp
        WHERE exp.control IS NULL OR exp.control = ''
        RETURN count(exp) AS missing
    """)
    missing = result[0]["missing"]
    assert missing == 0, (
        f"{missing} DE Experiment nodes are missing the control property"
    )


def test_expression_edges_have_direction(run_query):
    """expression_direction is set exactly when log2_fold_change is non-zero.

    A fold change of exactly 0 has no direction, so the property is absent there
    (2026-10-31); every other edge must carry one.
    """
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        RETURN sum(CASE WHEN e.log2_fold_change <> 0
                         AND (e.expression_direction IS NULL OR e.expression_direction = '')
                        THEN 1 ELSE 0 END) AS missing,
               sum(CASE WHEN e.log2_fold_change = 0 AND e.expression_direction IS NOT NULL
                        THEN 1 ELSE 0 END) AS zero_with_direction,
               sum(CASE WHEN e.log2_fold_change = 0 AND e.expression_status <> 'not_significant'
                        THEN 1 ELSE 0 END) AS zero_not_ns
    """)
    r = result[0]
    assert r["missing"] == 0, f"{r['missing']} non-zero expression edges are missing expression_direction"
    assert r["zero_with_direction"] == 0, (
        f"{r['zero_with_direction']} edges with log2_fold_change = 0 carry an expression_direction"
    )
    assert r["zero_not_ns"] == 0, (
        f"{r['zero_not_ns']} edges with log2_fold_change = 0 are not expression_status 'not_significant'"
    )


# ---------------------------------------------------------------------------
# Source/target node coverage
# ---------------------------------------------------------------------------

def test_experiments_source_expression_edges(run_query):
    """
    Experiment nodes must be the source of Changes_expression_of edges.
    """
    result = run_query("""
        MATCH (exp:Experiment)-[:Changes_expression_of]->()
        RETURN count(DISTINCT exp) AS cnt
    """)
    assert result[0]["cnt"] > 0, (
        "No Experiment node is a source of Changes_expression_of; "
        "expression edges may be missing"
    )


def test_expression_edges_target_genes(run_query):
    """All expression edges must target a Gene node."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->(target)
        WHERE NOT target:Gene
        RETURN count(e) AS wrong_targets,
               collect(DISTINCT labels(target))[..5] AS target_labels
    """)
    bad = result[0]["wrong_targets"]
    assert bad == 0, (
        f"{bad} expression edges point to non-Gene nodes: "
        f"{result[0]['target_labels']}"
    )


def test_expression_edges_source_from_experiments(run_query):
    """All Changes_expression_of edges must originate from an Experiment node."""
    result = run_query("""
        MATCH (src)-[e:Changes_expression_of]->()
        WHERE NOT src:Experiment
        RETURN count(e) AS wrong_sources,
               collect(DISTINCT labels(src))[..5] AS source_labels
    """)
    bad = result[0]["wrong_sources"]
    assert bad == 0, (
        f"{bad} expression edges originate from non-Experiment nodes: "
        f"{result[0]['source_labels']}"
    )


# ---------------------------------------------------------------------------
# Experiment node properties
# ---------------------------------------------------------------------------

def test_experiment_name_present_on_majority(run_query):
    """
    Most Experiment nodes should have a name property.
    The analysis 'name' field is present in all paperconfigs with named analyses.
    """
    result = run_query("""
        MATCH (exp:Experiment)
        RETURN
          count(exp) AS total,
          count(exp.name) AS with_name
    """)
    total = result[0]["total"]
    with_name = result[0]["with_name"]
    if total == 0:
        pytest.skip("No Experiment nodes found")
    coverage = with_name / total
    assert coverage >= 0.9, (
        f"Only {with_name}/{total} ({coverage:.1%}) Experiment nodes have name; "
        f"expected >= 90%"
    )


def test_experiment_has_treatment_type(run_query):
    """Every Experiment has a NON-EMPTY treatment_type (2026-08-27).

    A non-empty list is the explorer's indicator that the node is a real
    experiment. Characterization studies name what was measured instead of
    a perturbation (rna_decay — Steglich 2010; tss_mapping — Voigt 2014).
    """
    result = run_query("""
        MATCH (exp:Experiment)
        WHERE exp.treatment_type IS NULL OR size(exp.treatment_type) = 0
        RETURN collect(exp.id) AS missing
    """)
    missing = result[0]["missing"]
    assert not missing, f"Experiment nodes with empty treatment_type: {missing}"


def test_experiment_list_props_dense(run_query):
    """treatment_type and background_factors are DENSE on every Experiment.

    The adapters emit [] for a characterization experiment, but
    ``neo4j-admin import`` drops an empty string[] cell entirely, so
    post-import re-materializes []. Consumers must never need
    ``coalesce(e.treatment_type, [])``.
    """
    result = run_query("""
        MATCH (e:Experiment)
        RETURN count(e) AS total,
               count(e.treatment_type) AS with_tt,
               count(e.background_factors) AS with_bf
    """)
    row = result[0]
    assert row["total"] > 0
    assert row["with_tt"] == row["total"], (
        f"{row['total'] - row['with_tt']} Experiment nodes lack treatment_type"
    )
    assert row["with_bf"] == row["total"], (
        f"{row['total'] - row['with_bf']} Experiment nodes lack background_factors"
    )


def test_experiment_background_factors_non_empty(run_query):
    """Every Experiment with a culture has a non-empty background_factors list
    (axenic, continuous light, coculture, ...). The one exception is a
    genomic_analysis experiment (BIOINFORMATIC, Ford 2021): no sample, so [].
    Enforced upstream by validate_paperconfig.py."""
    result = run_query("""
        MATCH (e:Experiment)
        WHERE size(e.background_factors) = 0
          AND NOT 'genomic_analysis' IN e.treatment_type
        RETURN collect(e.id) AS empty
    """)
    empty = result[0]["empty"]
    assert not empty, f"Experiments with empty background_factors: {empty}"


@pytest.mark.parametrize("label", ["ClusteringAnalysis", "DerivedMetric", "MetaboliteAssay"])
def test_denormalized_experiment_list_props_dense(run_query, label):
    """The Experiment list props copied onto ClusteringAnalysis / DerivedMetric /
    MetaboliteAssay nodes are dense too (same neo4j-admin empty-array drop)."""
    result = run_query(f"""
        MATCH (n:{label})
        RETURN count(n) AS total,
               count(n.treatment_type) AS with_tt,
               count(n.background_factors) AS with_bf
    """)
    row = result[0]
    if row["total"] == 0:
        pytest.skip(f"no {label} nodes")
    assert row["with_tt"] == row["total"], f"{label}: treatment_type not dense"
    assert row["with_bf"] == row["total"], f"{label}: background_factors not dense"


def test_experiment_treatment_type_values_canonical(run_query):
    """All treatment_type values should be from the canonical vocabulary."""
    result = run_query("""
        MATCH (e:Experiment)
        UNWIND e.treatment_type AS tt
        WITH DISTINCT tt
        RETURN collect(tt) AS all_types
    """)
    known = {
        "nitrogen", "phosphorus", "iron", "carbon", "salt", "light",
        "temperature", "plastic", "darkness", "diel", "viral", "coculture",
        "growth_phase", "compartment", "chemical", "oxygen", "mutant",
        "rna_decay", "tss_mapping", "genomic_analysis", "essentiality",
        "lifestyle",
    }
    actual = set(result[0]["all_types"])
    unknown = actual - known
    assert not unknown, f"Unknown treatment_type values in KG: {unknown}"


def test_experiment_background_factors_values_canonical(run_query):
    """All background_factors values should be from the canonical vocabulary."""
    result = run_query("""
        MATCH (e:Experiment)
        WHERE e.background_factors IS NOT NULL
        UNWIND e.background_factors AS bf
        WITH DISTINCT bf
        RETURN collect(bf) AS all_factors
    """)
    known = {
        "axenic", "chemical", "coculture", "darkness", "diel", "light", "viral",
    }
    actual = set(result[0]["all_factors"])
    unknown = actual - known
    assert not unknown, f"Unknown background_factors values in KG: {unknown}"


def test_experiment_omics_type_values_canonical(run_query):
    """All omics_type values should be from the canonical vocabulary."""
    result = run_query("""
        MATCH (e:Experiment)
        WITH DISTINCT e.omics_type AS ot
        RETURN collect(ot) AS all_types
    """)
    actual = set(result[0]["all_types"])
    unknown = actual - set(EXTENDED_OMICS_TYPES)
    assert not unknown, f"Unknown omics_type values in KG: {unknown}"


def test_experiment_has_organism_name(run_query):
    """Every Experiment node must have an organism_name property."""
    result = run_query("""
        MATCH (exp:Experiment)
        WHERE exp.organism_name IS NULL OR exp.organism_name = ''
        RETURN count(exp) AS missing
    """)
    missing = result[0]["missing"]
    assert missing == 0, (
        f"{missing} Experiment nodes are missing organism_name"
    )


def test_experiment_has_omics_type(run_query):
    """Every Experiment node must have an omics_type property."""
    result = run_query("""
        MATCH (exp:Experiment)
        WHERE exp.omics_type IS NULL OR exp.omics_type = ''
        RETURN count(exp) AS missing
    """)
    missing = result[0]["missing"]
    assert missing == 0, (
        f"{missing} Experiment nodes are missing omics_type"
    )


def test_experiment_table_scope_valid(run_query):
    """Every Experiment with table_scope must use one of the allowed values."""
    valid = {
        "all_detected_genes", "significant_any_timepoint",
        "significant_only", "top_n", "filtered_subset",
    }
    result = run_query("""
        MATCH (exp:Experiment)
        WHERE exp.table_scope IS NOT NULL AND exp.table_scope <> ''
        RETURN exp.table_scope AS scope, count(exp) AS cnt
    """)
    bad = [(r["scope"], r["cnt"]) for r in result if r["scope"] not in valid]
    assert not bad, f"Invalid table_scope values: {bad}"


def test_experiment_table_scope_coverage(run_query):
    """Most Experiment nodes with a DE table should have table_scope set.

    table_scope describes the source DE table, so it is sparse by design on
    experiments without one (metabolomics, derived-metric-only, Ford 2021's
    BIOINFORMATIC genome annotations); only fold-change experiments are counted.
    """
    result = run_query("""
        MATCH (exp:Experiment {reports_fold_change: 'fold_change'})
        RETURN
          count(exp) AS total,
          count(CASE WHEN exp.table_scope IS NOT NULL AND exp.table_scope <> ''
                     THEN 1 END) AS with_scope
    """)
    total = result[0]["total"]
    with_scope = result[0]["with_scope"]
    if total == 0:
        pytest.skip("No Experiment nodes found")
    coverage = with_scope / total
    assert coverage >= 0.9, (
        f"Only {with_scope}/{total} ({coverage:.1%}) Experiment nodes have "
        f"table_scope; expected >= 90%"
    )


# ---------------------------------------------------------------------------
# No old node/edge types
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# expression_status (derived property)
# ---------------------------------------------------------------------------

def test_expression_status_populated(run_query):
    """Every expression edge must have expression_status set."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.expression_status IS NULL
        RETURN count(e) AS missing
    """)
    assert result[0]["missing"] == 0, (
        f"{result[0]['missing']} expression edges are missing expression_status"
    )


def test_expression_status_valid_values(run_query):
    """expression_status must be one of the three allowed values."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE NOT e.expression_status IN ['significant_up', 'significant_down', 'not_significant']
        RETURN count(e) AS bad,
               collect(DISTINCT e.expression_status)[..10] AS bad_values
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} edges have invalid expression_status: {result[0]['bad_values']}"
    )


def test_expression_status_consistent_with_significant(run_query):
    """expression_status must be consistent with significant + expression_direction."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE (e.expression_status = 'significant_up'
               AND NOT (e.significant = 'significant' AND e.expression_direction = 'up'))
           OR (e.expression_status = 'significant_down'
               AND NOT (e.significant = 'significant' AND e.expression_direction = 'down'))
           OR (e.expression_status = 'not_significant'
               AND e.significant = 'significant')
        RETURN count(e) AS inconsistent
    """)
    assert result[0]["inconsistent"] == 0, (
        f"{result[0]['inconsistent']} edges have expression_status inconsistent with significant/direction"
    )


def test_expression_status_counts_match_significant(run_query):
    """Total significant_up + significant_down should equal total where significant = 'significant'."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        RETURN
          count(CASE WHEN e.expression_status IN ['significant_up', 'significant_down'] THEN 1 END) AS status_sig,
          count(CASE WHEN e.significant = 'significant' THEN 1 END) AS old_sig
    """)
    assert result[0]["status_sig"] == result[0]["old_sig"], (
        f"expression_status significant count ({result[0]['status_sig']}) != "
        f"significant property count ({result[0]['old_sig']})"
    )


# ---------------------------------------------------------------------------
# No old node/edge types
# ---------------------------------------------------------------------------

def test_no_environmental_condition_nodes(run_query):
    """EnvironmentalCondition nodes must not exist (replaced by Experiment)."""
    result = run_query(
        "MATCH (e:EnvironmentalCondition) RETURN count(e) AS cnt"
    )
    assert result[0]["cnt"] == 0, (
        f"{result[0]['cnt']} EnvironmentalCondition nodes still exist"
    )


def test_no_old_expression_edge_types(run_query):
    """Old Condition_changes_expression_of / Coculture_changes_expression_of edges must not exist."""
    result = run_query(
        "MATCH ()-[r:Condition_changes_expression_of|Coculture_changes_expression_of]->() "
        "RETURN count(r) AS cnt"
    )
    assert result[0]["cnt"] == 0, (
        f"{result[0]['cnt']} old-style expression edges still exist"
    )


# ---------------------------------------------------------------------------
# Directional ranks (rank_up, rank_down — post-import computed)
# ---------------------------------------------------------------------------

def test_rank_up_only_on_significant_up(run_query):
    """rank_up must be null on edges that are not significant_up."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.rank_up IS NOT NULL
          AND e.expression_status <> 'significant_up'
        RETURN count(e) AS bad
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} edges have rank_up set but are not significant_up"
    )


def test_rank_down_only_on_significant_down(run_query):
    """rank_down must be null on edges that are not significant_down."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.rank_down IS NOT NULL
          AND e.expression_status <> 'significant_down'
        RETURN count(e) AS bad
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} edges have rank_down set but are not significant_down"
    )


def test_rank_up_covers_all_significant_up(run_query):
    """Every significant_up edge must have rank_up set."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.expression_status = 'significant_up'
          AND e.rank_up IS NULL
        RETURN count(e) AS missing
    """)
    assert result[0]["missing"] == 0, (
        f"{result[0]['missing']} significant_up edges are missing rank_up"
    )


def test_rank_down_covers_all_significant_down(run_query):
    """Every significant_down edge must have rank_down set."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.expression_status = 'significant_down'
          AND e.rank_down IS NULL
        RETURN count(e) AS missing
    """)
    assert result[0]["missing"] == 0, (
        f"{result[0]['missing']} significant_down edges are missing rank_down"
    )


def test_rank_up_starts_at_one(run_query):
    """Each experiment x timepoint must have a rank_up = 1 if any significant_up edges exist."""
    result = run_query("""
        MATCH (exp:Experiment)-[r:Changes_expression_of]->()
        WHERE r.expression_status = 'significant_up'
        WITH exp.id AS eid, r.time_point_order AS tp,
             min(r.rank_up) AS min_rank
        WHERE min_rank <> 1
        RETURN count(*) AS bad,
               collect(eid + ':tp' + toString(tp))[..5] AS examples
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} experiment x timepoint groups have rank_up not starting at 1: "
        f"{result[0]['examples']}"
    )


def test_rank_down_starts_at_one(run_query):
    """Each experiment x timepoint must have a rank_down = 1 if any significant_down edges exist."""
    result = run_query("""
        MATCH (exp:Experiment)-[r:Changes_expression_of]->()
        WHERE r.expression_status = 'significant_down'
        WITH exp.id AS eid, r.time_point_order AS tp,
             min(r.rank_down) AS min_rank
        WHERE min_rank <> 1
        RETURN count(*) AS bad,
               collect(eid + ':tp' + toString(tp))[..5] AS examples
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} experiment x timepoint groups have rank_down not starting at 1: "
        f"{result[0]['examples']}"
    )


def test_rank_up_contiguous(run_query):
    """rank_up values must be contiguous 1..N within each experiment x timepoint."""
    result = run_query("""
        MATCH (exp:Experiment)-[r:Changes_expression_of]->()
        WHERE r.expression_status = 'significant_up'
        WITH exp.id AS eid, r.time_point_order AS tp,
             count(r) AS n, max(r.rank_up) AS max_rank
        WHERE max_rank <> n
        RETURN count(*) AS bad,
               collect(eid + ':tp' + toString(tp) + ' n=' + toString(n) + ' max=' + toString(max_rank))[..5] AS examples
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} experiment x timepoint groups have non-contiguous rank_up: "
        f"{result[0]['examples']}"
    )


def test_rank_down_contiguous(run_query):
    """rank_down values must be contiguous 1..N within each experiment x timepoint."""
    result = run_query("""
        MATCH (exp:Experiment)-[r:Changes_expression_of]->()
        WHERE r.expression_status = 'significant_down'
        WITH exp.id AS eid, r.time_point_order AS tp,
             count(r) AS n, max(r.rank_down) AS max_rank
        WHERE max_rank <> n
        RETURN count(*) AS bad,
               collect(eid + ':tp' + toString(tp) + ' n=' + toString(n) + ' max=' + toString(max_rank))[..5] AS examples
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} experiment x timepoint groups have non-contiguous rank_down: "
        f"{result[0]['examples']}"
    )


def test_rank_up_rank_down_mutually_exclusive(run_query):
    """No edge should have both rank_up and rank_down set."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.rank_up IS NOT NULL AND e.rank_down IS NOT NULL
        RETURN count(e) AS bad
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} edges have both rank_up and rank_down set"
    )


def test_not_significant_edges_have_no_directional_rank(run_query):
    """not_significant edges must have both rank_up and rank_down as null."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.expression_status = 'not_significant'
          AND (e.rank_up IS NOT NULL OR e.rank_down IS NOT NULL)
        RETURN count(e) AS bad
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} not_significant edges have a directional rank set"
    )


# ---------------------------------------------------------------------------
# rank_by_effect (post-import computed — all edges regardless of direction)
# ---------------------------------------------------------------------------

def test_rank_by_effect_populated(run_query):
    """Every expression edge must have rank_by_effect set."""
    result = run_query("""
        MATCH ()-[e:Changes_expression_of]->()
        WHERE e.rank_by_effect IS NULL
        RETURN count(e) AS missing
    """)
    assert result[0]["missing"] == 0, (
        f"{result[0]['missing']} expression edges are missing rank_by_effect"
    )


def test_rank_by_effect_starts_at_one(run_query):
    """Each experiment x timepoint must have rank_by_effect = 1."""
    result = run_query("""
        MATCH (exp:Experiment)-[r:Changes_expression_of]->()
        WITH exp.id AS eid, r.time_point_order AS tp,
             min(r.rank_by_effect) AS min_rank
        WHERE min_rank <> 1
        RETURN count(*) AS bad,
               collect(eid + ':tp' + toString(tp))[..5] AS examples
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} experiment x timepoint groups have rank_by_effect not starting at 1: "
        f"{result[0]['examples']}"
    )


def test_rank_by_effect_contiguous(run_query):
    """rank_by_effect must be contiguous 1..N within each experiment x timepoint."""
    result = run_query("""
        MATCH (exp:Experiment)-[r:Changes_expression_of]->()
        WITH exp.id AS eid, r.time_point_order AS tp,
             count(r) AS n, max(r.rank_by_effect) AS max_rank
        WHERE max_rank <> n
        RETURN count(*) AS bad,
               collect(eid + ':tp' + toString(tp) + ' n=' + toString(n) + ' max=' + toString(max_rank))[..5] AS examples
    """)
    assert result[0]["bad"] == 0, (
        f"{result[0]['bad']} experiment x timepoint groups have non-contiguous rank_by_effect: "
        f"{result[0]['examples']}"
    )


# ---------------------------------------------------------------------------
# Control timing (plans/per_arm_sampling_and_shared_model.md)
# ---------------------------------------------------------------------------

CONTROL_TIMINGS = {"matched", "baseline", "mixed"}


def test_control_timing_on_every_de_experiment(run_query):
    """Every Experiment with expression edges carries a valid control_timing."""
    rows = run_query("""
        MATCH (e:Experiment)
        WHERE EXISTS { (e)-[:Changes_expression_of]->() }
          AND (e.control_timing IS NULL OR NOT e.control_timing IN $vals)
        RETURN e.id AS id, e.control_timing AS ct
    """, vals=sorted(CONTROL_TIMINGS))
    assert not rows, f"DE experiments without a valid control_timing: {rows[:10]}"


def test_control_timing_baseline_mixed_have_design_notes(run_query):
    rows = run_query("""
        MATCH (e:Experiment)
        WHERE e.control_timing IN ['baseline', 'mixed']
          AND (e.design_notes IS NULL OR e.design_notes = '')
        RETURN e.id AS id
    """)
    assert not rows, f"baseline/mixed experiments without design_notes: {rows}"


def test_control_timing_mixed_has_two_timepoints(run_query):
    rows = run_query("""
        MATCH (e:Experiment {control_timing: 'mixed'})
        WHERE coalesce(e.time_point_count, 0) < 2
        RETURN e.id AS id, e.time_point_count AS n
    """)
    assert not rows, f"mixed experiments with < 2 timepoints: {rows}"


def test_no_statistical_model_id(run_query):
    """The shared-model field was dropped on 2026-10-18 (mostly unreported, so a guess)."""
    rows = run_query("MATCH (e:Experiment) WHERE e.statistical_model_id IS NOT NULL RETURN count(e) AS n")
    assert rows[0]["n"] == 0


def test_control_timing_spot_checks(run_query):
    """Curated cases (curation log plans/control_timing_curation.md)."""
    rows = run_query("""
        MATCH (e:Experiment)
        RETURN e.id AS id, e.control_timing AS ct
    """)
    by_key = {r["id"]: r for r in rows}

    def find(key, doi=""):
        hits = [r for i, r in by_key.items() if i.endswith("_" + key) and i.startswith(doi)]
        assert len(hits) == 1, f"expected one Experiment ending in _{key}, got {len(hits)}"
        return hits[0]

    for key in ["syn_wh7803_exoproteome_sw", "syn_wh7803_exoproteome_asw",
                "rpom_dss3_exoproteome_sw", "rpom_dss3_exoproteome_asw"]:
        assert find(key)["ct"] == "baseline", key  # Kaur 2018: vs day 1

    # Weissberg 2025: day 11 vs axenic day 7 is matched by growth state (both exponential);
    # day 18 vs axenic day 14 is not (nutrient limited vs death) -> mixed (D0, revised 2026-11-30).
    weissberg = "10.1101/2025.11.24.690089"
    assert find("coculture_alteromonas_hot1a3_med4_rnaseq", weissberg)["ct"] == "mixed"
    assert find("coculture_prochlorococcus_med4_hot1a3_rnaseq", weissberg)["ct"] == "matched"


def test_experiment_fulltext_indexes_design_notes(run_query):
    rows = run_query("""
        SHOW FULLTEXT INDEXES YIELD name, properties
        WHERE name = 'experimentFullText' RETURN properties
    """)
    assert rows and "design_notes" in rows[0]["properties"]


# ---------------------------------------------------------------------------
# Asterisk-marked tables (fold_change_provenance adjusted_p_value_is_significance_mark)
# ---------------------------------------------------------------------------
MARK = "adjusted_p_value_is_significance_mark"


def test_asterisk_experiments_carry_marks_not_p_values(run_query):
    """On a tagged experiment every edge has significance_mark and none has adjusted_p_value."""
    rows = run_query("""
        MATCH (e:Experiment)-[r:Changes_expression_of]->()
        WHERE $mark IN e.fold_change_provenance
        RETURN count(r) AS edges,
               count(DISTINCT e) AS experiments,
               sum(CASE WHEN r.significance_mark IS NULL THEN 1 ELSE 0 END) AS no_mark,
               sum(CASE WHEN r.adjusted_p_value IS NOT NULL THEN 1 ELSE 0 END) AS with_p
    """, mark=MARK)
    r = rows[0]
    assert r["experiments"] == 23, r
    assert r["no_mark"] == 0 and r["with_p"] == 0, r


def test_marks_only_on_tagged_experiments(run_query):
    rows = run_query("""
        MATCH (e:Experiment)-[r:Changes_expression_of]->()
        WHERE (r.significance_mark IS NOT NULL OR r.adjusted_p_value_below IS NOT NULL)
          AND NOT $mark IN e.fold_change_provenance
        RETURN count(r) AS bad
    """, mark=MARK)
    assert rows[0]["bad"] == 0


def test_p_value_bound_only_on_marked_edges(run_query):
    """adjusted_p_value_below needs a mark, and a significant marked edge needs a bound."""
    rows = run_query("""
        MATCH ()-[r:Changes_expression_of]->()
        WHERE r.significance_mark IS NOT NULL
        RETURN sum(CASE WHEN r.adjusted_p_value_below IS NOT NULL AND r.significance_mark = 0
                        THEN 1 ELSE 0 END) AS bound_on_unmarked,
               sum(CASE WHEN r.significant = 'significant' AND r.significance_mark = 0
                        THEN 1 ELSE 0 END) AS significant_unmarked,
               sum(CASE WHEN r.significant = 'significant' AND r.adjusted_p_value_below IS NULL
                        THEN 1 ELSE 0 END) AS significant_unbounded
    """)
    assert rows[0] == {"bound_on_unmarked": 0, "significant_unmarked": 0,
                       "significant_unbounded": 0}, rows[0]


def test_tolonen_single_star_is_bounded_not_significant(run_query):
    """Tolonen 2006: * = 0.01 < q < 0.05 is not the paper's DE criterion (**)."""
    rows = run_query("""
        MATCH (e:Experiment)-[r:Changes_expression_of]->()
        WHERE e.id ENDS WITH '_growth_medium_growth_on_urea_as_mit9313_microarray'
        RETURN r.significance_mark AS mark, r.adjusted_p_value_below AS below,
               collect(DISTINCT r.significant) AS calls, count(*) AS n
        ORDER BY mark
    """)
    by = {r["mark"]: r for r in rows}
    assert by[2]["below"] == 0.01 and by[2]["calls"] == ["significant"]
    assert by[1]["below"] == 0.05 and by[1]["calls"] == ["not significant"]
    assert by[0]["below"] is None and by[0]["calls"] == ["not significant"]
