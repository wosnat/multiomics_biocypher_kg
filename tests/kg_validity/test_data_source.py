"""KG validity: DataSource nodes (F2)."""

import pytest

pytestmark = pytest.mark.kg


def test_seventeen_data_source_nodes(run_query):
    """Deployment has exactly 17 DataSource nodes: 9 gene-level sources
    + 8 reference sources (kegg, chebi, go, pfam, cazy, expasy_enzyme,
    metanetx, ncbi_taxonomy).

    BioCypher prepends the `data_source:` CURIE prefix per schema_config.
    """
    result = run_query("MATCH (d:DataSource) RETURN d.id AS id ORDER BY d.id")
    ids = [row["id"] for row in result]
    assert ids == [
        "data_source:cazy",
        "data_source:chebi",
        "data_source:cyanorak",
        "data_source:eggnog",
        "data_source:expasy_enzyme",
        "data_source:go",
        "data_source:interproscan",
        "data_source:kegg",
        "data_source:merops_diamond",
        "data_source:metanetx",
        "data_source:ncbi",
        "data_source:ncbi_taxonomy",
        "data_source:pfam",
        "data_source:psortb",
        "data_source:signalp",
        "data_source:tcdb_diamond",
        "data_source:uniprot",
    ]


def test_merops_diamond_provenance_is_tool_run(run_query):
    result = run_query("""
        MATCH (d:DataSource {id: 'data_source:merops_diamond'}) RETURN d.provenance AS p
    """)
    assert result and result[0]["p"] == "tool_run"


def test_interproscan_provenance_is_tool_run(run_query):
    result = run_query("""
        MATCH (d:DataSource {id: 'data_source:interproscan'}) RETURN d.provenance AS p
    """)
    assert result and result[0]["p"] == "tool_run"


def test_info_types_non_empty(run_query):
    """Every DataSource must have at least one info_type listed."""
    result = run_query("""
        MATCH (d:DataSource)
        WHERE size(d.info_types) = 0
        RETURN d.id AS id
    """)
    assert result == [], f"DataSources with empty info_types: {result}"


def test_eggnog_provenance_is_tool_run(run_query):
    result = run_query("""
        MATCH (d:DataSource {id: 'data_source:eggnog'}) RETURN d.provenance AS p
    """)
    assert result and result[0]["p"] == "tool_run"


def test_psortb_provenance_is_tool_run(run_query):
    result = run_query("""
        MATCH (d:DataSource {id: 'data_source:psortb'}) RETURN d.provenance AS p
    """)
    assert result and result[0]["p"] == "tool_run"


def test_signalp_provenance_is_tool_run(run_query):
    result = run_query("""
        MATCH (d:DataSource {id: 'data_source:signalp'}) RETURN d.provenance AS p
    """)
    assert result and result[0]["p"] == "tool_run"


def test_cyanorak_organism_restricted(run_query):
    result = run_query("""
        MATCH (d:DataSource {id: 'data_source:cyanorak'})
        RETURN d.scope AS scope, size(d.applies_to_organisms) AS n
    """)
    assert result and result[0]["scope"] == "organism_restricted"
    assert result[0]["n"] > 0


def test_ncbi_in_contributing_sources_iff_ncbi_record(run_query):
    """A gene lists ncbi iff it has an NCBI record (locus_tag_ncbi); genes only
    Cyanorak calls (coordinate_source 'cyanorak' or unplaced) do not."""
    result = run_query("""
        MATCH (g:Gene)
        WITH g, 'ncbi' IN g.contributing_sources AS has_ncbi,
             coalesce(g.coordinate_source, 'none') <> 'ncbi' AS cyanorak_only
        RETURN sum(CASE WHEN has_ncbi = cyanorak_only THEN 1 ELSE 0 END) AS wrong
    """)
    assert result[0]["wrong"] == 0


def test_eggnog_in_contributing_sources_implies_eggnog_mapper_hit(run_query):
    """eggnog means an eggNOG-mapper hit, not Cyanorak's own eggNOG ids."""
    result = run_query("""
        MATCH (g:Gene)
        WHERE 'eggnog' IN g.contributing_sources AND g.protein_id IS NULL
        RETURN count(*) AS n
    """)
    assert result[0]["n"] == 0
