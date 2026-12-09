"""Unit tests for the CyanorakNcbi adapter."""

import json
import os
import tempfile
from unittest.mock import patch, MagicMock

import pandas as pd
import pytest
from pydantic import ValidationError

from multiomics_kg.adapters.cyanorak_ncbi_adapter import (
    CyanorakNcbi,
    GeneEdgeType,
    GeneModel,
    GeneNodeField,
    MultiCyanorakNcbi,
    _fetch_ncbi_taxonomy,
    _load_protein_sequences,
)


# ---------------------------------------------------------------------------
# Minimal merged JSON test data
# ---------------------------------------------------------------------------

MERGED_JSON_DATA = {
    "PMM0001": {
        "locus_tag": "PMM0001",
        "protein_id": "WP_011131639.1",
        "old_locus_tags": ["PMM0001"],
        "start": 174,
        "end": 1331,
        "strand": "+",
        "gene_name": "dnaN",
        "gene_name_synonyms": ["repA"],
        "product": "DNA polymerase III, beta subunit",
        "function_description": "Replicative DNA polymerase beta subunit",
        "cluster_number": "CK_00000364",
        "protein_family": "Beta sliding clamp family",
        "pfam_ids": ["PF02768"],
        "organism_name": "Prochlorococcus MED4",
        "gene_summary": "dnaN :: DNA polymerase III, beta subunit :: Replicative DNA polymerase beta subunit",
        "all_identifiers": ["CK_Pro_MED4_00001", "TX50_RS00020", "WP_011131639.1"],
        "annotation_quality": 3,
    },
    "PMM0002": {
        "locus_tag": "PMM0002",
        "protein_id": "WP_011131640.1",
        "start": 1333,
        "end": 2040,
        "strand": "+",
        "gene_name": "PMM0002",
        "product": "hypothetical protein",
        "cluster_number": "CK_00000363",
        "organism_name": "Prochlorococcus MED4",
        "gene_summary": "PMM0002 :: hypothetical protein",
        "all_identifiers": ["TX50_RS00025", "WP_011131640.1"],
        "annotation_quality": 1,
    },
    "PMM0003": {
        "locus_tag": "PMM0003",
        "protein_id": "WP_011131641.1",
        "start": 2044,
        "end": 4383,
        "strand": "+",
        "gene_name": "purL",
        "product": "phosphoribosylformylglycinamidine synthase",
        "cluster_number": "CK_00000362",
        "organism_name": "Prochlorococcus MED4",
        "gene_summary": "purL :: phosphoribosylformylglycinamidine synthase",
        "all_identifiers": ["TX50_RS00030", "WP_011131641.1"],
        "annotation_quality": 2,
    },
}


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture
def temp_data_dir():
    with tempfile.TemporaryDirectory() as tmpdir:
        yield tmpdir


@pytest.fixture
def merged_json_path(temp_data_dir):
    """Write MERGED_JSON_DATA to a temp gene_annotations_merged.json."""
    path = os.path.join(temp_data_dir, "gene_annotations_merged.json")
    with open(path, "w") as f:
        json.dump(MERGED_JSON_DATA, f)
    return path


@pytest.fixture
def adapter(temp_data_dir, merged_json_path):
    """CyanorakNcbi loaded from merged JSON, no taxonomy fetch."""
    a = CyanorakNcbi(
        data_dir=temp_data_dir,
        strain_name="MED4",
        ncbi_accession="GCF_000011465.1",
    )
    a.download_data()
    return a


@pytest.fixture
def adapter_no_prefix(temp_data_dir, merged_json_path):
    a = CyanorakNcbi(
        data_dir=temp_data_dir,
        strain_name="MED4",
        ncbi_accession="GCF_000011465.1",
        add_prefix=False,
    )
    a.download_data()
    return a


@pytest.fixture
def adapter_test_mode(temp_data_dir, merged_json_path):
    a = CyanorakNcbi(
        data_dir=temp_data_dir,
        strain_name="MED4",
        ncbi_accession="GCF_000011465.1",
        test_mode=True,
    )
    a.download_data()
    return a


@pytest.fixture
def adapter_subset_fields(temp_data_dir, merged_json_path):
    a = CyanorakNcbi(
        data_dir=temp_data_dir,
        strain_name="MED4",
        ncbi_accession="GCF_000011465.1",
        gene_node_fields=[
            GeneNodeField.LOCUS_TAG,
            GeneNodeField.PRODUCT,
            GeneNodeField.GENE_NAME,
        ],
    )
    a.download_data()
    return a


# ---------------------------------------------------------------------------
# GeneNodeField enum
# ---------------------------------------------------------------------------


class TestGeneNodeFieldEnum:
    def test_core_fields_exist(self):
        assert GeneNodeField.LOCUS_TAG.value == "locus_tag"
        assert GeneNodeField.PRODUCT.value == "product"

    def test_new_fields_exist(self):
        assert GeneNodeField.GENE_NAME.value == "gene_name"
        assert GeneNodeField.GENE_NAME_SYNONYMS.value == "gene_name_synonyms"
        assert GeneNodeField.ANNOTATION_QUALITY.value == "annotation_quality"

    def test_old_fields_removed(self):
        field_values = {f.value for f in GeneNodeField}
        assert "gene_names" not in field_values
        assert "eggNOG" not in field_values
        assert "kegg" not in field_values
        assert "protein_domains" not in field_values
        assert "go_component" not in field_values
        assert "Ontology_term" not in field_values

    def test_dropped_phase_fields_removed(self):
        """Verify dropped properties are no longer in the enum.

        Note: seed_ortholog and seed_ortholog_evalue were originally in this
        list but were re-added in F4 ship 4.2 to surface eggNOG seed-ortholog
        pointers as Gene properties. max_annot_lvl remains dropped.
        """
        field_values = {f.value for f in GeneNodeField}
        dropped = [
            "locus_tag_ncbi", "locus_tag_cyanorak", "start_cyanorak", "end_cyanorak",
            "strand_cyanorak", "product_cyanorak", "cyanorak_Role",
            "cyanorak_Role_description", "tIGR_Role", "tIGR_Role_description",
            "ec_numbers", "go_terms", "go_term_descriptions", "kegg_ko",
            "kegg_ko_descriptions", "kegg_pathway", "kegg_module", "kegg_reaction",
            "kegg_brite", "cog_category", "eggnog_ogs", "eggnog_og_descriptions",
            "max_annot_lvl",
            "gene_name_source", "product_source", "function_description_source",
            # Redundant ID fields removed — content is in all_identifiers / gene_name_synonyms
            "gene_synonyms", "alternative_locus_tags", "old_locus_tags",
        ]
        for name in dropped:
            assert name not in field_values, f"{name} should have been dropped"

    def test_enum_contains_check(self):
        # GeneEnumMeta.__contains__ checks member names (uppercase), not values
        assert "LOCUS_TAG" in GeneNodeField
        assert "GENE_NAME" in GeneNodeField

    def test_enum_contains_nonexistent(self):
        assert "nonexistent_field" not in GeneNodeField

    def test_missing_case_insensitive_lookup(self):
        result = GeneNodeField._missing_("LOCUS_TAG")
        assert result == GeneNodeField.LOCUS_TAG

    def test_missing_returns_none_for_invalid(self):
        result = GeneNodeField._missing_("definitely_not_a_field")
        assert result is None


# ---------------------------------------------------------------------------
# GeneModel validation
# ---------------------------------------------------------------------------


class TestGeneModelValidation:
    def test_default_construction(self):
        model = GeneModel()
        assert model.gene_node_fields is None
        assert model.test_mode is False

    def test_test_mode_flag(self):
        model = GeneModel(test_mode=True)
        assert model.test_mode is True

    def test_organism_int(self):
        model = GeneModel(organism=59919)
        assert model.organism == 59919

    def test_organism_star(self):
        model = GeneModel(organism="*")
        assert model.organism == "*"

    def test_organism_none(self):
        model = GeneModel(organism=None)
        assert model.organism is None

    def test_invalid_output_dir(self):
        with pytest.raises(ValidationError):
            GeneModel(output_dir="/nonexistent/path/that/does/not/exist")

    def test_valid_output_dir(self, temp_data_dir):
        model = GeneModel(output_dir=temp_data_dir)
        assert model.output_dir is not None

    def test_gene_node_fields_list(self):
        model = GeneModel(gene_node_fields=[GeneNodeField.LOCUS_TAG, GeneNodeField.GENE_NAME])
        assert len(model.gene_node_fields) == 2


# ---------------------------------------------------------------------------
# Constructor
# ---------------------------------------------------------------------------


class TestConstructor:
    def test_default_node_fields(self, adapter):
        expected = {field.value for field in GeneNodeField}
        assert expected == set(adapter.gene_node_fields)

    def test_custom_node_fields(self, adapter_subset_fields):
        assert adapter_subset_fields.gene_node_fields == [
            GeneNodeField.LOCUS_TAG.value,
            GeneNodeField.PRODUCT.value,
            GeneNodeField.GENE_NAME.value,
        ]

    def test_default_edge_types(self, adapter):
        assert GeneEdgeType.GENE_TO_PROTEIN in adapter.edge_types

    def test_add_prefix_default_true(self, adapter):
        assert adapter.add_prefix is True

    def test_add_prefix_false(self, adapter_no_prefix):
        assert adapter_no_prefix.add_prefix is False

    def test_test_mode_sets_early_stopping(self, adapter_test_mode):
        assert adapter_test_mode.early_stopping == 100

    def test_normal_mode_no_early_stopping(self, adapter):
        assert adapter.early_stopping is None

    def test_strain_name_stored(self, adapter):
        assert adapter.strain_name == "MED4"

    def test_ncbi_accession_stored(self, adapter):
        assert adapter.ncbi_accession == "GCF_000011465.1"


# ---------------------------------------------------------------------------
# download_data()
# ---------------------------------------------------------------------------


class TestDownloadData:
    def test_loads_merged_json(self, adapter):
        assert adapter.data_df is not None
        assert isinstance(adapter.data_df, pd.DataFrame)

    def test_correct_row_count(self, adapter):
        assert len(adapter.data_df) == 3

    def test_locus_tag_column_present(self, adapter):
        assert "locus_tag" in adapter.data_df.columns

    def test_list_columns_preserved(self, adapter):
        row = adapter.data_df[adapter.data_df["locus_tag"] == "PMM0001"].iloc[0]
        assert isinstance(row["gene_name_synonyms"], list)

    def test_numeric_columns_preserved(self, adapter):
        row = adapter.data_df[adapter.data_df["locus_tag"] == "PMM0001"].iloc[0]
        assert row["annotation_quality"] == 3

    def test_missing_json_raises_error(self, temp_data_dir):
        a = CyanorakNcbi(data_dir=temp_data_dir, strain_name="TEST")
        with pytest.raises(FileNotFoundError, match="gene_annotations_merged.json"):
            a.download_data()

    def test_missing_data_dir_raises_error(self):
        a = CyanorakNcbi(strain_name="TEST")
        with pytest.raises(ValueError, match="data_dir is required"):
            a.download_data()


# ---------------------------------------------------------------------------
# clean_text
# ---------------------------------------------------------------------------


class TestCleanText:
    def test_pipe_replaced_with_comma(self, adapter):
        assert adapter.clean_text("a|b") == "a,b"

    def test_single_quote_replaced_with_right_quote(self, adapter):
        assert adapter.clean_text("it's") == "it’s"

    def test_both_special_chars(self, adapter):
        assert adapter.clean_text("a|b'c") == "a,b’c"

    def test_no_special_chars(self, adapter):
        assert adapter.clean_text("hello") == "hello"

    def test_list_input(self, adapter):
        result = adapter.clean_text(["a|b", "c'd"])
        assert result == ["a,b", "c’d"]

    def test_non_string_passthrough(self, adapter):
        assert adapter.clean_text(42) == 42

    def test_none_input(self, adapter):
        assert adapter.clean_text(None) is None

    def test_empty_string(self, adapter):
        assert adapter.clean_text("") == ""


# ---------------------------------------------------------------------------
# _get_split_character / _split_field
# ---------------------------------------------------------------------------


class TestSplitField:
    def test_product_no_split(self, adapter):
        assert adapter._get_split_character("product") is None

    def test_gene_name_no_split(self, adapter):
        assert adapter._get_split_character("gene_name") is None

    def test_no_split_returns_string(self, adapter):
        result = adapter._split_field("product", "DNA polymerase")
        assert result == "DNA polymerase"


# ---------------------------------------------------------------------------
# add_prefix_to_id
# ---------------------------------------------------------------------------


class TestAddPrefixToId:
    def test_add_prefix_enabled(self, adapter):
        result = adapter.add_prefix_to_id(prefix="ncbigene", identifier="PMM0001")
        assert "PMM0001" in result
        assert "ncbigene" in result

    def test_add_prefix_disabled(self, adapter_no_prefix):
        result = adapter_no_prefix.add_prefix_to_id(prefix="ncbigene", identifier="PMM0001")
        assert result == "PMM0001"

    def test_none_identifier(self, adapter):
        result = adapter.add_prefix_to_id(prefix="ncbigene", identifier=None)
        assert result is None

    def test_empty_identifier(self, adapter):
        result = adapter.add_prefix_to_id(prefix="ncbigene", identifier="")
        assert result == ""


# ---------------------------------------------------------------------------
# set_node_fields / set_edge_types
# ---------------------------------------------------------------------------


class TestSetNodeFields:
    def test_set_node_fields_with_list(self, adapter):
        adapter.set_node_fields([GeneNodeField.LOCUS_TAG, GeneNodeField.GENE_NAME])
        assert adapter.gene_node_fields == ["locus_tag", "gene_name"]

    def test_set_node_fields_none(self, adapter):
        adapter.set_node_fields(None)
        assert set(adapter.gene_node_fields) == {f.value for f in GeneNodeField}

    def test_set_node_fields_empty_list(self, adapter):
        adapter.set_node_fields([])
        assert set(adapter.gene_node_fields) == {f.value for f in GeneNodeField}

    def test_set_node_fields_single(self, adapter):
        adapter.set_node_fields([GeneNodeField.LOCUS_TAG])
        assert adapter.gene_node_fields == ["locus_tag"]


class TestSetEdgeTypes:
    def test_set_edge_types_none(self, adapter):
        adapter.set_edge_types(None)
        assert adapter.edge_types == list(GeneEdgeType)

    def test_set_edge_types_specific(self, adapter):
        adapter.set_edge_types([GeneEdgeType.GENE_TO_PROTEIN])
        assert GeneEdgeType.GENE_TO_PROTEIN in adapter.edge_types
        assert len(adapter.edge_types) == 1


# ---------------------------------------------------------------------------
# get_nodes() — gene nodes
# ---------------------------------------------------------------------------


class TestGetGeneNodes:
    def test_returns_list(self, adapter):
        nodes = adapter.get_nodes()
        assert isinstance(nodes, list)

    def test_node_counts(self, adapter):
        nodes = adapter.get_nodes()
        gene_nodes = [n for n in nodes if n[1] == "gene"]
        organism_nodes = [n for n in nodes if n[1] == "organism"]
        assert len(gene_nodes) == 3
        assert len(organism_nodes) == 1

    def test_gene_node_structure(self, adapter):
        nodes = adapter.get_nodes()
        for node_id, label, props in [n for n in nodes if n[1] == "gene"]:
            assert isinstance(node_id, str)
            assert label == "gene"
            assert isinstance(props, dict)
            assert "locus_tag" in props

    def test_gene_id_uses_ncbigene_prefix(self, adapter):
        nodes = adapter.get_nodes()
        ids = [n[0] for n in nodes if n[1] == "gene"]
        assert all("PMM" in nid for nid in ids)

    def test_list_fields_preserved_as_lists(self, adapter):
        nodes = adapter.get_nodes()
        pmm0001 = next(n for n in nodes if n[1] == "gene" and "PMM0001" in n[0])
        props = pmm0001[2]
        assert isinstance(props.get("gene_name_synonyms"), list)

    def test_pfam_fields_not_in_gene_nodes(self, adapter):
        """Pfam properties are removed from Gene nodes (now graph edges)."""
        nodes = adapter.get_nodes()
        pmm0001 = next(n for n in nodes if n[1] == "gene" and "PMM0001" in n[0])
        props = pmm0001[2]
        assert "pfam_ids" not in props
        assert "pfam_names" not in props
        assert "pfam_descriptions" not in props

    def test_numeric_fields_correct_types(self, adapter):
        nodes = adapter.get_nodes()
        pmm0001 = next(n for n in nodes if n[1] == "gene" and "PMM0001" in n[0])
        props = pmm0001[2]
        assert isinstance(props["start"], int)
        assert isinstance(props["end"], int)
        assert isinstance(props["annotation_quality"], int)

    def test_string_fields_correct_types(self, adapter):
        nodes = adapter.get_nodes()
        pmm0001 = next(n for n in nodes if n[1] == "gene" and "PMM0001" in n[0])
        props = pmm0001[2]
        assert isinstance(props["gene_name"], str)

    def test_new_fields_populated(self, adapter):
        nodes = adapter.get_nodes()
        pmm0001 = next(n for n in nodes if n[1] == "gene" and "PMM0001" in n[0])
        props = pmm0001[2]
        assert props["gene_name"] == "dnaN"

    def test_subset_fields_only_returns_requested_fields(self, adapter_subset_fields):
        nodes = adapter_subset_fields.get_nodes()
        for _, _, props in [n for n in nodes if n[1] == "gene"]:
            assert "locus_tag" in props
            assert "product" in props
            assert "gene_name" in props
            assert "pfam_ids" not in props

    def test_dropped_properties_not_in_gene_nodes(self, adapter):
        """Verify that dropped gene properties are absent from node dicts.

        Note: seed_ortholog and seed_ortholog_evalue were originally in this
        list but were re-added in F4 ship 4.2. max_annot_lvl remains dropped.
        """
        dropped_properties = [
            "locus_tag_ncbi", "locus_tag_cyanorak", "start_cyanorak", "end_cyanorak",
            "strand_cyanorak", "product_cyanorak", "cyanorak_Role",
            "cyanorak_Role_description", "tIGR_Role", "tIGR_Role_description",
            "ec_numbers", "go_terms", "go_term_descriptions", "kegg_ko",
            "kegg_ko_descriptions", "kegg_pathway", "kegg_module", "kegg_reaction",
            "kegg_brite", "cog_category", "eggnog_ogs", "eggnog_og_descriptions",
            "max_annot_lvl",
            "gene_name_source", "product_source", "function_description_source",
        ]
        nodes = adapter.get_nodes()
        gene_nodes = [n for n in nodes if n[1] == "gene"]
        assert len(gene_nodes) > 0, "Need at least one gene node to test"
        for _, _, props in gene_nodes:
            for dropped in dropped_properties:
                assert dropped not in props, (
                    f"Dropped property '{dropped}' found in gene node {props.get('locus_tag')}"
                )


# ---------------------------------------------------------------------------
# get_edges()
# ---------------------------------------------------------------------------


class TestGetEdges:
    def test_gene_organism_edges_present(self, adapter):
        edges = adapter.get_edges()
        gene_org = [e for e in edges if e[3] == "gene_belongs_to_organism"]
        assert len(gene_org) == 3

    def test_edge_structure(self, adapter):
        for edge_id, source, target, edge_type, props in adapter.get_edges():
            assert isinstance(edge_id, str)
            assert isinstance(source, str)
            assert isinstance(target, str)
            assert isinstance(edge_type, str)
            assert isinstance(props, dict)


# ---------------------------------------------------------------------------
# Organism node
# ---------------------------------------------------------------------------


class TestOrganismNode:
    def test_organism_node_has_organism_type(self, adapter):
        """Genome strain organisms should have organism_type='genome_strain'."""
        nodes = adapter.get_nodes()
        org_nodes = [n for n in nodes if n[1] == "organism"]
        assert len(org_nodes) == 1
        props = org_nodes[0][2]
        assert props.get("organism_type") == "genome_strain"

    def test_organism_node_created(self, adapter):
        nodes = adapter.get_nodes()
        org_nodes = [n for n in nodes if n[1] == "organism"]
        assert len(org_nodes) == 1

    def test_organism_node_id_contains_accession(self, adapter):
        nodes = adapter.get_nodes()
        org_node = next(n for n in nodes if n[1] == "organism")
        assert "GCF_000011465.1" in org_node[0]

    def test_organism_node_strain_name(self, adapter):
        nodes = adapter.get_nodes()
        org_node = next(n for n in nodes if n[1] == "organism")
        assert org_node[2]["strain_name"] == "MED4"

    def test_organism_node_preferred_name(self):
        a = CyanorakNcbi(
            data_dir="/fake/dir",
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
            preferred_name="Prochlorococcus MED4",
        )
        a.taxonomy = {}
        nodes = a._get_organism_node()
        assert nodes[0][2]["preferred_name"] == "Prochlorococcus MED4"

    def test_organism_node_name_synonyms_and_note(self):
        a = CyanorakNcbi(
            data_dir="/fake/dir",
            strain_name="MruberA",
            ncbi_accession="GCF_000836395.1",
            preferred_name="Meiothermus ruber",
            name_synonyms=["Meiothermus taiwanensis", ""],
            taxonomy_note="NCBI classifies this genome as M. taiwanensis",
        )
        a.taxonomy = {}
        props = a._get_organism_node()[0][2]
        assert props["preferred_name"] == "Meiothermus ruber"       # unchanged
        assert props["name_synonyms"] == ["Meiothermus taiwanensis"]  # blanks dropped
        assert props["taxonomy_note"].startswith("NCBI classifies")

    def test_organism_node_synonym_props_sparse_when_unset(self):
        a = CyanorakNcbi(data_dir="/fake/dir", strain_name="MED4", ncbi_accession="GCF_000011465.1")
        a.taxonomy = {}
        props = a._get_organism_node()[0][2]
        assert "name_synonyms" not in props and "taxonomy_note" not in props

    def test_split_synonyms(self):
        from multiomics_kg.adapters.cyanorak_ncbi_adapter import _split_synonyms
        assert _split_synonyms(None) == []
        assert _split_synonyms("") == []
        assert _split_synonyms("A; B ;;C") == ["A", "B", "C"]

    def test_organism_node_no_preferred_name_when_not_set(self):
        a = CyanorakNcbi(
            data_dir="/fake/dir",
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.taxonomy = {}
        nodes = a._get_organism_node()
        assert "preferred_name" not in nodes[0][2]

    def test_organism_node_taxonomy_from_download_data(self, temp_data_dir, merged_json_path):
        mock_tax = {"lineage": "Bacteria;Cyanobacteria", "genus": "Prochlorococcus"}
        with patch(
            "multiomics_kg.adapters.cyanorak_ncbi_adapter._fetch_ncbi_taxonomy",
            return_value=mock_tax,
        ):
            a = CyanorakNcbi(
                data_dir=temp_data_dir,
                strain_name="MED4",
                ncbi_accession="GCF_000011465.1",
                ncbi_taxon_id=59919,
            )
            a.download_data()
        nodes = a.get_nodes()
        org_node = next(n for n in nodes if n[1] == "organism")
        assert org_node[2].get("genus") == "Prochlorococcus"


# ---------------------------------------------------------------------------
# Organism node taxonomy
# ---------------------------------------------------------------------------


class TestOrganismNodeTaxonomy:
    def test_clade_in_organism_node(self):
        a = CyanorakNcbi(
            data_dir="/fake/dir",
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
            clade="HLI",
        )
        a.taxonomy = {}
        nodes = a._get_organism_node()
        assert nodes[0][2]["clade"] == "HLI"

    def test_no_clade_not_in_props(self):
        a = CyanorakNcbi(
            data_dir="/fake/dir",
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.taxonomy = {}
        nodes = a._get_organism_node()
        assert "clade" not in nodes[0][2]

    def test_taxonomy_ranks_propagated(self):
        a = CyanorakNcbi(
            data_dir="/fake/dir",
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.taxonomy = {
            "lineage": "Bacteria;Cyanobacteria",
            "phylum": "Cyanobacteria",
            "genus": "Prochlorococcus",
            "species": "Prochlorococcus marinus",
        }
        nodes = a._get_organism_node()
        props = nodes[0][2]
        assert props["phylum"] == "Cyanobacteria"
        assert props["genus"] == "Prochlorococcus"
        assert props["species"] == "Prochlorococcus marinus"

    def test_empty_taxonomy_no_extra_props(self):
        a = CyanorakNcbi(
            data_dir="/fake/dir",
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.taxonomy = {}
        nodes = a._get_organism_node()
        props = nodes[0][2]
        assert "lineage" not in props
        assert "genus" not in props

    def test_no_ncbi_accession_returns_empty(self):
        a = CyanorakNcbi(data_dir="/fake/dir")
        a.taxonomy = {}
        nodes = a._get_organism_node()
        assert nodes == []


# ---------------------------------------------------------------------------
# _fetch_ncbi_taxonomy
# ---------------------------------------------------------------------------


MOCK_TAX_XML = """<?xml version="1.0" ?>
<TaxaSet>
  <Taxon>
    <Lineage>cellular organisms; Bacteria; Cyanobacteria/Melainabacteria group</Lineage>
    <LineageEx>
      <Taxon>
        <ScientificName>Bacteria</ScientificName>
        <Rank>superkingdom</Rank>
      </Taxon>
      <Taxon>
        <ScientificName>Cyanobacteria</ScientificName>
        <Rank>phylum</Rank>
      </Taxon>
      <Taxon>
        <ScientificName>Prochlorococcus</ScientificName>
        <Rank>genus</Rank>
      </Taxon>
      <Taxon>
        <ScientificName>Prochlorococcus marinus</ScientificName>
        <Rank>species</Rank>
      </Taxon>
    </LineageEx>
  </Taxon>
</TaxaSet>
"""


@pytest.fixture
def mock_curl_ok():
    mock = MagicMock()
    mock.result = MOCK_TAX_XML
    with patch("multiomics_kg.adapters.cyanorak_ncbi_adapter.curl.Curl", return_value=mock):
        yield mock


class TestFetchNcbiTaxonomy:
    def test_parses_lineage_string(self, tmp_path, mock_curl_ok):
        result = _fetch_ncbi_taxonomy(59919, str(tmp_path))
        assert "Bacteria" in result["lineage"]

    def test_superkingdom_parsed(self, tmp_path, mock_curl_ok):
        result = _fetch_ncbi_taxonomy(59919, str(tmp_path))
        assert result["superkingdom"] == "Bacteria"

    def test_phylum_parsed(self, tmp_path, mock_curl_ok):
        result = _fetch_ncbi_taxonomy(59919, str(tmp_path))
        assert result["phylum"] == "Cyanobacteria"

    def test_genus_and_species_parsed(self, tmp_path, mock_curl_ok):
        result = _fetch_ncbi_taxonomy(59919, str(tmp_path))
        assert result["genus"] == "Prochlorococcus"
        assert result["species"] == "Prochlorococcus marinus"

    def test_writes_cache_file(self, tmp_path, mock_curl_ok):
        _fetch_ncbi_taxonomy(59919, str(tmp_path))
        assert (tmp_path / "taxonomy_59919.json").exists()

    def test_cache_hit_skips_curl(self, tmp_path):
        cache_path = tmp_path / "taxonomy_59919.json"
        with open(cache_path, "w") as f:
            json.dump({"lineage": "cached", "genus": "CachedGenus"}, f)
        with patch("multiomics_kg.adapters.cyanorak_ncbi_adapter.curl.Curl") as mock_curl:
            result = _fetch_ncbi_taxonomy(59919, str(tmp_path))
            mock_curl.assert_not_called()
        assert result["genus"] == "CachedGenus"

    def test_curl_failure_returns_empty_dict(self, tmp_path):
        mock = MagicMock()
        mock.result = None
        with patch("multiomics_kg.adapters.cyanorak_ncbi_adapter.curl.Curl", return_value=mock):
            result = _fetch_ncbi_taxonomy(59919, str(tmp_path))
        assert result == {}

    def test_malformed_xml_returns_empty_dict(self, tmp_path):
        mock = MagicMock()
        mock.result = "not valid xml <<<"
        with patch("multiomics_kg.adapters.cyanorak_ncbi_adapter.curl.Curl", return_value=mock):
            result = _fetch_ncbi_taxonomy(59919, str(tmp_path))
        assert result == {}


# ---------------------------------------------------------------------------
# MultiCyanorakNcbi
# ---------------------------------------------------------------------------


@pytest.fixture
def multi_data_dir(tmp_path):
    """Create two per-strain dirs with merged JSON files."""
    for strain in ["MED4", "MIT9312"]:
        strain_dir = tmp_path / strain
        strain_dir.mkdir()
        data = {
            f"{strain}_0001": {
                "locus_tag": f"{strain}_0001",
                "gene_name": f"gene_{strain}",
                "start": 100,
                "end": 500,
                "strand": "+",
                "product": "hypothetical protein",
                "cluster_number": f"CK_{strain}_001",
                "annotation_quality": 1,
            }
        }
        with open(strain_dir / "gene_annotations_merged.json", "w") as f:
            json.dump(data, f)
    return tmp_path


@pytest.fixture
def multi_config_csv(multi_data_dir, tmp_path):
    csv_path = tmp_path / "genomes.csv"
    with open(csv_path, "w") as f:
        f.write("ncbi_accession,data_dir,strain_name,ncbi_taxon_id,clade,preferred_name\n")
        f.write(f"GCF_000011465.1,{multi_data_dir}/MED4/,MED4,59919,HLI,Prochlorococcus MED4\n")
        f.write(f"GCF_000015645.1,{multi_data_dir}/MIT9312/,MIT9312,74546,HLII,Prochlorococcus MIT9312\n")
    return str(csv_path)


class TestMultiCyanorakNcbiConstruction:
    def test_loads_correct_number_of_adapters(self, multi_config_csv):
        multi = MultiCyanorakNcbi(config_list_file=multi_config_csv)
        assert len(multi.adapters) == 2

    def test_adapters_are_cyanorak_instances(self, multi_config_csv):
        multi = MultiCyanorakNcbi(config_list_file=multi_config_csv)
        for a in multi.adapters:
            assert isinstance(a, CyanorakNcbi)

    def test_kwargs_passed_to_adapters(self, multi_config_csv):
        multi = MultiCyanorakNcbi(config_list_file=multi_config_csv, add_prefix=False)
        for a in multi.adapters:
            assert a.add_prefix is False

    def test_clade_set_on_adapters(self, multi_config_csv):
        multi = MultiCyanorakNcbi(config_list_file=multi_config_csv)
        clades = {a.clade for a in multi.adapters}
        assert "HLI" in clades
        assert "HLII" in clades

    def test_comment_lines_skipped(self, tmp_path, multi_data_dir):
        csv_path = tmp_path / "genomes_with_comments.csv"
        with open(csv_path, "w") as f:
            f.write("ncbi_accession,data_dir,strain_name,ncbi_taxon_id,clade\n")
            f.write("# This is a comment\n")
            f.write(f"GCF_000011465.1,{multi_data_dir}/MED4/,MED4,59919,HLI\n")
        multi = MultiCyanorakNcbi(config_list_file=str(csv_path))
        assert len(multi.adapters) == 1

    def test_empty_clade_sets_none(self, tmp_path, multi_data_dir):
        csv_path = tmp_path / "genomes_no_clade.csv"
        with open(csv_path, "w") as f:
            f.write("ncbi_accession,data_dir,strain_name,ncbi_taxon_id,clade\n")
            f.write(f"GCF_000011465.1,{multi_data_dir}/MED4/,MED4,59919,\n")
        multi = MultiCyanorakNcbi(config_list_file=str(csv_path))
        assert multi.adapters[0].clade is None

    def test_preferred_name_passed_from_csv(self, multi_config_csv):
        multi = MultiCyanorakNcbi(config_list_file=multi_config_csv)
        preferred_names = {a.strain_name: a.preferred_name for a in multi.adapters}
        assert preferred_names["MED4"] == "Prochlorococcus MED4"
        assert preferred_names["MIT9312"] == "Prochlorococcus MIT9312"


class TestMultiCyanorakNcbiGetNodes:
    def test_aggregates_nodes_from_all_genomes(self, multi_config_csv):
        multi = MultiCyanorakNcbi(config_list_file=multi_config_csv)
        multi.download_data()
        nodes = multi.get_nodes()
        gene_nodes = [n for n in nodes if n[1] == "gene"]
        assert len(gene_nodes) == 2

    def test_organism_nodes_present(self, multi_config_csv):
        multi = MultiCyanorakNcbi(config_list_file=multi_config_csv)
        multi.download_data()
        nodes = multi.get_nodes()
        org_nodes = [n for n in nodes if n[1] == "organism"]
        assert len(org_nodes) == 2


class TestTreatmentOrganismNodes:
    @pytest.fixture
    def treatment_csv(self, tmp_path):
        path = tmp_path / "treatment_organisms.csv"
        with open(path, "w") as f:
            f.write("ncbi_taxon_id,organism_name\n")
            f.write("10754,Phage\n")
            f.write("# comment\n")
            f.write("413470,Marinobacter\n")
        return str(path)

    def test_no_treatment_nodes_without_file(self, multi_config_csv):
        multi = MultiCyanorakNcbi(config_list_file=multi_config_csv)
        multi.download_data()
        nodes = multi.get_nodes()
        org_nodes = [n for n in nodes if n[1] == "organism"]
        assert len(org_nodes) == 2

    def test_treatment_nodes_created(self, multi_config_csv, treatment_csv):
        with patch(
            "multiomics_kg.adapters.cyanorak_ncbi_adapter._fetch_ncbi_taxonomy",
            return_value={},
        ):
            multi = MultiCyanorakNcbi(
                config_list_file=multi_config_csv,
                treatment_organisms_file=treatment_csv,
            )
            multi.download_data()
            nodes = multi.get_nodes()
        treatment_nodes = [n for n in nodes if "ncbitaxon" in n[0]]
        assert len(treatment_nodes) == 2

    def test_treatment_node_ids(self, multi_config_csv, treatment_csv):
        with patch(
            "multiomics_kg.adapters.cyanorak_ncbi_adapter._fetch_ncbi_taxonomy",
            return_value={},
        ):
            multi = MultiCyanorakNcbi(
                config_list_file=multi_config_csv,
                treatment_organisms_file=treatment_csv,
            )
            multi.download_data()
            nodes = multi.get_nodes()
        ids = [n[0] for n in nodes if "ncbitaxon" in n[0]]
        assert any("10754" in nid for nid in ids)
        assert any("413470" in nid for nid in ids)

    def test_treatment_node_preferred_name(self, multi_config_csv, treatment_csv):
        with patch(
            "multiomics_kg.adapters.cyanorak_ncbi_adapter._fetch_ncbi_taxonomy",
            return_value={},
        ):
            multi = MultiCyanorakNcbi(
                config_list_file=multi_config_csv,
                treatment_organisms_file=treatment_csv,
            )
            multi.download_data()
            nodes = multi.get_nodes()
        treatment_nodes = {n[0]: n[2] for n in nodes if "ncbitaxon" in n[0]}
        assert treatment_nodes["ncbitaxon:10754"]["preferred_name"] == "Phage"
        assert treatment_nodes["ncbitaxon:413470"]["preferred_name"] == "Marinobacter"

    def test_comments_skipped_in_treatment_csv(self, multi_config_csv, treatment_csv):
        with patch(
            "multiomics_kg.adapters.cyanorak_ncbi_adapter._fetch_ncbi_taxonomy",
            return_value={},
        ):
            multi = MultiCyanorakNcbi(
                config_list_file=multi_config_csv,
                treatment_organisms_file=treatment_csv,
            )
            multi.download_data()
            nodes = multi.get_nodes()
        treatment_nodes = [n for n in nodes if "ncbitaxon" in n[0]]
        assert len(treatment_nodes) == 2

    def test_treatment_nodes_have_organism_type_treatment(self, multi_config_csv, treatment_csv):
        with patch(
            "multiomics_kg.adapters.cyanorak_ncbi_adapter._fetch_ncbi_taxonomy",
            return_value={},
        ):
            multi = MultiCyanorakNcbi(
                config_list_file=multi_config_csv,
                treatment_organisms_file=treatment_csv,
            )
            multi.download_data()
            nodes = multi.get_nodes()
        treatment_nodes = [n for n in nodes if "ncbitaxon" in n[0]]
        for node in treatment_nodes:
            assert node[2].get("organism_type") == "treatment", (
                f"Treatment node {node[0]} missing organism_type='treatment'"
            )


# ---------------------------------------------------------------------------
# Integration: real cache data (skipped if not available)
# ---------------------------------------------------------------------------


@pytest.fixture
def real_data_dir():
    path = "cache/data/Prochlorococcus/genomes/MED4"
    if not os.path.exists(os.path.join(path, "gene_annotations_merged.json")):
        pytest.skip("Real MED4 cache data not available")
    return path


class TestIntegrationWithRealData:
    def test_real_data_loads(self, real_data_dir):
        a = CyanorakNcbi(
            data_dir=real_data_dir,
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.download_data()
        assert len(a.data_df) > 1000

    def test_real_data_gene_nodes(self, real_data_dir):
        a = CyanorakNcbi(
            data_dir=real_data_dir,
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.download_data()
        nodes = a.get_nodes()
        gene_nodes = [n for n in nodes if n[1] == "gene"]
        assert len(gene_nodes) > 1000

    def test_real_data_known_locus_tag(self, real_data_dir):
        a = CyanorakNcbi(
            data_dir=real_data_dir,
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.download_data()
        nodes = a.get_nodes()
        gene_nodes = {n[0]: n[2] for n in nodes if n[1] == "gene"}
        pmm0001 = next(
            (props for _, props in gene_nodes.items() if props.get("locus_tag") == "PMM0001"),
            None,
        )
        assert pmm0001 is not None
        assert pmm0001.get("gene_name") == "dnaN"

    def test_real_data_list_fields_are_lists(self, real_data_dir):
        a = CyanorakNcbi(
            data_dir=real_data_dir,
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.download_data()
        nodes = a.get_nodes()
        for _, _, props in [n for n in nodes if n[1] == "gene"][:10]:
            if "gene_name_synonyms" in props:
                assert isinstance(props["gene_name_synonyms"], list)
            # Removed fields should not appear on gene nodes
            assert "gene_synonyms" not in props
            assert "alternative_locus_tags" not in props
            assert "old_locus_tags" not in props
            assert "pfam_ids" not in props


# ---------------------------------------------------------------------------
# MCP gene lookup computed fields (organism_name, gene_summary, all_identifiers)
# ---------------------------------------------------------------------------


class TestMcpGeneLookupFields:
    """Verify the adapter passes through the 3 computed fields from merged JSON."""

    def test_organism_name_on_all_genes(self, adapter):
        nodes = adapter.get_nodes()
        gene_nodes = [n for n in nodes if n[1] == "gene"]
        for _, _, props in gene_nodes:
            assert props.get("organism_name") == "Prochlorococcus MED4"

    def test_gene_summary_present(self, adapter):
        nodes = adapter.get_nodes()
        pmm0001 = next(n for n in nodes if n[1] == "gene" and "PMM0001" in n[0])
        summary = pmm0001[2].get("gene_summary")
        assert summary is not None
        assert "dnaN" in summary
        assert "::" in summary

    def test_gene_summary_no_pipe(self, adapter):
        nodes = adapter.get_nodes()
        for _, _, props in [n for n in nodes if n[1] == "gene"]:
            summary = props.get("gene_summary", "")
            assert "|" not in summary

    def test_all_identifiers_is_list(self, adapter):
        nodes = adapter.get_nodes()
        pmm0001 = next(n for n in nodes if n[1] == "gene" and "PMM0001" in n[0])
        ids = pmm0001[2].get("all_identifiers")
        assert isinstance(ids, list)
        assert "TX50_RS00020" in ids
        assert "CK_Pro_MED4_00001" in ids
        assert "WP_011131639.1" in ids

    def test_all_identifiers_excludes_locus_tag_and_gene_name(self, adapter):
        nodes = adapter.get_nodes()
        pmm0001 = next(n for n in nodes if n[1] == "gene" and "PMM0001" in n[0])
        ids = pmm0001[2].get("all_identifiers", [])
        assert "PMM0001" not in ids  # locus_tag excluded (scalar-indexed)
        assert "dnaN" not in ids     # gene_name excluded (scalar-indexed)

    def test_enum_has_new_fields(self):
        assert GeneNodeField.ORGANISM_NAME.value == "organism_name"
        assert GeneNodeField.GENE_SUMMARY.value == "gene_summary"
        assert GeneNodeField.ALL_IDENTIFIERS.value == "all_identifiers"


# ─── Test: _load_protein_sequences (FAA parser) ──────────────────────────────


class TestLoadProteinSequences:
    def test_parses_simple_records(self, tmp_path):
        faa = tmp_path / "protein.faa"
        faa.write_text(
            ">WP_001 dnaN [Prochlorococcus]\n"
            "MKLALLISVLLLAS\n"
            "PSEQ\n"
            ">WP_002 conserved hypothetical [Prochlorococcus]\n"
            "MEEEKVVRR\n"
        )
        result = _load_protein_sequences(str(faa))
        assert result == {
            "WP_001": "MKLALLISVLLLASPSEQ",
            "WP_002": "MEEEKVVRR",
        }

    def test_uses_first_whitespace_token_as_id(self, tmp_path):
        """Headers like '>WP_002805124.1 MULTISPECIES: ...' must key on WP_xxx only."""
        faa = tmp_path / "protein.faa"
        faa.write_text(
            ">WP_002805124.1 MULTISPECIES: photosystem II reaction center protein I [Prochlorococcus]\n"
            "MLALKISVYTI\n"
        )
        result = _load_protein_sequences(str(faa))
        assert "WP_002805124.1" in result
        assert result["WP_002805124.1"] == "MLALKISVYTI"

    def test_returns_empty_dict_when_file_missing(self, tmp_path):
        result = _load_protein_sequences(str(tmp_path / "nonexistent.faa"))
        assert result == {}

    def test_returns_empty_dict_for_empty_file(self, tmp_path):
        faa = tmp_path / "protein.faa"
        faa.write_text("")
        assert _load_protein_sequences(str(faa)) == {}


# ─── Test: gene nodes carry sequence from protein.faa ───────────────────────


def _write_test_faa(directory):
    """Write a protein.faa whose WP_ ids match MERGED_JSON_DATA's protein_ids."""
    faa_path = os.path.join(directory, "protein.faa")
    with open(faa_path, "w") as f:
        # Two of the three test genes have FASTA entries; PMM0003 / WP_011131641.1
        # is intentionally omitted to exercise the missing-sequence path.
        f.write(">WP_011131639.1 DNA polymerase III, beta [Prochlorococcus]\n")
        f.write("MKLAALLLISTV\n")
        f.write("EEPSEQ\n")
        f.write(">WP_011131640.1 hypothetical [Prochlorococcus]\n")
        f.write("MEEEKVVRR\n")


class TestGeneSequence:
    def test_gene_node_carries_sequence_from_faa(self, temp_data_dir, merged_json_path):
        _write_test_faa(temp_data_dir)
        a = CyanorakNcbi(
            data_dir=temp_data_dir,
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.download_data()
        nodes = a.get_nodes()
        gene_nodes = {props["locus_tag"]: props for _, label, props in nodes if label == "gene"}

        assert gene_nodes["PMM0001"]["sequence"] == "MKLAALLLISTVEEPSEQ"
        assert gene_nodes["PMM0002"]["sequence"] == "MEEEKVVRR"

    def test_missing_sequence_omitted_silently(self, temp_data_dir, merged_json_path):
        """Genes without a matching WP_ in the FAA should not get a sequence prop."""
        _write_test_faa(temp_data_dir)  # only WP_011131639/640, not 641
        a = CyanorakNcbi(
            data_dir=temp_data_dir,
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.download_data()
        nodes = a.get_nodes()
        gene_nodes = {props["locus_tag"]: props for _, label, props in nodes if label == "gene"}

        # PMM0003 has protein_id=WP_011131641.1 but no FAA entry
        assert "sequence" not in gene_nodes["PMM0003"]

    def test_no_protein_faa_present(self, temp_data_dir, merged_json_path):
        """When protein.faa is absent entirely, no gene gets a sequence (no error)."""
        a = CyanorakNcbi(
            data_dir=temp_data_dir,
            strain_name="MED4",
            ncbi_accession="GCF_000011465.1",
        )
        a.download_data()
        nodes = a.get_nodes()
        for _, label, props in nodes:
            if label == "gene":
                assert "sequence" not in props


# ─── Test: Cyanorak translation fallback for genes NCBI never called ─────────

from multiomics_kg.adapters.cyanorak_ncbi_adapter import (  # noqa: E402
    _load_cyanorak_translations,
)

_FALLBACK_MERGED = {
    "PMM0001": {
        "locus_tag": "PMM0001",
        "protein_id": "WP_011131639.1",
        "locus_tag_cyanorak": "CK_Pro_MED4_00001",
        "start": 174, "end": 1331, "strand": "+",
        "product": "DNA polymerase III subunit beta",
    },
    # Cyanorak-only: no protein_id, placed by the coordinate fallback
    "PMM0573": {
        "locus_tag": "PMM0573",
        "locus_tag_cyanorak": "CK_Pro_MED4_00573",
        "start": 539879, "end": 540154, "strand": "-",
        "product": "AbrB-like transcriptional regulator",
    },
    # Neither a RefSeq protein nor a Cyanorak translation
    "PMM9999": {
        "locus_tag": "PMM9999",
        "locus_tag_cyanorak": "CK_Pro_MED4_09999",
        "product": "pseudogene",
    },
}


def _write_fallback_fixture(directory, with_cyanorak_gff=True):
    with open(os.path.join(directory, "gene_annotations_merged.json"), "w") as f:
        json.dump(_FALLBACK_MERGED, f)
    with open(os.path.join(directory, "protein.faa"), "w") as f:
        f.write(">WP_011131639.1 DNA polymerase III, beta [Prochlorococcus]\n")
        f.write("MKLAALLLISTVEEPSEQ\n")
    if with_cyanorak_gff:
        cdir = os.path.join(directory, "cyanorak")
        os.makedirs(cdir, exist_ok=True)
        with open(os.path.join(cdir, "Pro_MED4.gff"), "w") as f:
            f.write("##gff-version 3\n")
            f.write("Pro_MED4_chromosome\tcyanorak\tsequence_assembly\t1\t1657990\t.\t+\t0\tID=Pro_MED4_chromosome\n")
            # matched gene: Cyanorak's translation differs from RefSeq's on purpose
            f.write("Pro_MED4_chromosome\tcyanorak\tCDS\t174\t1331\t.\t+\t0\t"
                    "ID=CK_Pro_MED4_00001;product=DNA polymerase III%2C beta subunit;"
                    "translation=MKLAALLLISTVEEPSEX#\n")
            # Cyanorak-only gene: literal start-codon residue V, '+' stop glyph
            f.write("Pro_MED4_chromosome\tcyanorak\tCDS\t539879\t540154\t.\t-\t0\t"
                    "ID=CK_Pro_MED4_00573;product=AbrB-like;translation=VAAAQQ+\n")
            # '*' stop glyph, URL-encoded
            f.write("Pro_MED4_chromosome\tcyanorak\tCDS\t600000\t600300\t.\t+\t0\t"
                    "ID=CK_Pro_MED4_00600;translation=MSTOP%2A\n")
            # a CDS with no translation attribute at all
            f.write("Pro_MED4_chromosome\tcyanorak\tCDS\t700000\t700300\t.\t+\t0\t"
                    "ID=CK_Pro_MED4_00700;product=no translation here\n")


class TestLoadCyanorakTranslations:
    def test_strips_stop_glyph_and_normalises_first_residue(self, temp_data_dir):
        _write_fallback_fixture(temp_data_dir)
        result = _load_cyanorak_translations(
            os.path.join(temp_data_dir, "cyanorak", "Pro_MED4.gff")
        )
        assert result["CK_Pro_MED4_00001"] == "MKLAALLLISTVEEPSEX"   # '#' stripped
        assert result["CK_Pro_MED4_00573"] == "MAAAQQ"               # '+' stripped, V→M
        assert result["CK_Pro_MED4_00600"] == "MSTOP"                # '%2A' decoded, '*' stripped
        assert "CK_Pro_MED4_00700" not in result

    def test_missing_file_is_empty(self, temp_data_dir):
        assert _load_cyanorak_translations(os.path.join(temp_data_dir, "nope.gff")) == {}


class TestCyanorakSequenceFallback:
    def _gene_nodes(self, temp_data_dir, **kw):
        _write_fallback_fixture(temp_data_dir, **kw)
        a = CyanorakNcbi(
            data_dir=temp_data_dir, strain_name="MED4", ncbi_accession="GCF_000011465.1",
        )
        a.download_data()
        return {props["locus_tag"]: props for _, label, props in a.get_nodes() if label == "gene"}

    def test_gene_without_refseq_protein_gets_cyanorak_translation(self, temp_data_dir):
        nodes = self._gene_nodes(temp_data_dir)
        assert nodes["PMM0573"]["sequence"] == "MAAAQQ"
        assert nodes["PMM0573"]["sequence_source"] == "cyanorak"

    def test_refseq_sequence_wins_over_cyanorak_translation(self, temp_data_dir):
        nodes = self._gene_nodes(temp_data_dir)
        assert nodes["PMM0001"]["sequence"] == "MKLAALLLISTVEEPSEQ"
        assert nodes["PMM0001"]["sequence_source"] == "ncbi"

    def test_gene_with_no_sequence_has_no_source_either(self, temp_data_dir):
        nodes = self._gene_nodes(temp_data_dir)
        assert "sequence" not in nodes["PMM9999"]
        assert "sequence_source" not in nodes["PMM9999"]

    def test_no_cyanorak_directory_means_no_fallback(self, temp_data_dir):
        nodes = self._gene_nodes(temp_data_dir, with_cyanorak_gff=False)
        assert "sequence" not in nodes["PMM0573"]
        assert nodes["PMM0001"]["sequence_source"] == "ncbi"


# ---------------------------------------------------------------------------
# Assembly quality on the organism node (spec 2026-11-18)
# ---------------------------------------------------------------------------

_ASM_FIX = os.path.join(os.path.dirname(__file__), "fixtures", "assembly_reports")


class TestOrganismAssemblyProperties:
    def _adapter(self, data_dir, merged_json_path):
        a = CyanorakNcbi(data_dir=data_dir, strain_name="MED4",
                         ncbi_accession="GCF_000011465.1")
        a.download_data()
        return a

    def _write_report(self, data_dir, mutate=None):
        with open(os.path.join(_ASM_FIX, "MED4.json")) as f:
            wrapped = json.load(f)
        if mutate:
            mutate(wrapped)
        with open(os.path.join(data_dir, "assembly_report.json"), "w") as f:
            json.dump(wrapped, f)

    def test_report_properties_on_node(self, temp_data_dir, merged_json_path):
        self._write_report(temp_data_dir)
        props = self._adapter(temp_data_dir, merged_json_path)._get_organism_node()[0][2]
        assert props["assembly_level"] == "complete_genome"
        assert props["checkm_contamination"] == 0.0
        assert props["checkm_completeness"] == 99.45

    def test_missing_report_file(self, temp_data_dir, merged_json_path, caplog):
        a = self._adapter(temp_data_dir, merged_json_path)
        props = a._get_organism_node()[0][2]
        assert not [k for k in props if k.startswith(("assembly_", "checkm_"))]
        assert "MED4" in caplog.text and "assembly_report.json" in caplog.text

    def test_report_for_other_accession_is_ignored(self, temp_data_dir, merged_json_path, caplog):
        def mutate(w):
            w["report"]["accession"] = "GCF_000011465.2"
        self._write_report(temp_data_dir, mutate)
        props = self._adapter(temp_data_dir, merged_json_path)._get_organism_node()[0][2]
        assert not [k for k in props if k.startswith(("assembly_", "checkm_"))]
        assert "GCF_000011465.2" in caplog.text

    def test_strings_are_cleaned(self, temp_data_dir, merged_json_path):
        def mutate(w):
            w["report"]["assembly_info"]["assembly_name"] = "ASM'1|v1"
        self._write_report(temp_data_dir, mutate)
        props = self._adapter(temp_data_dir, merged_json_path)._get_organism_node()[0][2]
        assert "'" not in props["assembly_name"] and "|" not in props["assembly_name"]
        assert "’" in props["assembly_name"]

    def test_treatment_nodes_have_no_assembly_properties(self, tmp_path, multi_config_csv):
        treat = tmp_path / "treatment.csv"
        treat.write_text("ncbi_taxon_id,organism_name\n10239,Phage\n")
        multi = MultiCyanorakNcbi(config_list_file=multi_config_csv,
                                  treatment_organisms_file=str(treat))
        with patch("multiomics_kg.adapters.cyanorak_ncbi_adapter._fetch_ncbi_taxonomy",
                   return_value={}):
            nodes = multi._get_treatment_organism_nodes()
        assert nodes and not [k for _, _, p in nodes for k in p
                              if k.startswith(("assembly_", "checkm_"))]
