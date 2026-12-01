"""Unit tests for edge-level provenance/confidence (design 2026-08-10 §5.3)."""

import pytest

from multiomics_kg.utils.annotation_provenance import annotation_edge_props


def _gene():
    return {
        "go_terms": ["GO:1", "GO:2", "GO:3"],
        "go_terms_source": {
            "GO:1": ["eggnog", "ncbi", "interproscan"],     # multi-source, curated
            "GO:2": ["interproscan"],                      # interproscan-only
            "GO:3": ["cyanorak"],                        # curated, single
        },
        "go_terms_evidence": {"GO:2": "domain_inferred"},  # sparse: only interproscan-touched
        "pfam_ids": ["PF1"],
        "pfam_ids_source": {"PF1": ["eggnog", "interproscan"]},  # dependent pair
        "pfam_ids_evidence": {"PF1": "curated"},
    }


def test_curated_multisource_high_score():
    p = annotation_edge_props(_gene(), "go_terms", "GO:1")
    assert p["sources"] == ["eggnog", "ncbi", "interproscan"]
    assert p["evidence"] == "curated"
    assert p["evidence_score"] == 1.0          # >=2 indep + curated + not domain; 3/3


def test_domain_inferred_low_score():
    p = annotation_edge_props(_gene(), "go_terms", "GO:2")
    assert p["evidence"] == "domain_inferred"
    assert p["evidence_score"] == 0.0          # single source, not curated, domain; 0/3


def test_curated_single_source_defaults_evidence():
    p = annotation_edge_props(_gene(), "go_terms", "GO:3")
    assert p["evidence"] == "curated"        # no evidence entry → default curated
    assert p["evidence_score"] == 0.667          # curated + not domain, but 1 source; 2/3


def test_pfam_eggnog_interpro_not_independent():
    """eggNOG-Pfam and InterPro-Pfam are the same signal — no +1 for corroboration."""
    p = annotation_edge_props(_gene(), "pfam_ids", "PF1")
    # A recorded 'curated' with no curated source is re-derived (DOC-001):
    # eggnog + interproscan on Pfam = family_inferred, so only the "not domain"
    # signal fires = 1/3; the dependent pair does NOT add the corroboration +1.
    assert p["evidence"] == "family_inferred"
    assert p["evidence_score"] == 0.333


# ── DOC-001 (2026-08-29): eggNOG transfer is family_inferred, never curated ──

@pytest.mark.parametrize("sources,recorded,expected", [
    (["eggnog"],                 None,              "family_inferred"),  # untouched eggNOG-only token
    (["eggnog"],                 "curated",         "family_inferred"),  # stale merge value is overridden
    (["eggnog", "interproscan"], "curated",         "family_inferred"),  # CAZy/EC/GO pair (old artefact)
    (["eggnog", "interproscan"], "signature",       "signature"),        # Pfam pair keeps the direct hit
    (["eggnog", "interproscan"], "domain_inferred", "family_inferred"),  # eggNOG floor beats domain
    (["eggnog", "ncbi"],         None,              "curated"),          # a curated source wins
    (["uniprot"],                None,              "family_inferred"),  # unreviewed TrEMBL is not curated
    (["uniprot"],                "curated",         "family_inferred"),  # stale merge value is overridden
    (["uniprot", "interproscan"], "curated",        "family_inferred"),
    (["uniprot", "interproscan"], "domain_inferred", "family_inferred"),
    (["cyanorak", "uniprot"],    None,              "curated"),
    (["ncbi"],                   None,              "curated"),
    (["cyanorak"],               None,              "curated"),
    (["interproscan"],           "domain_inferred", "domain_inferred"),
    (["interproscan"],           "family_inferred", "family_inferred"),
    (["interproscan"],           "signature",       "signature"),
])
def test_evidence_is_derived_from_sources(sources, recorded, expected):
    from multiomics_kg.utils.annotation_provenance import derive_evidence
    assert derive_evidence(sources, recorded) == expected
    gene = {"go_terms_source": {"GO:1": sources}}
    if recorded:
        gene["go_terms_evidence"] = {"GO:1": recorded}
    assert annotation_edge_props(gene, "go_terms", "GO:1")["evidence"] == expected


def test_eggnog_is_not_a_curated_source():
    from multiomics_kg.utils import annotation_provenance as ap
    assert "eggnog" not in ap._CURATED_SOURCES
    assert ap._CURATED_SOURCES == {"ncbi", "cyanorak"}


def test_uniprot_is_not_a_curated_source():
    """Every UniProt entry the KG loads is unreviewed TrEMBL (automatic annotation)."""
    from multiomics_kg.utils import annotation_provenance as ap
    from multiomics_kg.download import build_gene_annotations as bga
    assert "uniprot" not in ap._CURATED_SOURCES
    assert bga._CURATED_SOURCES == ap._CURATED_SOURCES


@pytest.mark.parametrize("field,expected", [
    ("pfam_ids", "signature"),        # UniProt's Pfam xref is InterPro's HMM hit
    ("go_terms", "family_inferred"),
    ("ec_numbers", "family_inferred"),
])
def test_uniprot_only_rung_depends_on_field(field, expected):
    gene = {f"{field}_source": {"T": ["uniprot"]}}
    assert annotation_edge_props(gene, field, "T")["evidence"] == expected


def test_missing_token_is_curated_no_sources():
    p = annotation_edge_props({"go_terms": ["GO:9"]}, "go_terms", "GO:9")
    assert p["evidence"] == "curated"
    assert "sources" not in p
    assert p["evidence_score"] == 0.667


def test_source_values_are_all_data_source_ids():
    """R2: every declared sources value must be an id in gene_annotations_config."""
    import yaml
    from multiomics_kg.utils.controlled_vocab import load_vocabularies
    cfg = yaml.safe_load(open("config/gene_annotations_config.yaml"))
    from multiomics_kg.adapters.data_source_adapter import data_source_ids
    ds_ids = data_source_ids(cfg)
    for entry in load_vocabularies().values():
        if entry.property == "sources":
            undeclared = set(entry.values) - ds_ids
            assert not undeclared, (
                f"{entry.id} declares source value(s) {sorted(undeclared)} with "
                f"no matching DataSource id. Known ids: {sorted(ds_ids)}")


def test_interpro_source_label_is_interproscan():
    gene = {"go_terms_source": {"GO:1": ["interproscan"]},
            "go_terms_evidence": {"GO:1": "domain_inferred"}}
    props = annotation_edge_props(gene, "go_terms", "GO:1")
    assert props["sources"] == ["interproscan"]


@pytest.mark.parametrize("sources,evidence,expected", [
    (["ncbi", "eggnog"],    "curated",         1.0),    # 3/3
    (["uniprot", "eggnog"], "curated",         0.667),  # unreviewed UniProt: family_inferred, 2/3
    (["eggnog"],            "curated",         0.333),  # re-derived to family_inferred: 1/3
    (["eggnog"],            "family_inferred", 0.333),  # 1/3
    (["interproscan"],      "domain_inferred", 0.0),    # 0/3
])
def test_evidence_score_is_normalized_to_unit_interval(sources, evidence, expected):
    gene = {"go_terms_source": {"GO:1": sources},
            "go_terms_evidence": {"GO:1": evidence}}
    assert annotation_edge_props(gene, "go_terms", "GO:1")["evidence_score"] == expected


def test_score_is_rounded_to_three_decimals():
    gene = {"go_terms_source": {"GO:1": ["eggnog"]},
            "go_terms_evidence": {"GO:1": "family_inferred"}}
    score = annotation_edge_props(gene, "go_terms", "GO:1")["evidence_score"]
    assert isinstance(score, float)
    assert score == round(score, 3)


def test_round_recovers_the_raw_signal_count():
    """KG-IPT-012: round, never truncate — 0.333 * 3 = 0.999.

    Exercises the actual recovery path against a real emitted score, not
    Python's `round` in isolation: single source + family_inferred fires
    exactly one of the three signals ("not domain_inferred"), so
    evidence_score = 1/3 = 0.333, and round(score * signal_count) must
    recover that raw count of 1.
    """
    gene = {"go_terms_source": {"GO:1": ["eggnog"]},
            "go_terms_evidence": {"GO:1": "family_inferred"}}
    score = annotation_edge_props(gene, "go_terms", "GO:1")["evidence_score"]
    assert score == 0.333
    assert round(score * 3) == 1
