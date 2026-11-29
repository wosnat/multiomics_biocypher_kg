"""Curated gene-name overrides (config/gene_name_overrides.yaml) applied in the step-2 merge."""
from __future__ import annotations

import pytest

from multiomics_kg.download.build_gene_annotations import (
    AnnotationBuilder,
    apply_gene_name_overrides,
    load_gene_name_overrides,
)
from multiomics_kg.download.utils.cli import load_config

FAMILY = {"pattern": r"hli\d+", "members": {"PMM1317": "hli13", "PMM0816": "hli18",
                                            "PMM1399": "hli6", "PMM0064": "hli2"}}


def test_member_keeps_only_its_number():
    g = {"locus_tag": "PMM0816", "gene_name": "hli",
         "gene_synonyms": ["hli18", "hli8", "PMM0816"], "gene_name_synonyms": ["hli18", "hli8"]}
    apply_gene_name_overrides(g, [FAMILY])
    assert g["gene_name"] == "hli"
    assert g["gene_synonyms"] == ["hli18", "PMM0816"]
    assert g["gene_name_synonyms"] == ["hli18"]


def test_wrong_numbered_gene_name_replaced():
    g = {"locus_tag": "PMM1317", "gene_name": "hli6", "gene_name_source": "cyanorak",
         "gene_name_synonyms": ["hli13"], "gene_synonyms": ["hli13"]}
    apply_gene_name_overrides(g, [FAMILY])
    assert g["gene_name"] == "hli13"
    assert g["gene_name_source"] == "curated"
    assert "hli6" not in g["gene_synonyms"] + g["gene_name_synonyms"]


def test_member_number_added_when_missing():
    g = {"locus_tag": "PMM1399", "gene_name": "hli", "gene_name_synonyms": ["hli16", "hli6"]}
    apply_gene_name_overrides(g, [FAMILY])
    assert g["gene_name_synonyms"] == ["hli6"]
    assert g["gene_synonyms"] == ["hli6"]


def test_non_member_loses_numbered_tokens():
    g = {"locus_tag": "PMM9999", "gene_name": "hli7", "gene_synonyms": ["hli7", "xyz"],
         "gene_name_synonyms": ["hli7", "xyz"]}
    apply_gene_name_overrides(g, [FAMILY])
    assert g["gene_name"] is None
    assert g["gene_synonyms"] == ["xyz"] and g["gene_name_synonyms"] == ["xyz"]


def test_pattern_is_full_match_case_insensitive():
    g = {"locus_tag": "PMM0064", "gene_name": "hli", "gene_name_synonyms": ["HLI9", "hliR", "hli2a"]}
    apply_gene_name_overrides(g, [FAMILY])
    assert g["gene_name_synonyms"] == ["hliR", "hli2a", "hli2"]


def test_build_merged_derived_fields_follow_override():
    config = load_config("config/gene_annotations_config.yaml")
    builder = AnnotationBuilder(config)
    gm = {"locus_tag": "PMM1317", "gene_names_cyanorak": "hli6", "gene_names": "hli13",
          "product_cyanorak": "high light inducible protein"}
    merged = builder.build_merged(gm, {}, {}, name_overrides=[FAMILY])
    assert merged["gene_name"] == "hli13"
    assert merged["gene_summary"].startswith("hli13 :: ")
    assert "hli6" not in (merged.get("all_identifiers") or [])
    assert "hli13" not in (merged.get("gene_name_synonyms") or [])  # canonical name not duplicated


def test_loader_rejects_member_not_matching_pattern(tmp_path):
    p = tmp_path / "o.yaml"
    p.write_text("MED4:\n  - pattern: 'hli\\d+'\n    source: s\n    reason: r\n"
                 "    members:\n      PMM0001: psbA\n")
    with pytest.raises(ValueError, match="does not match"):
        load_gene_name_overrides(p)


def test_loader_rejects_duplicate_symbol(tmp_path):
    p = tmp_path / "o.yaml"
    p.write_text("MED4:\n  - pattern: 'hli\\d+'\n    source: s\n    reason: r\n"
                 "    members:\n      PMM0001: hli1\n      PMM0002: hli1\n")
    with pytest.raises(ValueError, match="more than one gene"):
        load_gene_name_overrides(p)


def test_committed_config_med4_hli():
    o = load_gene_name_overrides("config/gene_name_overrides.yaml")
    (fam,) = o["MED4"]
    assert sorted(fam["members"].values(), key=lambda s: int(s[3:])) == [f"hli{i}" for i in range(1, 23)]
    assert fam["members"]["PMM1317"] == "hli13" and fam["members"]["PMM1399"] == "hli6"
