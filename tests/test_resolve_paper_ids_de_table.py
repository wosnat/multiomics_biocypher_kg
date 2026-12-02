"""resolve_table (DE csv tables): a row with an empty name_col is resolved through the
table's other declared id columns; only a row with no id at all is `empty`."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

import multiomics_kg.download.resolve_paper_ids as rpi


def _seed_mapping(genome_dir: Path) -> None:
    genome_dir.mkdir(parents=True, exist_ok=True)
    genes = ["PMN2A_RS00015", "PMN2A_RS00020", "PMN2A_RS00025"]
    mapping = {
        "version": 2,
        "strain": "NATL2A",
        "specific_lookup": {**{g: g for g in genes}, "NATL2_00011": "PMN2A_RS00025"},
        "multi_lookup": {},
        "conflicts": {},
        "genes": {g: {"tier1_ids": [g], "tier2_ids": [], "tier3_ids": []} for g in genes},
        "stats": {"n_genes": 3, "n_specific": 4, "n_multi": 0, "n_conflicts": 0, "passes": 1},
    }
    (genome_dir / "gene_id_mapping.json").write_text(json.dumps(mapping))


def test_empty_name_col_resolves_through_other_id_column(tmp_path, monkeypatch):
    (tmp_path / "s3.csv").write_text(
        "NCBI ID,Old ID,log2FC,padj\n"
        "PMN2A_RS00015,,1.5,0.01\n"
        ",NATL2_00011,-2.0,0.001\n"   # empty name_col, gene named by the old locus tag
        ",,0.3,0.9\n"                 # no id at all
        ",UNKNOWN_9,0.4,0.5\n"        # an id that resolves to nothing
    )
    genome_dir = tmp_path / "cache/data/Prochlorococcus/genomes/NATL2A"
    _seed_mapping(genome_dir)
    monkeypatch.setattr(rpi, "get_genome_dir", lambda organism, project_root=None: str(genome_dir))
    monkeypatch.setattr(rpi, "PROJECT_ROOT", tmp_path)
    table = {
        "type": "csv",
        "filename": "s3.csv",
        "organism": "Prochlorococcus NATL2A",
        "id_columns": [{"column": "Old ID", "id_type": "old_locus_tag"}],
        "statistical_analyses": [{"id": "a", "name_col": "NCBI ID", "logfc_col": "log2FC"}],
    }
    result = rpi.resolve_table("Biller 2018", "s3", table, force=True)

    out = pd.read_csv(tmp_path / "s3_resolved.csv")
    assert out["resolved_locus_tag"].tolist()[:2] == ["PMN2A_RS00015", "PMN2A_RS00025"]
    assert out["resolution_method"].tolist()[2] == "empty"
    assert pd.isna(out["resolved_locus_tag"].iloc[3])
    assert out["resolution_method"].iloc[3] != "empty"
    assert result["total"] == 3 and result["resolved"] == 2
    assert result["method_counts"]["empty"] == 1
    assert result["unresolved_rows"][0]["raw_id"] == ""


def test_row_has_no_id():
    cols = [{"column": "Old ID"}]
    assert rpi.row_has_no_id(pd.Series({"g": None, "Old ID": " "}), "g", cols)
    assert not rpi.row_has_no_id(pd.Series({"g": None, "Old ID": "NATL2_00011"}), "g", cols)
    assert not rpi.row_has_no_id(pd.Series({"g": "PMN2A_RS00015", "Old ID": None}), "g", cols)
    # an id column the table does not carry counts as empty
    assert rpi.row_has_no_id(pd.Series({"g": float("nan")}), "g", cols)
