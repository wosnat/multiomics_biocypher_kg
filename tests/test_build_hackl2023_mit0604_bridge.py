"""Position-based author-id bridge for Hackl 2023 MIT0604 (build_hackl2023_mit0604_id_translation)."""
import importlib.util
from pathlib import Path

import pytest

BUILDER = Path(__file__).resolve().parent.parent / "scripts/build_modified_csv/build_hackl2023_mit0604_id_translation.py"


def _load():
    spec = importlib.util.spec_from_file_location("build_hackl2023_mit0604_id_translation", BUILDER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


mod = _load()

GENES = {
    "G_PLUS": {"start": 100, "end": 400, "strand": "+"},
    "G_MINUS": {"start": 1000, "end": 1300, "strand": "-"},
    "G_EXACT": {"start": 2000, "end": 2300, "strand": "+"},
    # two genes ending at one stop: ambiguous
    "G_AMB1": {"start": 3000, "end": 3600, "strand": "+"},
    "G_AMB2": {"start": 3300, "end": 3600, "strand": "+"},
}


def test_exact_and_stop_codon_rules():
    author = {
        "A_EXACT": (2000, 2300, ""),
        "A_PLUS_START_SHIFT": (160, 400, ""),  # same + strand stop, different start
        "A_MINUS_START_SHIFT": (1000, 1240, ""),  # - strand: stop is the low coordinate
        "A_NOWHERE": (5000, 5300, ""),
        "A_AMBIG": (3150, 3600, ""),
    }
    bridge, unmapped = mod.build_bridge(author, GENES)
    assert bridge == {
        "A_EXACT": "G_EXACT",
        "A_PLUS_START_SHIFT": "G_PLUS",
        "A_MINUS_START_SHIFT": "G_MINUS",
    }
    assert unmapped == {"A_NOWHERE": "no_gene_at_position", "A_AMBIG": "ambiguous_stop"}


def test_wrong_strand_end_does_not_match():
    # A - strand gene's stop is its start; sharing only its end is not the same stop codon.
    bridge, unmapped = mod.build_bridge({"A": (1100, 1300, "")}, GENES)
    assert bridge == {} and unmapped == {"A": "no_gene_at_position"}


def test_bridge_must_be_one_to_one():
    author = {"A1": (100, 400, ""), "A2": (200, 400, "")}
    with pytest.raises(SystemExit):
        mod.build_bridge(author, GENES)


def test_committed_bridge_places_lexA_on_lexA():
    csv_path = BUILDER.parent.parent.parent / "data/Prochlorococcus/papers_and_supp/Hackl 2023/mit0604_id_translation.csv"
    rows = dict(line.strip().split(",") for line in csv_path.read_text().splitlines()[1:])
    assert rows["MIT0604_01574"] == "EW14_1561"  # authors' lexA -> KG lexA (not EW14_1574, thiS)
    assert len(set(rows.values())) == len(rows)
