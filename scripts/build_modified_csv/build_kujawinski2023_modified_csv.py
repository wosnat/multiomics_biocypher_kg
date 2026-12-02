"""Kujawinski 2023: keep metabolite values the paper says are not quantifiable out of the KG.

1. `ChisholmPro_cellSpecific_KEGGexport.2017.07.31_v1_modified.csv` — Methods: "We report all
   detected metabolites but only concentrations for those with extraction efficiencies >1%";
   Fig. 1 marks them with the yen sign ("cannot be reliably quantified"). The export still holds
   extracellular values on rows with `extEff` < 1 (16 nonzero cells over 8 metabolites, several
   with extEff 0, i.e. never efficiency-corrected). Every `*_extracellular_*` cell on those rows
   becomes `not_quantifiable`, which the extracellular entries list under `missing_values`, so
   no edge is emitted (an empty cell would read as 0 = not detected). Intracellular columns and
   all other rows are copied unchanged; detection stays recorded by the Table S2 flags.

2. `table s2_intracellular_modified.csv` — Table S2 without the rows whose intracellular cell is
   "not available" (oxidized glutathione: "Intracellular concentrations of oxidized glutathione
   are not available due to interference by an unknown compound"). The flag reader would read it
   as not detected. Used only by the intracellular flag entry; the extracellular entry keeps the
   original table.

Run: uv run python scripts/build_modified_csv/build_kujawinski2023_modified_csv.py
"""
from __future__ import annotations

import csv
from pathlib import Path

PAPER = Path("data/Prochlorococcus/papers_and_supp/Kujawinski 2023")
EXPORT = PAPER / "ChisholmPro_cellSpecific_KEGGexport.2017.07.31_v1.csv"
TABLE_S2 = PAPER / "table s2.csv"
TOKEN = "not_quantifiable"
MIN_EFF = 1.0  # percent


def _read(path: Path) -> tuple[list[str], list[dict]]:
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        return list(reader.fieldnames), list(reader)


def _write(path: Path, fields: list[str], rows: list[dict]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def build_export() -> None:
    fields, rows = _read(EXPORT)
    ext = [c for c in fields if "_extracellular_" in c]
    n_rows = n_nonzero = 0
    for row in rows:
        if float(row["extEff"]) < MIN_EFF:
            n_rows += 1
            for c in ext:
                n_nonzero += row[c].strip() not in ("", "0") and float(row[c]) != 0
                row[c] = TOKEN
    out = EXPORT.with_name(EXPORT.stem + "_modified.csv")
    _write(out, fields, rows)
    print(f"wrote {out.name}: {n_rows} rows below {MIN_EFF}% extraction efficiency, "
          f"{n_nonzero} nonzero extracellular values withheld")


def build_s2() -> None:
    fields, rows = _read(TABLE_S2)
    kept = [r for r in rows if r["intracellular"].strip().lower() != "not available"]
    dropped = [r["metabolite"] for r in rows if r not in kept]
    if dropped != ["glutathione oxidized"]:
        raise SystemExit(f"unexpected 'not available' rows: {dropped}")
    out = TABLE_S2.with_name("table s2_intracellular_modified.csv")
    _write(out, fields, kept)
    print(f"wrote {out.name}: dropped {dropped}")


if __name__ == "__main__":
    build_export()
    build_s2()
