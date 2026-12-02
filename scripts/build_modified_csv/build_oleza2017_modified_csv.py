"""Oleza 2017 Tables S5A and S7 -> `_modified.csv` with full-precision fold change and p / q.

The published xlsx store fold change and p / q at full precision but format them to 2 decimals
(`0.00`, fold change `0.0` in S7), and the CSVs were exported as displayed. A rounded q of 0.05
then passes the KG's `<= 0.05` although the true value is above it: S7 called 295 proteins
significant where the paper's "Significant" column (= q < 0.05 at full precision) has 263, and
S5A 231 where the full-precision p gives 216.

This builder keeps each CSV as is (its 3 preamble lines too, so `skip_rows: 3` still applies)
and replaces only those columns with the xlsx values, after checking row by row that the ID
matches and that the CSV value is the xlsx value rounded.

Run: uv run python scripts/build_modified_csv/build_oleza2017_modified_csv.py
"""
from __future__ import annotations

import csv
import io
import warnings
from pathlib import Path

import pandas as pd

PAPER = Path("data/Synechococcus/papers_and_supp/Oleza 2017")
SKIP = 3  # preamble lines above the header in both CSVs and sheets

TABLES = [
    {   # Table S7, R. pomeroyi DSS-3 long-term coculture
        "csv": "table s7 41564_2017_BFnmicrobiol2017100_MOESM8_ESM.csv",
        "xlsx": "41564_2017_BFnmicrobiol2017100_MOESM8_ESM.xlsx", "sheet": "Table S7",
        "id": "Annotation reference",
        "cols": ["Fold change", "q-value (Student's T-test; Perseus) "],
    },
    {   # Table S5A, Synechococcus WH7803 late coculture
        "csv": "table s5a 41564_2017_BFnmicrobiol2017100_MOESM6_ESM.csv",
        "xlsx": "41564_2017_BFnmicrobiol2017100_MOESM6_ESM.xlsx", "sheet": "Synechococcus",
        "id": "Other reference",
        "cols": ["Fold change Axenic vs Co-culture", "Anova (p)"],
    },
]


def _num(v) -> float | None:
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return None if pd.isna(f) else f


def build(t: dict) -> None:
    src = PAPER / t["csv"]
    lines = src.read_text(encoding="utf-8-sig").splitlines(keepends=True)
    preamble, body = lines[:SKIP], "".join(lines[SKIP:])
    rows = list(csv.reader(io.StringIO(body)))
    header, data = rows[0], rows[1:]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        xl = pd.read_excel(PAPER / t["xlsx"], sheet_name=t["sheet"], skiprows=SKIP, dtype=object)
    if len(xl) != len(data):
        raise SystemExit(f"{src.name}: {len(data)} CSV rows vs {len(xl)} sheet rows")
    id_i = header.index(t["id"])
    changed = 0
    for col in t["cols"]:
        ci = header.index(col)
        for r, (row, full) in enumerate(zip(data, xl[col])):
            if str(row[id_i]).strip() != str(xl[t["id"]].iloc[r]).strip() and not (
                    row[id_i].strip() == "" and pd.isna(xl[t["id"]].iloc[r])):
                raise SystemExit(f"{src.name} row {r}: id {row[id_i]!r} != {xl[t['id']].iloc[r]!r}")
            shown, value = _num(row[ci]), _num(full)
            if shown is None and value is None:
                continue
            if shown is None or value is None:
                raise SystemExit(f"{src.name} row {r} {col!r}: {row[ci]!r} vs {full!r}")
            decimals = len(row[ci].split(".")[1]) if "." in row[ci] else 0
            if abs(value - shown) > 10 ** -decimals / 2 + 1e-9:  # Excel rounds half up
                raise SystemExit(f"{src.name} row {r} {col!r}: {row[ci]} is not {value} rounded")
            new = repr(value)
            changed += new != row[ci]
            row[ci] = new
    out = src.with_name(src.stem + "_modified.csv")
    buf = io.StringIO()
    csv.writer(buf, lineterminator="\n").writerows([header, *data])
    out.write_text("".join(preamble) + buf.getvalue(), encoding="utf-8")
    print(f"wrote {out.name}: {len(data)} rows, {changed} cells restored to full precision")


def main() -> None:
    for t in TABLES:
        build(t)


if __name__ == "__main__":
    main()
