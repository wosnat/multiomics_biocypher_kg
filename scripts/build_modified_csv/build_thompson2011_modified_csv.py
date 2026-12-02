"""Thompson 2011 Supplementary Table 2 (MIT9313) -> `supp table 2_modified.csv` with a lost mark restored.

`supp table 2.csv` was extracted from `41396_2011_bfismej201149_moesm55_esm.pdf` by the paper
folder's `extract_tables_from_pdf.py`, which turns red bold values into `**` and bold into `*`.
Its majority-of-characters test missed one cell: P9313_13381 at 16 h is printed 1.54 in
TimesNewRomanPS-BoldMT, red (PDF page 3), i.e. `**`, but the CSV has plain 1.54. Every other cell
of both tables matches the PDF (checked 2026-12-02).

Run: uv run python scripts/build_modified_csv/build_thompson2011_modified_csv.py
"""
from __future__ import annotations

import csv
from pathlib import Path

SRC = Path("data/Prochlorococcus/papers_and_supp/thompson 2011/supp table 2.csv")
OUT = SRC.with_name("supp table 2_modified.csv")
# (gene, column): (value in the CSV, value as printed in the PDF)
CORRECTIONS = {("P9313_13381", "16"): ("1.54", "1.54**")}


def main() -> None:
    with open(SRC, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        fields, rows = reader.fieldnames, list(reader)
    done = set()
    for row in rows:
        for (gene, col), (old, new) in CORRECTIONS.items():
            if row["Gene"].strip() == gene:
                if row[col].strip() != old:
                    raise SystemExit(f"{gene} {col}: expected {old!r}, found {row[col]!r}")
                row[col] = new
                done.add((gene, col))
    if done != set(CORRECTIONS):
        raise SystemExit(f"not applied: {set(CORRECTIONS) - done}")
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT}: {len(rows)} rows, {len(done)} cell(s) corrected")


if __name__ == "__main__":
    main()
