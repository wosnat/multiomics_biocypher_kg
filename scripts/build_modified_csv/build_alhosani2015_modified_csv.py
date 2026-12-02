"""Al-Hosani 2015 Table 3 (DESeq) -> `de_genes_salt_acclimated_vs_sea_water_modified.csv` with finite fold changes.

DESeq reported log2 fold change +Inf / -Inf for genes with no reads in one arm. In the published
xlsx, Excel turned "-Inf" into `#NAME?` (10 genes, baseMeanB = 0) and kept "Inf" (7 genes,
baseMeanA = 0). The KG drops a non-numeric or non-finite fold change, so these 17 genes had no
edge, including two in the paper's 627-gene DE set (A9601_03971, A9601_15911, p 0.0016 / 0.0002).
The paper's own Table 4 lists those genes with log2 fold -10, so this builder writes the same
convention: -10 for -Inf, +10 for +Inf. Every other cell is copied unchanged.

Run: uv run python scripts/build_modified_csv/build_alhosani2015_modified_csv.py
"""
from __future__ import annotations

import csv
from pathlib import Path

SRC = Path("data/Prochlorococcus/papers_and_supp/Al-Hosani 2015/"
           "de_genes_salt_acclimated_vs_sea_water.csv")
OUT = SRC.with_name(SRC.stem + "_modified.csv")
CAP = 10.0  # the paper's Table 4 stand-in for an infinite log2 fold change


def main() -> None:
    with open(SRC, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        fields, rows = reader.fieldnames, list(reader)
    changed = {"-Inf": 0, "+Inf": 0}
    for row in rows:
        v = row["log2FoldChange"].strip()
        if v in ("#NAME?", "-Inf"):
            if float(row["baseMeanB"]) != 0:
                raise SystemExit(f"{row['Gene id']}: -Inf with baseMeanB {row['baseMeanB']}")
            row["log2FoldChange"] = str(-CAP)
            changed["-Inf"] += 1
        elif v in ("Inf", "+Inf"):
            if float(row["baseMeanA"]) != 0:
                raise SystemExit(f"{row['Gene id']}: +Inf with baseMeanA {row['baseMeanA']}")
            row["log2FoldChange"] = str(CAP)
            changed["+Inf"] += 1
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT}: {changed}")


if __name__ == "__main__":
    main()
