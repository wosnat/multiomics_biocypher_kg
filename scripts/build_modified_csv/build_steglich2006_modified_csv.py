"""Steglich 2006 Supplementary Table 1 -> `supp table s1_modified.csv`, read from the PDF.

The paper's legend: "Significant expression ratios (>=2-fold and FDR <= 0.05) are given in
blue bold numbers." `supp table s1.csv` (hand-made before 2026-12-02) was not this table: its
`*` marked every |ratio| >= 2 (the FDR condition never applied), about 40 genes from PMM1360 on
differed from the PDF, and 6 shared genes had different values. This builder reads
`suppltable1.pdf` with pdfplumber and appends `*` to every value printed in a bold font, so the
paperconfig's asterisk convention (`asterisk_levels: {1: 0.05}`) carries the paper's own call.

Columns: gene ID, Description, Functional group, HL/dark, WL/dark, BL/dark, RL/dark, GL/dark,
DCMU/WL (signed linear ratios, as printed). Description / Functional group are not used by the
KG; they come from the old CSV where the gene is there, else from the first line of the PDF row.

Run: uv run python scripts/build_modified_csv/build_steglich2006_modified_csv.py
"""
from __future__ import annotations

import collections
import csv
import re
import subprocess
from pathlib import Path

import pdfplumber

PAPER = Path("data/Prochlorococcus/papers_and_supp/steglich 2006")
PDF = PAPER / "suppltable1.pdf"
OLD_CSV = PAPER / "supp table s1.csv"
OUT = PAPER / "supp table s1_modified.csv"
COLS = ["HL/dark", "WL/dark", "BL/dark", "RL/dark", "GL/dark", "DCMU/WL"]
NUM = re.compile(r"-?\d+\.\d")
GENE = re.compile(r"PMM\d{4}")
# Counts of bold (significant) ratios per column, from the PDF; a guard against layout drift.
EXPECTED_BOLD = {"HL/dark": 159, "WL/dark": 73, "BL/dark": 102, "RL/dark": 9,
                 "GL/dark": 1, "DCMU/WL": 4}
EXPECTED_ROWS = 198


def pdf_values() -> list[tuple[str, dict[str, str]]]:
    """[(gene, {column: value with '*' when bold})] in table order."""
    rows: list[tuple[str, dict[str, str]]] = []
    xs: dict[str, float] = {}
    with pdfplumber.open(PDF) as pdf:
        for page in pdf.pages:
            words = page.extract_words(extra_attrs=["fontname"])
            header = {w["text"]: w for w in words if w["text"] in COLS}
            if header:
                xs = {c: (w["x0"] + w["x1"]) / 2 for c, w in header.items()}
            if len(xs) != len(COLS):
                continue
            genes = sorted((w for w in words if GENE.fullmatch(w["text"]) and w["x0"] < 150),
                           key=lambda w: w["top"])
            nums = [w for w in words
                    if NUM.fullmatch(w["text"]) and w["x0"] > xs["HL/dark"] - 40]
            lines = collections.defaultdict(list)
            for n in nums:
                lines[round(n["top"])].append(n)
            merged: list[list] = []
            for top in sorted(lines):
                if merged and top - merged[-1][0] < 3:
                    merged[-1][1].extend(lines[top])
                else:
                    merged.append([top, list(lines[top])])
            if len(merged) != len(genes):
                raise SystemExit(f"page {page.page_number}: {len(genes)} genes, "
                                 f"{len(merged)} value lines")
            for gene, (_, ns) in zip(genes, merged):
                vals: dict[str, str] = {}
                for n in ns:
                    col = min(xs, key=lambda c: abs(xs[c] - (n["x0"] + n["x1"]) / 2))
                    vals[col] = n["text"] + ("*" if "Bold" in n["fontname"] else "")
                if set(vals) != set(COLS):
                    raise SystemExit(f"{gene['text']}: columns {sorted(vals)}")
                rows.append((gene["text"], vals))
    return rows


def pdf_text() -> dict[str, tuple[str, str]]:
    """gene -> (description, functional group) from the first layout line of its row."""
    text = subprocess.run(["pdftotext", "-layout", str(PDF), "-"], capture_output=True,
                          text=True, check=True).stdout
    out = {}
    for line in text.splitlines():
        m = re.match(r"\s*(PMM\d{4})\s+(.*?)\s+(\d{1,2}\.\s+[A-Z].*?)(?:\s{2,}|$)", line)
        if m:
            out[m.group(1)] = (m.group(2).strip(), m.group(3).strip())
    return out


def main() -> None:
    rows = pdf_values()
    if len(rows) != EXPECTED_ROWS:
        raise SystemExit(f"{len(rows)} rows, expected {EXPECTED_ROWS}")
    bold = collections.Counter(c for _, v in rows for c, x in v.items() if x.endswith("*"))
    if dict(bold) != EXPECTED_BOLD:
        raise SystemExit(f"bold counts {dict(bold)} != {EXPECTED_BOLD}")
    old = {r["gene ID"].strip(): r for r in csv.DictReader(open(OLD_CSV, encoding="utf-8-sig"))}
    text = pdf_text()
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene ID", "Description", "Functional group", *COLS])
        for gene, vals in rows:
            desc, group = ((old[gene]["Description"], old[gene]["Functional group"])
                           if gene in old else text.get(gene, ("", "")))
            w.writerow([gene, desc, group, *(vals[c] for c in COLS)])
    print(f"wrote {OUT}: {len(rows)} genes, bold per column {dict(bold)}")


if __name__ == "__main__":
    main()
