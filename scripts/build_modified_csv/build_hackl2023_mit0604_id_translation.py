#!/usr/bin/env python3
"""Generate the MIT0604 author-ID -> KG locus-tag bridge for Hackl 2023, by genome position.

The GSE171435 DESeq2 tables use the authors' own MIT0604 annotation ids
(``MIT0604_00001``). Their numbering is NOT Cyanorak's ``CK_Pro_MIT0604_*``
numbering: the two start together and drift apart along the genome (the
authors' lexA is ``MIT0604_01574``; Cyanorak's lexA is ``CK_Pro_MIT0604_01561``).
Until 2026-12-09 this script bridged by stripping the ``CK_Pro_`` prefix,
which put 1,888 of 1,964 placeable rows on a neighbouring gene.

The authors publish coordinates for every id in ``pro-deseq2.tsv``
(github.com/thackl/pro-tycheposons; same assembly as ours, NZ_CP007753.1).
Each author id is bridged to the KG gene that has

1. the same start and end, else
2. the same stop codon (KG ``+`` strand: same end; ``-`` strand: same start)
   when exactly one KG gene qualifies, else
3. a hand-checked entry in ``OVERRIDES`` (prfB, programmed frameshift).

Ids with no such gene are left out (unresolved is better than wrong).
The bridge must be one-to-one; the script fails otherwise.

Deterministic — no network. Re-run after a MIT0604 coordinate change.

Output: data/Prochlorococcus/papers_and_supp/Hackl 2023/mit0604_id_translation.csv
    columns: mit0604_id, locus_tag
"""
from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

PAPER = Path("data/Prochlorococcus/papers_and_supp/Hackl 2023")
AUTHOR_COORDS = PAPER / "pro-deseq2.tsv"
MERGED = Path("cache/data/Prochlorococcus/genomes/MIT0604/gene_annotations_merged.json")
OUT = PAPER / "mit0604_id_translation.csv"

# Genes the position rules cannot place, checked by hand.
OVERRIDES = {
    # prfB has a programmed +1 frameshift. Our annotation (EW14_0223, 199,873-199,947)
    # holds only the first frame; the authors' row (199,931-200,995) is the second frame.
    # Same gene: the intervals overlap and both are "peptide chain release factor 2".
    "MIT0604_00222": "EW14_0223",
}


def load_author_coords(path: Path) -> dict[str, tuple[int, int, str]]:
    """{author_id: (start, end, geneFunction)} — one entry per id (rows repeat per contrast)."""
    coords: dict[str, tuple[int, int, str]] = {}
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = (int(row["start"]), int(row["end"]), row["geneFunction"])
            prev = coords.setdefault(row["gene"], key)
            if prev[:2] != key[:2]:
                sys.exit(f"{row['gene']}: two coordinate sets in {path}")
    return coords


def build_bridge(
    author: dict[str, tuple[int, int, str]], genes: dict[str, dict]
) -> tuple[dict[str, str], dict[str, str]]:
    """Return ({author_id: locus_tag}, {author_id: reason unmapped})."""
    exact: dict[tuple[int, int], list[str]] = defaultdict(list)
    stop: dict[tuple[str, int], list[str]] = defaultdict(list)
    for lt, g in genes.items():
        s, e, strand = g.get("start"), g.get("end"), g.get("strand")
        if s is None or e is None or strand not in ("+", "-"):
            continue
        s, e = int(s), int(e)
        exact[(s, e)].append(lt)
        stop[("+", e) if strand == "+" else ("-", s)].append(lt)

    bridge: dict[str, str] = {}
    unmapped: dict[str, str] = {}
    for aid, (s, e, _fn) in sorted(author.items()):
        if aid in OVERRIDES:
            bridge[aid] = OVERRIDES[aid]
            continue
        hit = exact.get((s, e), [])
        if len(hit) == 1:
            bridge[aid] = hit[0]
            continue
        cands = set(stop.get(("+", e), [])) | set(stop.get(("-", s), []))
        if len(cands) == 1:
            bridge[aid] = cands.pop()
        else:
            unmapped[aid] = "no_gene_at_position" if not cands else "ambiguous_stop"

    claimed: dict[str, list[str]] = defaultdict(list)
    for aid, lt in bridge.items():
        claimed[lt].append(aid)
    dup = {lt: aids for lt, aids in claimed.items() if len(aids) > 1}
    if dup:
        sys.exit(f"bridge is not one-to-one: {dup}")
    return bridge, unmapped


def main() -> None:
    author = load_author_coords(AUTHOR_COORDS)
    genes = json.load(MERGED.open())
    bridge, unmapped = build_bridge(author, genes)

    with OUT.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mit0604_id", "locus_tag"])
        w.writerows(sorted(bridge.items()))

    print(f"{len(author)} author ids: {len(bridge)} bridged, {len(unmapped)} unmapped -> {OUT}")
    for aid, why in sorted(unmapped.items()):
        print(f"  unmapped {aid} ({why}): {author[aid][2][:60]}")


if __name__ == "__main__":
    main()
