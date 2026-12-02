"""Martiny 2006 Table 2 (MIT9313) -> `01301table_2_modified.csv` without PMT0508 and the footer.

Footnote 1 of the table, on PMT0508 (pstS1): "signal is likely due to cross-hybridization with
PMT0993 probes. Using qPCR with specific primers, we do not see upregulation of PMT0508." The
main text agrees (pstS1 "was unresponsive to P starvation"), so the array row, which reads
significantly up at 12 h and 24 h, is dropped. The footer rows ("notes", "1", "2") are dropped
too; they are not genes. The first line (a title above the header, `skip_rows: 1`) is kept.

Run: uv run python scripts/build_modified_csv/build_martiny2006_modified_csv.py
"""
from __future__ import annotations

from pathlib import Path

SRC = Path("data/Prochlorococcus/papers_and_supp/martiny 2006/01301table_2.csv")
OUT = SRC.with_name("01301table_2_modified.csv")
DROP_GENES = {"PMT0508"}   # footnote 1: cross-hybridization artefact, qPCR shows no response


def main() -> None:
    lines = SRC.read_text(encoding="utf-8-sig").splitlines(keepends=True)
    kept, dropped = [], []
    in_footer = False
    for i, line in enumerate(lines):
        first = line.split(",", 1)[0].strip().strip('"')
        if i >= 2 and first == "notes":
            in_footer = True
        if in_footer or first in DROP_GENES:
            dropped.append(first)
            continue
        kept.append(line)
    if "PMT0508" not in dropped:
        raise SystemExit("PMT0508 row not found")
    OUT.write_text("".join(kept), encoding="utf-8")
    print(f"wrote {OUT}: dropped {dropped}")


if __name__ == "__main__":
    main()
