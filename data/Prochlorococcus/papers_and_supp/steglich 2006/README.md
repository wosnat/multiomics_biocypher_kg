# Steglich 2006

**Citation:** Steglich C, Futschik M, Rector T, Steen R, Chisholm SW. "Genome-Wide Analysis of Light Sensing in *Prochlorococcus*." *Journal of Bacteriology* 188(22), 7796–7806 (2006).
**DOI:** 10.1128/JB.01097-06
**Organism(s):** *Prochlorococcus* MED4 (axenic)
**Topic:** Affymetrix microarray screen of MED4 responses to 45-min exposure (after 5 h dark adaptation) to six light conditions — high white (55 µE), white/blue/red/green at 13 µE, and DCMU + white light — versus a darkness control. Asks which genes are responsive to light quality vs intensity vs PSII electron flow.

## Available data inventory

| File | Type | Content | KG status | Recommended action |
|------|------|---------|-----------|--------------------|
| `steglich-et-al-2006-genome-wide-analysis-of-light-sensing-in-prochlorococcus.pdf` | PDF | Main paper | reference | — |
| `suppltable1.pdf` | PDF | The published Table S1: 198 genes, significant ratios in blue bold | source | Read by `build_steglich2006_modified_csv.py` (bold -> `*`). |
| `supp table legend.txt` | text | Legend for Table S1 | reference | — |
| `supp table s1.csv` | CSV | Hand-made before 2026-12-02; **not the published table**: its `*` marks every \|ratio\| >= 2 (FDR never applied), ~40 genes differ from the PDF, 6 values differ | superseded | Not read; kept for history. |
| `supp table s1_modified.csv` | CSV | Table S1 rebuilt from `suppltable1.pdf`: signed linear ratios HL/dark … DCMU/WL, `*` = the paper's bold (>=2-fold and FDR <= 0.05) | in | Read by the paperconfig. |
| `supp table s1_resolved.csv` | CSV | Auto-generated resolution output | — | — (auto-generated; skip) |
| `supp table s1_resolved_report.txt` | text | Resolution report | — | — (auto-generated; skip) |
| `paperconfig.yaml` | YAML | Current integration config | reference | — |
| `paperconfig_orig.yaml` | YAML | Superseded draft | — | — (skip / historical) |

## Classification

**Bucket D — defer / nothing to do (fully integrated)**

All six light-condition DE analyses are wired up as `csv` entries on a single Table S1 with `pvalue_asterisk_in_logfc: true`. There is no machine-readable hierarchical-cluster table to add (Figure 3 grouping is PDF-only); the only outstanding optional task is verifying the asterisk classifier behaves correctly. No new data to integrate, no metabolites involved, no new strain. Strain coverage: MED4 is in the KG.

## Current paperconfig summary

- Experiments defined: 6 (one per light condition: high white, white-13, blue-13, red-13, green-13, DCMU+white-13), all MED4 MICROARRAY.
- Statistical analyses (DE edges): 6 — one per experiment, each reading a different log2FC column from the same Table S1 CSV. `pvalue_asterisk_in_logfc: true` throughout (significance encoded as `*`/`**`/`***` on the fold-change value).
- Supplementary materials entry types: 1× `csv` (wide table powering 6 analyses).
- Organisms covered: *Prochlorococcus* MED4.
- Table scope: `filtered_subset` — genes significant in at least one of the six contrasts; all contrasts reported per row.
- Non-DE evidence: none.
- ID resolution: `gene ID` column → `old_locus_tag` (PMM#### style); direct MED4 mapping.

## Recommended actions

1. **No action** on DE — six-condition integration is a clean factorial fit to the asterisk-encoded data.
2. **Consider** — the paper's hierarchical clustering (grouping light responses) produces a qualitative grouping (e.g. "HL-and-BL-responsive", "DCMU-specific") that could be encoded as a `derived_metrics_table` (categorical, small vocabulary) if the clustering table is recoverable from the paper's supplementary figure. Currently PDF-only.
3. **Skip** — `suppltable1.pdf` is a format duplicate of the csv.
4. **Verify** — with `pvalue_asterisk_in_logfc: true` and `logfc_threshold: 1.0`, confirm that genes below both asterisk threshold and fold threshold are classified `not_significant` not dropped.

## Notes

- Gene IDs: MED4 `PMM####` as `old_locus_tag`. Native tier-1 lookup.
- No continuous adjusted_p_value is available — significance comes from asterisk count. `expression_status` will effectively be `significant_*` when any asterisk is present AND |log2FC| ≥ 1.0.
- All six conditions share a single CSV because the paper reported the full matrix on genes significant anywhere; this is the correct `csv` structure (one row → many analyses).
