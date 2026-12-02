# Asterisk-marked DE tables: marks instead of stand-in p-values

Date: 2026-12-02. Branch `feat/asterisk-significance-marks`.

## What changed

Eight papers publish their differential-expression tables with a significance
mark (`*`, `**`, `***`) next to each fold change and no p-values: Biller 2016,
Biller 2018, Coe 2024, Fang 2019, Lindell 2007, Steglich 2006, Thompson 2011,
Tolonen 2006. Until this change the KG stored a stand-in `adjusted_p_value` on
their edges: the analysis threshold on genes the paper called significant and
1.0 on every other gene, including genes the paper marked with a weaker band.

Now, on the 23 experiments of those papers:

- `adjusted_p_value` is absent (93,015 edges).
- `significance_mark` (int) holds the number of asterisks the table printed,
  0 = unmarked. Present on every edge of these experiments, absent everywhere
  else, so 0 and "not an asterisk table" stay distinct.
- `adjusted_p_value_below` (float) holds the q bound the mark certifies, from
  the legend of the paper, declared per analysis as `asterisk_levels`
  (`{mark count: bound}`). Absent on unmarked genes. An inequality, not a
  p-value.
- `Experiment.fold_change_provenance` gains
  `adjusted_p_value_is_significance_mark`, on exactly these 23 experiments.
  `data_notes` says what each mark means in that paper.
- `significant` / `expression_status` are unchanged on every edge: the call
  is still the paper's DE criterion (`asterisk_min_level`).
- `rank_by_effect`, `rank_up`, `rank_down` break |log2FC| ties on
  `adjusted_p_value`, else `adjusted_p_value_below`, else locus tag.

## The legends

| Paper | Marks | Bound per mark | Paper's DE call |
|---|---|---|---|
| Biller 2016 | `*` | adjusted p < 0.1 | `*` |
| Biller 2018 | `***` (only mark) | corrected p < 0.1 | `***` |
| Coe 2024 | `***` (only mark) | BH-adjusted p < 0.01 | `***` |
| Fang 2019 | `*` | adjusted p < 0.1 (and \|log2FC\| > 1) | `*` |
| Steglich 2006 | `*` | FDR <= 0.05 (and >= 2-fold) | `*` |
| Lindell 2007 | `*` / `**` / `***` | q < 0.05 / 0.01 / 0.001 | any mark |
| Thompson 2011 | `*` / `**` | both q < 0.01; `**` also \|log2FC\| > 1 | `**` |
| Tolonen 2006 | `*` / `**` | 0.01 < q < 0.05 / q < 0.01 | `**` |

`significance_mark` counts asterisks as printed, so compare it only within one
experiment: Biller 2018 and Coe 2024 print `***` as their only mark.

## Counts (dev build 2026-12-02, `4d813be3-dirty`)

- 93,015 edges over 23 experiments: 74,442 unmarked, 18,573 marked. Of the
  marked, 17,776 are significant and 797 carry a mark that is not the
  paper's DE call, so they stay not significant. The two cases differ:
  - Tolonen 2006 `*` (657 edges): 0.01 < q < 0.05, weaker evidence than `**`
    (q < 0.01).
  - Thompson 2011 `*` (140 edges): q < 0.01, the same statistics as `**`; they
    miss only the paper's fold-change cutoff (|log2FC| > 1). A q-based
    comparison counts them, an effect-size one does not.
- Total `Changes_expression_of` edges unchanged (358,949); no edge added or
  removed; `significant`, `expression_status`, `log2_fold_change` unchanged on
  every edge of the 23 experiments.
- Ranks: `rank_by_effect` changed on 16 edges (Thompson 2011 14, where `*`
  genes now rank ahead of unmarked genes at equal fold change; Lindell 2007 2),
  `rank_up` / `rank_down` on 2 (Lindell 2007, where a stricter mark now ranks
  first). Without the bound in the tie-break, 594 `rank_by_effect` values
  would have changed.

## Per experiment

| Experiment id | Edges | 0 (unmarked) | Marked: mark → bound, call |
|---|---:|---:|---|
| `10.1038/ismej.2011.49_iron_iron_starvation_med4_med4_microarray_light` | 336 | 119 | * → 0.01 not sig.: 118; ** → 0.01 sig.: 99 |
| `10.1038/ismej.2011.49_iron_iron_starvation_mit9313_mit9313_microarray` | 291 | 177 | * → 0.01 not sig.: 5; ** → 0.01 sig.: 109 |
| `10.1038/ismej.2011.49_iron_rescue_med4_microarray` | 112 | 6 | * → 0.01 not sig.: 8; ** → 0.01 sig.: 98 |
| `10.1038/ismej.2011.49_iron_rescue_mit9313_microarray` | 97 | 52 | * → 0.01 not sig.: 9; ** → 0.01 sig.: 36 |
| `10.1038/ismej.2016.82_coculture_alteromonas_macleodii_mit1002_natl2a_rnaseq` | 2,471 | 1,898 | * → 0.1 sig.: 573 |
| `10.1038/msb4100087_growth_medium_growth_on_cyanate_as_med4_microarray` | 1,696 | 1,653 | * → 0.05 not sig.: 24; ** → 0.01 sig.: 19 |
| `10.1038/msb4100087_growth_medium_growth_on_nitrite_as_mit9313_microarray` | 2,241 | 2,221 | * → 0.05 not sig.: 6; ** → 0.01 sig.: 14 |
| `10.1038/msb4100087_growth_medium_growth_on_urea_as_med4_microarray` | 1,696 | 1,664 | * → 0.05 not sig.: 13; ** → 0.01 sig.: 19 |
| `10.1038/msb4100087_growth_medium_growth_on_urea_as_mit9313_microarray` | 2,241 | 2,131 | * → 0.05 not sig.: 41; ** → 0.01 sig.: 69 |
| `10.1038/msb4100087_nitrogen_nitrogen_deprivation_med4_med4_microarray` | 10,176 | 9,308 | * → 0.05 not sig.: 249; ** → 0.01 sig.: 619 |
| `10.1038/msb4100087_nitrogen_nitrogen_deprivation_mit9313_mit9313_microarray` | 13,446 | 12,537 | * → 0.05 not sig.: 324; ** → 0.01 sig.: 585 |
| `10.1038/nature06130_viral_phage_infected_med4_microarray` | 360 | 243 | * → 0.05 sig.: 39; ** → 0.01 sig.: 35; *** → 0.001 sig.: 43 |
| `10.1093/ismeco/ycae131_darkness_darktolerant_coculture_under_1311_mit1002_rnaseq` | 26,992 | 26,344 | *** → 0.01 sig.: 648 |
| `10.1093/ismeco/ycae131_darkness_darktolerant_coculture_under_1311_natl2a_rnaseq` | 14,105 | 5,997 | *** → 0.01 sig.: 8,108 |
| `10.1111/1462-2920.14513_viral_viral_dom_vdom_addition_mit9313_rnaseq` | 3,843 | 3,010 | * → 0.1 sig.: 833 |
| `10.1128/JB.01097-06_light_stress_blue_light_13_umol_med4_microarray` | 198 | 94 | * → 0.05 sig.: 104 |
| `10.1128/JB.01097-06_light_stress_dcmu_white_light_13_med4_microarray` | 198 | 189 | * → 0.05 sig.: 9 |
| `10.1128/JB.01097-06_light_stress_green_light_13_umol_med4_microarray` | 198 | 196 | * → 0.05 sig.: 2 |
| `10.1128/JB.01097-06_light_stress_high_white_light_55_med4_microarray` | 198 | 24 | * → 0.05 sig.: 174 |
| `10.1128/JB.01097-06_light_stress_red_light_13_umol_med4_microarray` | 198 | 173 | * → 0.05 sig.: 25 |
| `10.1128/JB.01097-06_light_stress_white_light_13_umol_med4_microarray` | 198 | 126 | * → 0.05 sig.: 72 |
| `10.1128/mSystems.00040-18_darkness_extended_darkness_natl2a_rnaseq_axenic` | 5,862 | 2,619 | *** → 0.1 sig.: 3,243 |
| `10.1128/mSystems.00040-18_darkness_extended_darkness_natl2a_rnaseq_coculture` | 5,862 | 3,661 | *** → 0.1 sig.: 2,201 |
