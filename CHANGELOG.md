# Changelog

All notable changes to the multi-omics knowledge graph are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
Versions use the KG release scheme `X.Y.Z[-(alpha|beta|rc).N]` and are tagged
`kg-X.Y.Z…`.

**Process (accumulate-then-cut):** log notable changes under **[Unreleased]** as
they land. At release time, `/release-kg` *cuts* `[Unreleased]` into a dated
version section, stamps the same version onto `Schema_info.version`, and renders
the GitHub Release notes from that section. The changelog is the source of truth;
the GitHub Release is a rendering of one section. See `plans/alpha_release.md` §2.3.

**Authoring conventions for preflight subsections.** Each version section MAY
include two preflight-facing subsections that are extracted at build time and
stamped onto `Schema_info.release_highlights` / `Schema_info.release_breaking`.
MCP/explorer clients surface them when a user connects, so they answer two
preflight questions:

- `### Highlights` — "what can I now ask that I couldn't before?" One bullet
  per user-facing capability or data layer added in this release. Cap at ~5
  bullets. Plain prose, no internal jargon.
- `### Breaking` — "did anything change meaning under me?" One bullet per
  silently-changed semantics (redefinitions, repurposed fields, default flips).
  Errors/removals are also fine here. Keep it to roughly 8–10 one-line bullets
  (under ~2 KB): it is returned to every client session. Put counts, removed-property
  lists and file pointers in a following `### Breaking (details)` subsection, which
  is not extracted. **Omit the subsection entirely when there
  are no breaking items** — do not leave an empty `### Breaking` heading
  (renders as a blank bullet on the client).

Both are extracted verbatim (markdown). The rest of the version section
(`### Added` / `### Changed` / `### Fixed`) is unchanged in role.

**Authoring convention for data changes.** The graph's *content* is part of the
release, not just its code, so each version section MAY include a `### Data`
subsection — placed after `### Breaking` and before `### Added` — logging every
publication or dataset added, re-wired, superseded, or corrected. One bullet per
paper/dataset, naming: the paper key as it appears under
`data/Prochlorococcus/papers_and_supp/` (+ DOI for new papers), the organism(s)
and omics type, what the experiments actually compare, and the scale (number of
experiments / analyses / metrics, or edge counts if measured). A correction to an
existing paper says what the KG asserted before and what it asserts now, because
that changes query results. Strain additions belong here too — in `### Data`
regardless of whether code landed with them, with the code side logged separately
under `### Added` / `### Changed`. Unlike `### Highlights` / `### Breaking`, `### Data` is **not**
extracted onto `Schema_info` — omit the heading entirely when a release adds no
data. `/paperconfig`, `/add-a-strain` and `/integrate-a-tool` each end by writing
here, and `/release-kg` preflight warns when paperconfigs changed since the last
tag with nothing logged.

## [Unreleased]

### Highlights

- You can now ask which strains have a complete route for a function such as assimilatory
  nitrate reduction, not just how many of a pathway map's KOs they carry. Every KEGG module is
  scored per genome as complete, one or two steps short, or partial, with the missing steps
  named. Modules also work as an ontology for browsing and enrichment.
- Organisms now say how complete their genome assembly is: NCBI assembly level (complete genome,
  chromosome, scaffold or contig), RefSeq status and CheckM completeness and contamination. A gene
  missing from a closed genome is far more likely to be truly absent than one missing from a
  draft, and you can now tell which case you are in, or limit a comparison to complete genomes.

### Breaking

- Cyanophages are named. The generic `Phage` organism (`ncbitaxon:10239`) is retired; each phage
  experiment now points at its own phage (P-SSP7, P-HM2, P-SSM2, S-RSM4, S-SBP1, syn9), so
  `Experiment.coculture_partner`, `Publication.organisms` and `Tests_coculture_with` targets
  read e.g. `Prochlorococcus phage P-SSP7` instead of `Phage`. Filter phages by
  `o.lineage STARTS WITH 'Viruses'`.

- A gene annotated with an EC number Expasy later split across several numbers now carries
  the successors' common parent class instead of every successor: `1.11.1.15` peroxiredoxin
  (501 genes) -> `1.11.1.-`, not all six peroxiredoxin types `1.11.1.24`-`29`; the
  `2.3.1.266`/`2.3.1.267` fan-out (407 genes) -> `2.3.1.-`. The old number does not say which
  successor a gene is. 803 genes change EC sets; a split with no class in common is dropped
  (13 of the 101 split entries).

- `ClusteringAnalysis.total_gene_count` now counts the distinct genes loaded into the analysis's
  clusters (post-import, from `Gene_in_gene_cluster` edges), not the clustered rows of the source
  CSV. Rows that resolve to no Gene node no longer count, so it is lower on 12 of 26 analyses —
  Zinser 2009 diel clusters 1,756 → 1,697 (59 RNA probes and an intergenic region), Steglich
  2010 decay clusters 1,102 → 1,010, Alonso 2023 1,831 → 1,757 — and now agrees with the
  clusters' `member_count`.

### Data

- MED4 hli genes carry the paper numbering hli1–hli22, each number on one gene. The numbers come
  from the original MED4 annotation (Tolonen 2006 master gene table and BioCyc, which agree on
  every gene both list) through the new curated `config/gene_name_overrides.yaml`. Before this,
  twin copies that encode one identical protein each carried both numbers (PMM0816 and PMM1397
  both read hli8 and hli18), and Cyanorak named PMM1317 `hli6` when it is hli13. As a result,
  narrative "hli6" in Steglich 2006 and Thompson 2016 linked to PMM1317, and hli4, hli7, hli12,
  hli17 and hli18 did not resolve. PMM1317 `gene_name` is now `hli13`; 12 genes changed.
  Steglich 2006 gene mentions now resolve 51 of 51 (was 47), Thompson 2016 22 of 45 (was 20).
- Zinser 2009 diel clusters: the peak times from Table 1 are clock hours (h = 0 is midnight,
  4 h after the onset of dark; dawn 06:00, dusk 20:00). The cluster text called them "hours after
  onset of dark", 4 h off, and several day-part labels were wrong (cluster 13, 03:24, read
  "early morning"; cluster 9, 22:24, "late night"). All 16 periodic clusters now carry their
  Table 1 peak time; six of them had none. Cluster 1 named psbA, psbD and psaA as members, but
  per Table S1 psbA and psbD are in cluster 3 and psaA in cluster 4. Cluster 1 holds psbO,
  psbH, psaC, psaD and psaE. The Zinser experiment gets a `data_notes` line saying it has no DE
  table and is reached through its clusters.
- Weissberg 2025 MED4 coculture vs axenic RNA-seq: `control_timing` `matched` -> `mixed`. Day 11
  compares two exponential arms, but day 18 compares a nutrient-limited coculture with the axenic
  day-14 control, which was dying.
- Three pairs of experiments that shared one `name` now have distinct names: Hennon 2017 EZ55
  (coculture / axenic), Aharonovich 2016 MIT9313 (5x10^6 / 0.5x10^6 inoculum), Biller 2018
  NATL2A (axenic / coculture). Ids are unchanged.
- DE tables reviewed for a one-sided sign split (spock): Doron 2016 syn9 WH7803 / WH8102 /
  WH8109, Hennon 2017 axenic EZ55, Barreto 2022 axenic EZ55 pCO2. No caveat applies; each gets a
  `data_notes` line saying why. Doron's 97–99% negative host genes from 30 min are the host
  transcript decline the paper reports and confirms by qRT-PCR. The two EZ55 tables list only
  significant genes, and both papers report the response as mostly down.

- Publication "discusses" edges re-extracted for 59 of 60 papers with gpt-6.2-sol (was gpt-4.1 /
  gpt-5.4), and extracted for the first time for Alonso-Saez 2023 and Dominguez-Martin 2017.
  `Publication_discusses_gene` 2,145 -> 2,342 edges, `Publication_discusses_kegg_pathway`
  232 -> 514. The new extraction keeps to genes the prose names: genes printed only in a
  main-text table or figure are no longer linked (e.g. Tai 2009 Table 4, Koch 2019 Fig. 3), and
  group mentions ("Calvin cycle enzymes") no longer expand to every member. Ford 2021 keeps its
  previous extraction: the new one names most binding proteins by Cyanorak cluster id, which
  does not resolve to genes.

- Barreto 2022 (10.1038/s43705-022-00197-2, EZ55 RNA-seq): the three 800 ppm partner experiments
  (Tables S12–S14) were described as each partner's deviation from the mean coculture response at
  800 ppm. They are the partner x pCO2 interaction: how much more (or less) an EZ55 gene responds
  to elevated pCO2 with that partner than with the average partner. Recomputed from the authors'
  count object, S12–S14 match the script's contrasts 7–9 (r = 0.991–0.998), not the 800 ppm
  deviation (r = 0.50–0.77). Names, conditions and `treatment_type` (`[carbon, coculture]`)
  changed; the `table_may_be_a_different_comparison` caveat is cleared. Values unchanged.
- Aharonovich 2016 (10.1038/ismej.2016.70): temperature and light on all five experiments were
  24 C / 10 µE with no source; now the Methods culture conditions, 20 C / 27 µE. The Supplementary
  information (now in the paper directory) does not state experiment-specific values.
- Anjur-Dietrich 2026 (10.1038/s41467-026-77598-7): the planktonic vs biofilm MIT9301 experiment
  now has `treatment_type: [lifestyle]` (new value) instead of `growth_phase`; both arms were
  sampled in mid-exponential growth.
- Lin 2015 (P-limited, phage-infected NATL2A) and Thompson 2016 (dark vs light in P-HM2-infected
  MED4) now name their phage as a background partner (P-SSM2, P-HM2); `validate_paperconfig.py`
  now requires a named partner for a `viral` background, as it already did for `coculture`.

- Pandhal 2007 (10.1021/pr060460c, MED4 iTRAQ proteomics, HL vs LL and ML vs LL): both
  experiments' `table_scope_detail` now says that the KG `significant` call does not reproduce
  the paper's. The paper calls ~15 proteins differentially expressed using ratio, p-value, error
  factor, peptide count and a final ProQuant re-analysis; the KG applies only absolute
  log2FC >= 0.322 and p < 0.05 to the collapsed values, and marks 6 (HL vs LL) and 10 (ML vs LL).
  No edge or call changes.
- Paperconfig text corrections (no edge or call changes):
  - Ma 2022 (UTEX 2973 coculture with *E. coli*): the proteomics experiment's `table_scope` is now
    `filtered_subset` (was `significant_only`). Table S4 holds 39 of the paper's 251 DE proteins,
    the ones the authors link to cross-feeding, so it is not every significant protein. The RNA-seq
    `table_scope_detail` now records both of the paper's cutoffs: Results and Fig. 2 give
    log2FC > 1 with p < 0.05, while Methods give FC > 1.5 with padj <= 0.05. The KG applies the
    Results cutoff.
  - He 2022 (MED4 / NATL1A low salinity): `statistical_test` is now `edgeR` (was `DESeq`). The KG
    loads the GEO GSE195946 tables, which are edgeR output, although the paper's Methods say DESeq.
  - Lindell 2007 (MED4 P-SSP7 infection): the transcription-group `ClusteringAnalysis` no longer
    lists `axenic` in `background_factors`. It now reads `[light]`, the same as its experiment and
    every other phage-infection entry.
- Low-signal level columns declared in ten papers, so `low_signal_reason` /
  `low_signal_basis` / `time_point_low_signal_count` are filled there:
  - Per-arm rule (`condition_at_column_minimum`, the arm has zero reads):
    - Aharonovich 2016, Rockhopper expression, 5 tables. 562, 104 and 212
      zero-arm genes in the three *Prochlorococcus* tables, 721 and 224 in the two HOT1A3 tables.
    - Beliaev 2014, RPKM, 6 tables. 4–244 per table: genes with no reads in one arm (the 0.12 /
      0 RPKM floor).
    - Al-Hosani 2015, DESeq `baseMeanA` / `baseMeanB`. 0 rows: its zero-arm rows have no finite
      fold change and are not loaded.
    - Christie-Oleza 2017 (`Oleza 2017`) Table S2A, spectral counts per replicate (not NSAF,
      which rounds detected proteins to 0.00): 25 proteins absent from every replicate of one arm.
      The early-coculture experiment now carries `fold_change_inflated_at_low_counts` (was `[]`).
  - Mean rule (`mean_in_bottom_decile`, |log2FC| > 5 with the mean in the bottom 10%):
    - Hackl 2023, `baseMean`: 3 / 0 / 1 genes.
    - Anjur 2026, `logCPM`: the two zero-count genes at +26.1 and +24.5.
    - Weissberg 2025, `AveExpr` (34 tables): 0–2 per table.
    - He 2022 and Hennon 2017 (`logCPM`), Doron 2016 (`AveExpr`): 0 rows. No fold change in these
      tables exceeds 5 in log2. These experiments still read as assessed (`low_signal_basis` set).
  - No edge or call changes.
  - Not declared, because the rule would flag detected genes:
    - Thompson 2016 and Domínguez 2017: significant-only tables, so the minimum is the weakest
      significant gene.
    - Fuszard 2012: iTRAQ ratios with no floor.
    - Moreno 2023: normalised abundances with no zero floor in 115 of 120 columns.
    - Koch 2019: the NSAF columns are proteomics, while the DE analyses are RNA-seq.
    - Capovilla 2023: its counts are in separate files, not in the DE table.
    - Christie-Oleza 2017 Tables S5A and S7: peak areas with no floor, and NAF values whose 0.00 is
      display rounding of detected proteins.
    - The other DE tables carry no level columns.

- Reference refresh (2026-11-11, `prepare_data.sh --rebuild --refetch-raw` + MNX resolver rebuilt;
  MNXref 4.5 and GO 2026-07-26 unchanged): InterPro 110.0 → 111.0 (54,922 → 72,944 entries;
  15 more scanned accessions are retired in 111, so `InterproEntry` 13,314 → 13,299 and
  `Gene_has_interpro_entry` −571, 7 genes lose their only InterPro edge — the InterProScan
  re-scan in the backlog recovers them), ChEBI 256 → 257 (no metabolite node changes), TCDB
  tables of 2026-11-01 (bridges −2 Pfam / −2 GO), KEGG REST (+2 reaction→pathway and +4
  compound→pathway links into `ko00996`). Gene effect: `Gene_catalyzes_ec_number` +470
  (`family_inferred`, single-EC InterPro families; genes with an EC +90), one gene loses one
  InterPro-derived GO term per BP/MF; `annotation_state` unchanged for every gene; expression
  edges identical (358,913).
- InterProScan re-scan of all 118 strains with InterProScan 6.0.3.0 against InterPro 111.0
  (2026-11-18; was 5.78-109.0, whose member databases predate 111). No scanned accession is
  retired any more, so the build drops no InterPro or NCBIfam calls (the 10 `family_type =
  'retired'` NcbifamFamily nodes are gone). `InterproEntry` 13,299 → 14,663 (14,621 with a
  description), `NcbifamFamily` → 5,109, `Pfam` 6,874 → 8,479 (1,592 of the new families are
  Pfam 38/39 additions, mostly DUFs). Genes with an InterPro edge 253,687 → 260,829, with a Pfam
  edge 257,070 → 264,504, with an NCBIfam edge 114,407 → 115,265. `annotation_state` moves up
  only: no_evidence −1,436, catch_all_only −4,151, informative_single +4,074, informative_multi
  +1,513. Expression edges identical (358,913).
- MIT9313 ID bridge: 8 rows of `MIT9313_resources/MIT9313_genbank.tsv` named a paralog in their
  RS `locus_tag` cell (e.g. psbA1 P9313_04931 / PMT_0419 carried psbA2's AKG35_RS08155); the
  genome-ordered `P9313name` numbering and UniProt side with the row's `PMTid`, so those cells
  are blanked in `MIT9313_genbank_modified.tsv` (`scripts/build_modified_csv/build_mit9313_genbank_modified.py`).
  MIT9313 Tier-1 conflicts 33 → 17. One paper row moves: Biller 2022 Table S3 psbA1 (Q7TTH6)
  was on PMT1532 (psbA2) and is now on PMT0419 (psbA1).

- DE table caveats (`docs/kg-changes/de-table-quality.md`): `data_caveats`,
  `fold_change_provenance`, `data_notes` and `data_caveats_reviewed_on` curated on every DE
  experiment: 193 experiments in 44 papers. `data_caveats` tags only problems visible in the
  published data, on 17 experiments: inflated fold changes at low counts (12), a table that may be a
  different comparison (4), conditions not normalized to each other (2), unclear direction (1), no
  biological replicates (1). `fold_change_provenance` records what the KG did to the table, on 29
  experiments: fold changes it computed itself (11) or sign-reversed (8), and a significance rule
  that differs from the paper (12). A concern that rests only on the Methods of a paper goes in
  `data_notes` with no tag (16 experiments). The rest are reviewed and clean (`[]` with a date). No
  edge or call changes.
- Two table rows that resolved to one gene (85 expression edges over 10 papers, where the graph
  kept whichever row came last) are corrected where the duplicate was a resolution error, 85 → 14.
  Domínguez 2017 (SS120 proteomics): rows now resolve by their UniProt accession instead of the
  shared `GN=` symbol, so five protein pairs (sufB, hisB, metB, ompR, wecE) are no longer one gene
  each, 9 proteins move to the gene their accession names and ~30 unresolved proteins gain an edge.
  Ferrer 2020 (DSS-3 RNA-seq): the four ORFs RefSeq dropped (SPOA0351, SPOA0394, SPOA0411,
  SPOA0442) no longer land on the next gene through the xlsx's shifted new-tag column; they are
  unresolved. Al-Hosani 2015 (AS9601): `ispA` moves to crtE A9601_11751 (Cyanorak names the
  signal-peptidase gene `ispA`); `atpC`, a second row for A9601_16521, is unresolved. Coe 2024
  (NATL2A): the 6 RAST-model rows that repeat an NCBI-model gene and one repeated nirA row are
  dropped, so those genes carry the NCBI-model value. He 2022 (MED4 `gene-PMM1806`, an old tag of
  crtR), Fang 2019 (MIT9313 `PMT2276`, Cyanorak's tag for petL) and Kratzl 2024 (PCC7942 `proA`,
  falling back to the gene `proA.1` already claims) leave the weaker row unresolved. Still
  doubled: Biller 2018 nirA (two indistinguishable rows), Thompson 2016 (3 rows with the wrong
  locus tag in the source), Ma 2022 (exact repeats, nothing lost).

### Added

- DE table quality (`docs/kg-changes/de-table-quality.md`): `Experiment.data_caveats` and
  `Experiment.fold_change_provenance` (closed vocabularies, dense on DE experiments), `data_notes`
  (general free-text notes on an experiment, in `experimentFullText`), `data_caveats_reviewed_on`,
  `fold_change_type` (`log2` | `linear` | `signed_linear`), `low_signal_basis`, edge
  `low_signal_reason`, and six per-time-point arrays parallel to `time_point_orders`
  (`time_point_negative_fractions`, `_median_log2fc`, `_max_abs_log2fc`,
  `_large_fc_not_significant`, `_extreme_fc_count`, `_low_signal_count`). The paperconfig validator
  gains a curator QA report and requires a caveat review per DE experiment. They describe the
  published rows, so read them with `table_scope`. The low-signal fields, including
  `time_point_low_signal_count`, are set only where a paperconfig declares level columns (see
  `### Data`); elsewhere they are absent, never `[0, …]`, so 0 means "assessed, none found". The
  six arrays are absent (not `[]`) on experiments with no DE edges.

- KEGG modules (`docs/kg-changes/kegg-modules.md`): `KeggModule` nodes — 414 modules
  (`kegg.module:M…`) plus the `ko00002` type / class / subclass tree above them (57 nodes) — with
  `Kegg_module_is_a_kegg_module`, `Kegg_term_in_kegg_module` (KO → module, `steps`,
  `component`) and `Kegg_module_in_kegg_pathway`. `Organism_has_kegg_module` (26,004 edges over
  118 organisms) carries `status` (`complete` / `one_step_missing` / `two_steps_missing` /
  `partial`), step counts, the missing steps and KOs, and the steps filled only through an EC
  number with the gene that fills each (`ec_genes`). Post-import `gene_count`,
  `organism_count`, `direct_gene_count`, `complete_organism_count`; `Schema_info.kegg_release`.
  `Organism_has_kegg_module.status` is the second sanctioned R3 exception.
- Assembly quality on `OrganismTaxon` (116 genome strains + 2 reference-proteome matches; absent
  on treatment organisms): `assembly_level`, `assembly_status`, `assembly_suppression_reason`,
  `assembly_current_accession`, `assembly_name`, `assembly_release_date`, `assembly_report_date`,
  `genome_length`, `contig_count`, `contig_n50`, `gc_percent`, `checkm_completeness`,
  `checkm_contamination`, `checkm_marker_set`, `checkm_marker_set_rank`, `checkm_version`, from
  NCBI Datasets reports fetched 2026-11-18. Levels: complete genome 71, contig 31, scaffold 11,
  chromosome 5. RefSeq has suppressed 10 of the assemblies (BS11, WH7803, HNLC1, HNLC2,
  A18-46.1, WH8103, A18-40, RCC307, RS9915, BOUM118); their genes stay in the KG. CB0101 is on
  a superseded version (`assembly_current_accession` = GCF_000179235.2). `checkm_contamination`
  is 0.0 where NCBI omits the field (it omits zeros). Nine new `ControlledVocabulary` entries;
  `controlled_vocabularies_hash` changes. Prepare-data step 0 now fetches the report for every
  strain, including a newly added one, into `<strain dir>/assembly_report.json`.
- Citations for every tool and database behind the KG. Each `DataSource` node now carries
  `citations` (every reference the source asks you to cite), parallel `dois`, `url` (its
  how-to-cite page) and, where stated, `license`; `Schema_info.build_citations` cites BioCypher.
  Six reference databases join as `DataSource` nodes (`go`, `pfam`, `cazy`, `expasy_enzyme`,
  `metanetx`, `ncbi_taxonomy`; 11 → 17), and `version` is filled where known (eggNOG 5.0.2,
  InterPro 111.0, MEROPS 12.5, MetaNetX 4.5, Pfam 39.0, GO release, ChEBI release). Curated in
  `config/data_source_citations.yaml`.

- Build warns when step 6 is stale for GO transport: `kegg_data.json` now records the KG GO
  terms with a go-plus transport axiom that step 6 considered (`go_transport_terms_considered`),
  and the GO adapter warns when a KG GO term carries an axiom step 6 never saw — the case after
  onboarding a strain without `prepare_data.sh --steps 6 --force`, where those terms silently
  got no transport edges.
- Duplicate expression rows are now reported: when several rows of one table resolve to the same
  gene in one analysis, the omics adapter logs them (with each row's identifier, log2FC and
  significance), and `validate_paperconfig.py` warns on duplicate `resolved_locus_tag`s. The graph
  still keeps one edge per gene (85 such edges over 10 papers); which row to keep is decided per
  paper later.

### Changed

- `scripts/validate_paperconfig.py` warns when a `baseline` / `mixed` experiment's `design_notes`
  names no `growth_phase` term. Those notes are the only record of the control arm's growth state
  (`growth_phase` describes the treatment arm); all 28 current notes already name one, so a
  separate `control_growth_phase` field is not planned.
- `/extract-discussed-topics` defaults to gpt-6.2-sol (`reasoning.effort` medium; GPT-6 takes no
  `temperature` and no flex tier). The prompt attributes a gene a phage carries to the phage,
  even when the host has a homolog.

- `/interproscan-run` runs InterProScan 6 (the `ebi-pf-team/interproscan6` 6.0.3.0 Nextflow
  pipeline, Docker profile, `--interpro 111.0`, data under `$INTERPROSCAN_DATA_DIR/v6/data`)
  instead of the InterProScan 5 Docker image, which has no build past InterPro 109. The parser
  maps InterProScan 6's library names (`Pfam`, `CATH-Gene3D`, `PROSITE patterns`, …) and
  title-case entry types onto the InterProScan 5 vocabulary, so `calls.json` and the KG's
  controlled vocabularies are unchanged; `--normalize` still reads InterProScan 5 raw output.
- `omics_edge_snapshot.py` and `capture_annotation_state.py` can snapshot another graph:
  `KG_SNAPSHOT_CONTAINER` / `NEO4J_USER` / `NEO4J_PASSWORD` env vars (e.g. the auth-enabled
  `alpha-deploy` release container) and `--baseline PATH` for a non-committed baseline file.

### Fixed

- Publication "discusses" edges: a gene mention whose strain is `unspecified`, or names a strain
  the paper does not list, no longer fans out to every paper strain by gene symbol. It resolves
  only through strain-specific identifiers (locus tags, protein accessions). After the generic
  `Phage` organism was retired, phage genes such as psbA, hli and phoH had been linked to the
  host gene of the same name. `all` still fans out. Mentions of a retired strain label are
  reported as `stale_strain` in `resolution_report.txt`.

- `validate_paperconfig.py` no longer reads a strain or table name ("MIT1002", "Table S1"), a
  decimal, or a threshold ("|log2FC| >= 1") in `table_scope_detail` as a stated significant-gene
  count. Before this fix, 6 of the 8 counts it found across the corpus were wrong (MIT1002 read
  as 1002). The check prints a curator prompt and never fails validation.
- Step 4 enforces one row per gene in a DE table (`enforce_one_row_per_gene`). When two rows
  resolve to one gene and one names it more directly (its own locus tag > a Tier-1 alias > an
  accession > a unique symbol > an ambiguous symbol settled by `gene_name`), the weaker row moves
  to its one remaining candidate (`reassigned:<method>`) or stays unresolved
  (`duplicate_claim:<method>`); equally direct rows are left as they are. The adapter now logs
  repeats with identical values at INFO, not WARNING.
- KEGG KOs and reactions KEGG has deleted are dropped instead of shipped as nodes named by
  their own id (34 KOs, 817 gene edges) or with a blank name (35 reactions). eggNOG still
  assigns them; KEGG returns nothing for them and publishes no successor. Step 6 leaves them out
  of `kegg_data.json` and lists them under `deleted_kos` / `deleted_reactions`; the adapters
  drop and log the gene edges to them.
- EC names: pypath keeps only the last `DE` line of an Expasy `enzyme.dat` entry, so 131 enzyme
  names were cut to their last line (`1.5.1.1` read "[NAD(P)H]") and 10 transferred entries
  read as a bare EC number, hiding that they had moved (`1.7.99.4` was named "1.9.6.1"). The EC
  adapter now joins continuation lines after download, and the committed `ec_data.json` was
  repaired for exactly those entries (no other Expasy changes pulled in).
- Pfam names: 1,871 of 8,479 Pfam nodes were named only by their accession (276 in the
  alpha.9 release), among them PF31213 HliA, because the Pfam reference was built once in March
  2026 and never refreshed while the InterProScan 6 rescan called Pfam 39.0 families. The
  reference is now built by prepare_data step 9 (`build_pfam_reference.py`) from Pfam 39.0, and
  every Pfam node has a name. Step 2 also stops treating short names that begin with "PF"
  (`PFK`, `PFOR_II`) as accessions, zero-pads Cyanorak's 4-digit typos (`PF7969` = PF07969, in
  91 strains), and forwards families Pfam killed to the family each was merged into (dropping
  the ones killed with no successor). 2,650 genes change Pfam sets; gene-Pfam pairs
  447,845 -> 445,095; Pfam nodes 8,479 -> 8,449; PfamClan nodes 540 -> 674 (Pfam 39 clan
  assignments the March reference lacked; `Pfam_in_pfam_clan` 4,183 -> 4,837). 87 genes lost
  their only Pfam (a family killed with no successor), and the TCDB / MEROPS Pfam bridges
  lost 39 / 2 edges to killed families.
- Post-import waits for every index to come online (`db.awaitIndexes`) before the aggregation
  group. The 2026-11-18 rebuild failed there with "Could not compile query due to insanely
  frequent schema changes" because the indexes just created were still populating.
- PDF text extraction decodes the symbol-font glyphs that pypdf emits as `/H<code>` tokens in
  ASM and PNAS PDFs (`/H11021` = <, `/H9262` = μ, `/H11002` = −, …; 9 papers carry them).
  Two Publication nodes had them in their text: Steglich 2006's title ended
  "Prochlorococcus/H17188" and Domínguez 2017's abstract read "P value of /H110210.05". Both
  cache entries were re-extracted.
- CLAUDE.md gave the four clustering-analysis relationship types in underscore form
  (`Experiment_has_clustering_analysis`, …), which return no rows; the live types are
  `ExperimentHasClusteringAnalysis`, `ClusteringAnalysisHasGeneCluster`,
  `PublicationHasClusteringAnalysis` and `ClusteringanalysisBelongsToOrganism`. The label lists
  now match the live graph and explain how BioCypher derives the casing; `Gene_in_gene_cluster`
  is documented as pointing GeneCluster → Gene.
- Step 6 `--force` no longer moves the committed metabolism data to another upstream release
  unasked. Without `--refetch-raw` it now checks its gitignored raw inputs (KEGG REST, KEGG
  compound BRITE, TCDB tables and Pfam/GO maps, ChEBI obo) before writing anything, and fails
  when one is missing (it used to download the current release in its place), differs from the
  sha256 in the new committed `cache/data/step6_raw_inputs.json` (written by every successful
  run), or, until that manifest exists, when the raw ChEBI release differs from the committed
  one. A run on a checkout with stale raws had moved ChEBI 256 → 257 and rewritten
  `tcdb_hierarchy.json`.
- Step 4 (`resolve_paper_ids`) no longer resolves a supplementary table's footnote to a gene. A
  row whose ID cell holds prose (3+ words) and whose other cells are all empty is now marked
  `note_row` and left unresolved; before, a stray token in the text could match a real gene
  (Beliaev 2014's "1 RPKM is defined as …" → `Sputw3181_2756` in 3 tables, Wang 2014's "a New CDS
  genes …" → `PMM1275`). 10 rows over 7 tables change; none carried a value, so the graph does
  not change.
- MNX / TCDB reference downloads no longer save an HTML error page as data. MetaNetX answers a
  busy server with HTTP 200 and a "Server mnxget too busy" page; `download_metabolism_reference`
  wrote it over `chem_xref.tsv`, `build_mnx_resolver` built a resolver with zero compound aliases,
  and step 6 then ran without MNX cross-references (every `Metabolite.mnxm_id` empty) — all with
  exit code 0. Downloads now go to a `.part` file, an HTML body is rejected and retried (4 tries,
  backoff), and the resolver build fails when it gets no compound aliases.
- Step 6 stops with a clear error when the previous `kegg_data.json` is unreadable, instead of
  failing on a bare JSON error; `finalize_stereo` raises a named error when a stereo pair points
  at a compound missing from the table (was a bare `KeyError`, or a silent link to a node that
  is not written; defensive — the pipeline passes every table id as a survivor).
- The `DataSource` chebi node's `version` no longer depends on the working directory (the ChEBI
  cache path was cwd-relative), and a missing ChEBI cache is now a warning in the adapter and in
  `create_knowledge_graph.py` (no `chebi_release.txt`) instead of a silent skip.
- Metabolite identity: the isotopologue name check now recognises position-labelled forms
  (`[1-13C]acetate`, `L-[U-13C]glutamine`, ChEBI's `((13)C)urea` / `D-(1-(13)C)glucitol`,
  `15N-urea`) and no longer reads indicated hydrogen (`anthracen-9(10H)-one`) as an isotope.
  Measured over every ChEBI 256 name and synonym plus the KG's compound and paper names: +96 /
  −61 matches, all ChEBI-only; every KG-referenced term that changed was already caught by the
  structural ChEBI check, so no metabolite node or identifier changes.
- Step 6 picks the lowest MNX compound id by number (`MNXM9` before `MNXM10`), not as a string,
  when a substrate's ChEBI id and its primary hit different MNX entries. Never triggered on the
  current MNX release (each ChEBI id maps to one MNX id); no data change.
- Step 6 guards (neither case occurs in current data): a KEGG compound listed at the root of a
  compound BRITE tree, outside any class, is now reported with a warning instead of skipped
  silently, and a TCDB / GO substrate that is the ChEBI role root ("role") is dropped with a
  warning instead of crashing the ChemicalRole hierarchy build.

## [0.1.0-alpha.9] - 2026-11-01

### Highlights

- Transport now reads the way TCDB curates it. Each transporter gene shows the specific TCDB
  system it best matches and that system's own substrates, so you can read off the gene whether
  it is the cyanate or the nitrate ABC system. A full-text search for "urea porter" or "cyanate"
  finds the genes, and systems say whether TCDB states them as uptake or export.
- Metabolites have one identity across KEGG, ChEBI and MetaNetX, plus chemical classes and
  substrate roles. You can ask for every carbohydrate or peptide an organism makes, takes up or
  was measured with, and which genes carry a GO term defined as moving a given compound (for
  example siderophores).
- 74 more picocyanobacterial genomes (now 116 genome strains, plus 2 reference-proteome organisms), with the Ford 2021 survey of
  ABC substrate-binding proteins. Which *Prochlorococcus*, *Synechococcus* or *Cyanobium* genes
  are predicted to take up urea, phosphonate, iron or sugars is now a per-gene question across
  95 genomes. Every gene Cyanorak annotates has a genome position and a protein sequence,
  including the 3,837 genes NCBI never called.
- Experiments say more about their design. Every organism sharing a culture is listed, with its
  role (the treatment or the background), so a partner search also finds the 77 experiments
  where the coculture was the context (35 of them newly named). Each differential-expression experiment says whether its
  control was matched to the treatment or is an earlier reference sample.
- New kinds of study: knockouts vs wild type (*Synechococcus* WH8102 phoB, phoR, ptrA), genome-wide
  gene essentiality (*S. elongatus* PCC 7942), *Alteromonas* TonB-dependent transporters (Manck
  2020), and *Ruegeria pomeroyi* DSS-3 with a diatom partner and on DHPS / cysteine.

### Breaking

- Expression significance follows each paper's own criterion (no default 2-fold cutoff);
  `significant` / `expression_status` change on 22 papers.
- Fold changes on six papers were on the wrong scale and are corrected.
- `expression_direction` is absent when `log2_fold_change` is 0 (it read `down`).
- `Experiment.coculture_partner` is a `str[]` of every partner (`[]` when axenic); the role is on
  `Tests_coculture_with.partner_role`. Needs explorer 0.1.0-alpha.6 or later.
- `OrganismTaxon.experiment_count`, `treatment_types`, `omics_types`, `background_factors` and
  `growth_phases` count the organism's own experiments only.
- `Experiment.background_factors` may be `[]` on `genomic_analysis` (`BIOINFORMATIC`) experiments.
- Metabolite ids are re-keyed to one canonical form and `chebi_id` is the primary ChEBI; role
  terms moved to `ChemicalRole`.
- TCDB: one `Gene_has_tcdb_family` edge per call with `tcdb_gate`; substrates sit on systems only;
  transport metabolite counts use directly placed systems only; several properties renamed or
  removed.
- 182 KEGG pathways irrelevant to bacteria are dropped; pathway enrichment backgrounds shrink.

### Breaking (details)

Counts, removed-property lists and file pointers for each `### Breaking` bullet.

**Expression**

- **Significance follows each paper's own criterion.** The KG no longer applies a default 2-fold
  cutoff: every analysis states the paper's own `logfc_threshold` (0 = none), and at least 12 papers
  call DE on p/q alone. A row with an empty p-value (DESeq2 NA padj, single-peptide proteins) is
  `not_significant` instead of significant on fold change alone, and graded asterisks count only
  from the level the paper uses. `significant` / `expression_status` change on 22 papers;
  significant edges over the previous corpus go from 102,557 to 113,725 (113,669 in the
  current build). Per-paper numbers are under
  `### Data`.
- **Fold changes for six papers were on the wrong scale** (Kaur 2018, Christie-Oleza 2017, Martiny
  2006, Steglich 2006, Lindell 2007, Ma 2022, plus Aharonovich 2016's HOT1A3 tables). Magnitudes,
  `rank_by_effect` and any |log2FC| filter change on these papers; see `### Data`.
- **`expression_direction` is absent when `log2_fold_change` is exactly 0** (1,509 edges, e.g. a
  signed-linear "1" = no change). It used to read `down`. These edges are `not_significant`.

**Experiments and organisms**

- **`Experiment.coculture_partner` is a dense `str[]`** (was a sparse string set only when the
  partner was the treatment). It lists every organism sharing the culture (treatment partner,
  background partners, phage) as sorted `preferred_name`s, `[]` when axenic, and always equals the
  `Tests_coculture_with` edges. `CONTAINS` on it now raises a type error: filter with
  `ANY(p IN e.coculture_partner WHERE …)`. The role is on the edge:
  `Tests_coculture_with.partner_role ∈ {treatment, background}`, one edge per partner (186 edges,
  was 87). Explorers older than 0.1.0-alpha.6 fail validation in `list_experiments`,
  `differential_expression_by_gene` (verbose) and `differential_expression_by_ortholog`. See
  `docs/kg-changes/coculture-partner-list.md`.
- **`OrganismTaxon.experiment_count` counts the organism's own experiments**
  (`Experiment.organism_name`), and `treatment_types` / `omics_types` / `background_factors` /
  `growth_phases` are unions over those experiments only. They used to roll up every publication
  naming the organism, so partner and multi-strain papers added other strains' experiments.
  Partner-only organisms now read 0 / `[]`; the new `partner_experiment_count` counts experiments
  with a `Tests_coculture_with` edge to the organism. `publication_count` is unchanged.
- **`Experiment.background_factors` may be `[]` on `genomic_analysis` experiments** (new
  `omics_type: BIOINFORMATIC`: computed from genome sequence or annotation, no culture). Every
  other experiment keeps a non-empty list. Filter `e.omics_type <> 'BIOINFORMATIC'` for wet-lab
  experiments only; 95 of these come from Ford 2021 (one per genome).
- **123 `OrganismTaxon` nodes (was 48).** 75 genome strains added (see `### Data`), the diatom
  *Thalassiosira pseudonana* added as a coculture partner, and the `ncbitaxon:277` *Meiothermus
  ruber* treatment node retired: Bernstein 2017's partner is the sequenced isolate MruberA
  (`insdc.gcf:GCF_000836395.1`), which already carries that name.

**Metabolites**

- **Metabolite ids changed.** Cross-namespace duplicates are merged and ids re-keyed to one
  canonical form (KEGG compound, else primary ChEBI); `mnx:` placeholders and some
  measurement-only nodes are gone. Stereo forms, including sugar anomers, are never merged, even
  where MetaNetX calls them one entity. Chloride, bromide and fluoride are named for the ion
  (`C00698`, `C01324`, `C00742`). Old → new map:
  `docs/kg-changes/metabolite-identity/metabolite_id_remap.tsv`; re-pointed assay rows:
  `docs/kg-changes/metabolite-identity/metabolite_assay_repoints.tsv`. 3,251 metabolites.
- **`Metabolite.chebi_id` is now the primary, entity-level ChEBI** (changed on most nodes), and
  `name` on `chebi:` nodes is the KEGG name, else the ChEBI name.
- **Role terms are no longer metabolites.** 57 substrate roles TCDB uses (e.g. "siderophore")
  moved from `Metabolite` to the new `ChemicalRole` label.
- **`metaboliteFullText`** indexes name, formula and `identifier_tokens` (it was name only).

**TCDB and transport** (`docs/kg-changes/tcdb-cleanup.md`)

- **`Gene_has_tcdb_family` is one edge per (gene, TC node, call).** `tcdb_call` names the source:
  `eggnog`, `diamond_tier` (the tier-truncated diamond call) or `diamond_best_hit` (the specific
  systems the protein best matches). It used to be one merged edge per (gene, TC id) with
  `sources: ['eggnog','tcdb_diamond']`; `sources` now always has one element and edge ids include
  the call kind. `'eggnog' IN r.sources` still works; agreement between sources is a query over
  two edges.
- **`tcdb_gate`** (`direct` | `annotated` | `below_gate`) on every edge decides what counts.
  `IN ['direct','annotated']` is the set behind `annotation_types` 'tcdb', `Gene.tcdb_assignment_count`,
  `TcdbFamily.gene_count` and enrichment; `direct` alone feeds the metabolite counts. Read the gate;
  do not re-derive it. A rank-1 diamond best hit with identity ≥ 40 now counts, which adds 1,055
  genes to 'tcdb' in `annotation_types` on the previous strain set.
- **Substrates sit on systems only.** `Tcdb_family_transports_metabolite` and
  `Tcdb_family_transports_chemical_role` leave `tc_system` nodes only (no roll-up onto families,
  subfamilies or classes; `substrate_depth` is gone). A family's range is the walk down to its
  systems, or `TcdbFamily.tcdb_substrate_count`. Placeholder targets ("molecule", "cation",
  "anion" …) and coupling ions (H⁺, Na⁺) are dropped, listed in
  `Schema_info.tcdb_substrate_excluded_targets`; protein is kept. The KEGG compound now follows
  TCDB's ChEBI id, so an unspecified "leucine" is the generic compound, not L-leucine.
  `Tcdb_family_transports_metabolite` 11,263 → 8,954.
- **The transport metabolite arm counts directly placed systems only.** A gene reaches the
  substrates of the systems it points at through `direct` edges, with no family roll-up. On the
  previous strain set this is ~5,000 genes (was ~30K); genes placed only at family level read 0
  but keep their edges. The same rule redefines `Gene.transported_metabolite_count`,
  `Metabolite.transporter_gene_count` / `transporter_count`,
  `OrganismTaxon.transported_metabolite_count`, `ChemicalRole.transporter_count` and the transport
  arm of `Organism_has_metabolite`.
- **`'transport' IN Metabolite.evidence_sources` means "TCDB lists it as a substrate of a kept
  system"**, not "a gene here reaches it". Route on `transporter_gene_count > 0`.
- **`TcdbFamily` has 9,725 nodes (was 1,515).** Every substrate-bearing system under a kept family
  is kept, with `gene_count = 0` when no gene points at it: filter `gene_count > 0` for listings.
  `TcdbFamily.gene_count` / `direct_gene_count` / `organism_count` count gate-passing edges only.
  `level_kind` value `tc_specificity` is renamed `tc_system`.
- **Renamed:** `Gene.tcdb_family_count` → `Gene.tcdb_assignment_count` (gate-passing edges; a node
  that is an ancestor of another counted node is dropped). No alias.
- **Removed:** on `Gene_has_tcdb_family`, `evidence_score`, `source_agreement`, `pfam_support`,
  `go_support`, `attachment_depth`, `confidence_score`, `consensus_n`; on `Gene`,
  `tcdb_evidence_score_max`, `transport_substrate_resolution`; on `TcdbFamily`, `metabolite_count`.
  The MEROPS edge keeps its same-named properties.
- **Metabolites reached only through the old class-level TCDB roll-up are gone** (ouabain,
  prostaglandins, statins, vitamin D3 and the like), with pathways `ko04145` Phagosome and
  `ko04510` Focal adhesion. List: `docs/kg-changes/tcdb-cleanup/removed_ids.tsv`.
- **`TcdbFamily.superfamily` is set on every subfamily and system under a family TCDB groups**
  (was: families and only some systems, never subfamilies). The value is TCDB's own per-family
  grouping, sometimes distant: TCDB lists ABC (3.A.1) under "ArsA ATPase (ArsA) Superfamily".

**KEGG pathways**

- **182 pathways irrelevant to bacteria are dropped (270 pathways remain, was 452).** Every
  pathway under Organismal Systems or Human Diseases, except "Drug resistance: antimicrobial"
  (β-lactam, vancomycin, CAMP resistance kept), plus the eukaryotic cell-junction maps. 150 had
  genes, drawn in through ribosomal, ATP synthase, chaperone and oxphos KOs (e.g. `ko04212`
  Longevity regulating pathway - worm). Genes keep their KOs; KO → pathway and
  `Metabolite_in_pathway` edges into these maps go, and **pathway enrichment backgrounds shrink**.
  Subcategories 46 → 24. Moreno 2023's "circadian rhythm" mention no longer resolves to a pathway.
  Rule: `config/kegg_pathway_exclusions.yaml`; list:
  `docs/kg-changes/kegg-pathway-exclusions/removed_ids.tsv`.

### Data

**New papers**

- **Ford 2021** — Biochemical Society Transactions, DOI `10.1042/BST20200244` (review). The 1,257
  ABC-transporter substrate-binding proteins Cyanorak annotates across picocyanobacterial genomes.
  Each of the 95 genomes in the KG gets one `BIOINFORMATIC` / `genomic_analysis` experiment with
  two categorical metrics: `sbp_nutrient_class` (carbon / nitrogen / phosphorus / sulfur /
  trace_metals / unknown) and `sbp_predicted_substrate` (urea, phosphate, phosphonate, iron,
  glycine_betaine, …, `not_stated`), the paper's per-cluster calls inherited by each member gene.
  Genes are matched by protein sequence because Cyanorak has renumbered since: 1,230 of 1,231 rows
  resolved, onto 1,227 genes. Predictions from annotation, not experimentally validated.
- **Manck 2020** — mSystems, DOI `10.1128/mSystems.00070-20`. *Alteromonas macleodii* ATCC27126
  RNA-seq under iron and under carbon limitation vs replete, in the dark (2 experiments, 742 Fe /
  958 C significant genes). Plus the 66 TonB-dependent transporters as a boolean metric (63
  resolved) and their predicted substrates as a categorical metric.
- **Tetu 2009** — ISME J, DOI `10.1038/ismej.2009.31`. *Synechococcus* WH8102 microarray: early
  and late P stress against a replete reference, and phoB / phoR knockouts vs wild type. ~4,780
  expression edges; the KG's first `mutant` experiments.
- **Ostrowski 2010** — ISME J, DOI `10.1038/ismej.2010.24`. *Synechococcus* WH8102 ptrA knockout vs
  wild type under P stress: the 161 genes changed > 2-fold the paper prints (160 resolved).
- **Rubin 2015** — PNAS, DOI `10.1073/pnas.1519220112`. Genome-wide gene essentiality in
  *Synechococcus elongatus* PCC 7942 (RB-TnSeq): categorical `gene_essentiality` (essential 718,
  beneficial 157, non_essential 1,748, ambiguous 75, not_analyzed 25); 2,601 of 2,723 genes resolve.
- **Oleza 2015b** — Environmental Microbiology, DOI `10.1111/1462-2920.12822`. Exoproteomes of 8
  *Synechococcus* strains (BL107, CC9311, RS9916, RS9917, WH5701, WH7803, WH7805, WH8102), each with
  abundance and detection metrics (3,502 gene edges), plus 4 WH8102 exoproteome contrasts: 10 h vs
  4 d, coculture with *R. pomeroyi* DSS-3, dark vs light, cyanophage S-RSM4 infection (629 edges).
- **Koch 2019** — ISME J, DOI `10.1038/s41396-018-0252-4`. *Alteromonas macleodii* 83-1 (new
  strain) degrading a laminarin + alginate + pectin mix vs glucose: 4 RNA-seq experiments over all
  4,227 genes (4,021 resolved) and four whole-cell protein-abundance metrics.
- **Koch 2020** — Sci Rep, DOI `10.1038/s41598-020-57526-5`. Strain-unique genes among 12
  *A. macleodii* genomes as a boolean metric for MIT1002, 83-1, AD45, ATCC27126, EZ55 and HOT1A3
  (~90% resolved).
- **Barber 2026** — Chem Sci, DOI `10.1039/d6sc02372j`. *Ruegeria pomeroyi* DSS-3 whole-cell
  proteomics on L-cysteine, R-DHPS or S-DHPS vs glucose, plus R- vs S-DHPS (4 experiments, 1,836 of
  1,837 proteins resolved).
- **Ferrer 2020** — ISME J, DOI `10.1038/s41396-020-00811-y`. *R. pomeroyi* DSS-3 RNA-seq after 8 h
  with the diatom *Thalassiosira pseudonana* vs an axenic glucose control (4,229 of 4,277 genes
  resolved). The supplement's locus-tag columns are shifted in the megaplasmid block; the
  contradicting tags are blanked rather than trusted.
- **Durham 2015** — PNAS, DOI `10.1073/pnas.1413137112`. *R. pomeroyi* DSS-3 RNA-seq after 8 h with
  B12-limited *T. pseudonana*: 101 significant genes, led by DHPS catabolism.

**New strains**

- **74 Cyanorak genomes** (Ford 2021's panel): 26 *Prochlorococcus*, 45 marine *Synechococcus*
  (sub-clusters 5.1–5.3) and 3 *Cyanobium*, all with Cyanorak annotation (clusters, roles) and the
  full per-strain tool set. Every Cyanorak v2.1 genome not already in the KG except UH18301 (no
  assembly) and WH8020 (Cyanorak annotates an assembly NCBI does not carry). Genome-derived layers
  grow with them (more metabolites, TCDB systems and organism–metabolite links); three pathways
  return through new strains' KOs, among them `ko00532`.
- **83-1** (*Alteromonas macleodii*, GCF_901446755.2), for Koch 2019 / 2020. Caution: the
  submitter swapped locus prefixes between this assembly and our MIT1002 — 83-1 genes carry
  `MIT1002_RS*` locus tags (old tags `ALT831_*`), our MIT1002 carries `ALT831_RS*`. Verified by
  sequence; never infer the strain from these prefixes.

**Corrections to existing papers**

- **Significance per the paper's criterion** (significant edges before → after):
  - No fold cutoff in the paper, now `logfc_threshold: 0`: Weissberg 2025 15,175 → 22,398, Hackl
    2023 2,365 → 4,311, Johnson 2026b 1,795 → 3,515, Moreno 2023 1,461 → 2,498, Lin 2015 163 → 217
    (padj < 0.1, the paper's cutoff), Ferrer 2020 735 → 768, Read 2017 597 → 581.
  - Tables listing only the paper's DE genes, now all significant: Tai 2009 99 → 574,
    Domínguez-Martin 2017 138 → 367, Capovilla 2023 58 → 97, Biller 2016 MIT1002 1,486 → 2,053
    (Table S3 lists only genes up at both 24 h and 48 h), Beliaev 2014.
  - Tables that are not DE lists, previously all significant: Al-Hosani 2015 1,881 → 599, Hennon
    2017 Table S2 103 → 26 (the paper requires fold change > 2).
  - Graded asterisks, where a single `*` is below the paper's criterion: Tolonen 2006 1,982 → 1,325
    (also drops a garbled hli4 row), Thompson 2011 482 → 342.
  - Empty p-values: Pandhal 2007 34 → 16, Koch 2019 −3.
- **Fold-change scale:**
  - Kaur 2018, Christie-Oleza 2017, Martiny 2006, Steglich 2006 and Lindell 2007 publish signed
    linear ratios (+3 = 3-fold up, −3 = 3-fold down), which the KG stored as log2: values up to
    −8,463.9 (Kaur), and Lindell's clpS read 16,384-fold instead of 14-fold. Now sign(x) · log2|x|
    (maxima 13.05 / 8.40 / 7.34 / 5.94 / 3.81); significant sets unchanged.
  - Ma 2022 writes a ratio below 1 with a minus sign ("−0.55" = 0.55). Now log2 of the ratio, and
    the 10 down-regulated proteins are significant (158 → 168).
  - Aharonovich 2016 HOT1A3: the two tables hold linear ratios with a 0.01 pseudocount but were
    read as log2, so every HOT1A3 gene read as up-regulated and zero-count genes held every top-100
    effect. Now log2((a + 1) / (b + 1)) from the expression columns (max |log2FC| 11.5 and 5.6);
    31 rows with no reads in either arm are dropped.
  - Beliaev 2014 Tables S3–S8: fold changes re-derived from RPKM with a one-read pseudocount; the
    authors' zero-read floor drove every top-50 effect, and 97 genes that drop to zero were lost
    (+91 edges). Down-regulated genes (linear ratio below 1) can now pass the fold cutoff.
  - Known caveat, unchanged: zero-count magnitudes in Capovilla 2023 (to ±21.5), Anjur-Dietrich 2026
    (two genes at +24 / +26) and Huang 2021 (unreplicated).
- **Fuszard 2012** — the supplement's "Ratio of means" is Deplete Mean / number of peptides, so the
  KG asserted 61 down-regulated NATL2A proteins. Now log2(Deplete / Control): 6 up and 1 down past
  the paper's cutoffs, matching the paper (Fuszard significant 74 → 20). The cultures are
  non-axenic (was axenic), and the NATL2A / SS120 light intensities were swapped.
- **Weissberg 2025** — DE tables from the authors' re-export. The two "axenic long-term" RNA
  contrasts were coculture samples against axenic and are removed. The HOT1A3 axenic proteome
  "day 31 vs day 11" edges carried the day 89 contrast; they now carry day 31, and day 89 is its own
  timepoint. Axenic MED4 day-14 contrasts read `growth_phase = death`; proteomics experiments read
  `statistical_test = DEqMS`.
- **Moreno 2023** — the 40 Marinobacter- and Alteromonas-side experiments compare glucose vs no
  glucose, like the cyanobacterium side, but answered `treatment_type = ['coculture']` filters. Now
  `treatment_type = ['carbon']` with `coculture` as background, and all 60 experiments name the other
  two culture members as background partners. Medium PCR-S11 / ASW, harvest 24 h after the split,
  4 / 40 µE light arms.
- **Background cocultures name their partners** in 35 experiments: Moreno 2023 (20), Barreto 2022
  (5), Weissberg 2025 (4), Biller 2018 (2), Coe 2024 (2), Hennon 2017 (2). Biller 2016's two
  within-coculture growth-phase contrasts and Bernstein 2017's light / oxygen steady states now
  record their partner as background, which is what it always was.
- **Thompson 2011** — the MED4 48 h contrast is a timepoint of the MED4 starvation experiment (no
  longer its own experiment), and the iron-rescue comparisons are named for what they compare
  (`iron_rescue_med4_microarray` / `iron_rescue_mit9313_microarray`). Experiments 5 → 4.
- **Anjur-Dietrich 2026** (was Anjur-Dietrich 2025) — the bioRxiv preprint is replaced by the
  *Nature Communications* article, DOI `10.1038/s41467-026-77598-7`, so the Publication and
  Experiment ids change; expression edges do not. Discussed genes are now pstS/A/B/C + phoR.
- **Kujawinski 2023** — the Table S2 extracellular presence flag was a `whole_cell` assay on the
  intracellular experiment. It is now its own assay with `compartment = 'extracellular'`; its node
  id changes to
  `metabolite_assay:msystems.01261-22:presence_flags_table_s2_extracellular:presence_flag_extracellular`.
- **Experimental conditions re-checked against the papers** while curating control timing:
  - Barreto 2022: the six EZ55 "coculture with X vs axenic" tables are partner deviations from the
    mean coculture response; the pCO2 table is axenic EZ55 (3 partner edges removed); all 11
    experiments carry ASW, 21 °C, 150 µmol, 14:10 L:D (was Pro99, 22 °C, continuous light, 30 µmol).
  - Fang 2019: vDOM addition is `carbon` on axenic MIT9313 (was a viral treatment with a phage
    partner).
  - Aharonovich 2016: controls name the real comparator cocultures; *Prochlorococcus* cutoff q <
    0.05 (was 0.01).
  - Domínguez 2017: 100 µM azaserine, 8 h, 4 µmol blue light (was 10 µM, 24 h, 25 µmol).
  - Oleza 2017: cellular proteomics, whole cell (was exoproteome); R. pomeroyi comparison at 10 days.
  - Fuszard 2012: 8-plex iTRAQ, 13:11 L:D cycle.
  - Kaur 2018, Ma 2022, Tolonen 2006: growth phase per timepoint from the papers.
  - Biller 2016: MIT1002 timepoints "24h" / "48h". Biller 2018: MIT1002 on the 36 h / 40 h clock
    (was 1 h / 5 h).
  - Smaller fixes to Lin 2015, Lindell 2007, Martiny 2006, Capovilla 2023, Coe 2024, Kratzl 2024,
    Thompson 2016, Bagby 2015 and Tai 2009. Moreno 2023, Barreto 2022, Hennon 2017 and
    Huang 2020 note that `adjusted_p_value` holds the paper's unadjusted p-value.

### Added

- **Schema completeness:** every property the post-import step computes is now declared in
  `config/schema_config.yaml`, so `Schema_info.schema_info` lists the graph's full property set.
  72 were missing, among them ontology `gene_count` / `direct_gene_count` / `organism_count` /
  `is_uninformative`, the Gene routing signals (`interpro_entry_count`, `ncbifam_family_count`,
  `merops_*`, `subcellular_localization`, `signal_peptide_type`, cluster and discussed-in
  counts), the OrganismTaxon / Publication / Experiment cluster rollups, and
  `Gene_has_merops_family.{evidence_score, pfam_support}`. Guarded by
  `tests/kg_validity/test_schema_coverage.py` (every live property declared, types agree).
- **Transport (TCDB):**
  - `Gene_has_tcdb_family.tcdb_call` and `tcdb_gate` (see `### Breaking`). `diamond_best_hit` edges
    carry each system's own alignment: `rank` (1 = top), `tier` (identity band ≥ 70 / 40–70 / < 40;
    not comparable with the consensus tier on `diamond_tier` edges), `identity`, `qcov`, `scov`,
    `evalue`, `bitscore`, `bitscore_ratio`.
  - `TcdbFamily.direction` (`uptake` | `export` | `unknown`) with `direction_basis`
    (`tcdb_name` | `abc_numbering`). TCDB-stated only and conservative: from a system's own TCDB
    name (secretion counts as export) or ABC uptake numbering; family names never give a direction.
  - `TcdbFamily.tcdb_substrate_count`, `display_name` (an unnamed subfamily or system borrows its
    nearest named ancestor's name, e.g. "The ATP-binding Cassette (ABC) Superfamily — subfamily
    3.A.1.118"; `name` keeps the bare id as the unnamed marker) and `proteins` (gene symbols,
    accessions and organism of a system's proteins, searchable: "UrtA" finds the urea porters).
  - Gene descriptions gain a `[tcdb_best_hit]` line naming the gene's best-matching system and its
    substrates (16,423 genes), so `geneFullText` finds a gene by its transporter's name or substrate.
  - The Pfam and GO bridges cover every kept system.
- **GO transport substrates:** `Molecular_function_transports_metabolite` /
  `Biological_process_transports_metabolite` and the matching `_chemical_role` edges, from GO's
  `has primary input` definitions, each with `go_chebi_ids`. These are term definitions, not gene
  facts, and are not propagated along `is_a`. Excluded targets (upper-level classes, H⁺, Na⁺) are
  listed in `Schema_info.go_transport_excluded_targets`. New `Metabolite.evidence_sources` value
  `go_transport`, and sparse `Metabolite.go_transport_organism_names` / `go_transport_organism_count`.
  See `docs/kg-changes/go-transport-substrates.md`.
- **Metabolite identity and classes** (`docs/kg-changes/metabolite-identity-and-classes.md`):
  - `MetaboliteClass` (436 nodes over 8 KEGG BRITE compound trees) with
    `Metabolite_in_metabolite_class` and `Metabolite_class_is_a_metabolite_class`.
  - `ChemicalRole` (102 nodes) with `Chemical_role_is_a_chemical_role` and
    `Tcdb_family_transports_chemical_role`.
  - `Metabolite_is_stereo_form_of` and `Metabolite_is_enantiomer_of`: stereo relations, not merges.
  - Metabolite properties `kegg_compound_ids`, `chebi_ids`, `mnxm_ids`, `all_identifiers`
    (CURIE-only), `identifier_tokens`, `identity_basis`, `structure_kind` (defined / generic /
    polymer), `kegg_functional_categories`, `kegg_brite_classes`, `recurated_from_ids` and
    `removed_stereo_xrefs` (the last two carry no identity meaning; never join on them).
  - `stereo_assignment` (`as_reported` | `dominant_form_assumed`) on assay edges:
    `dominant_form_assumed` when the paper's name gives no stereo form and the node is a specific
    one.
  - DataSource nodes `kegg` and `chebi`, and `Schema_info.chebi_release`.
- **Experiment design:** `Experiment.control_timing` (`matched` | `baseline` | `mixed`; curated
  from the methods for every experiment with a DE contrast) and `Experiment.design_notes`
  (searchable). `Tests_coculture_with.partner_role` and `OrganismTaxon.partner_experiment_count`.
  `omics_type: BIOINFORMATIC`, and `treatment_type` values `mutant` and `essentiality`.
- **Genes:** `Gene.coordinate_source` (`ncbi` | `cyanorak`) and `Gene.sequence_source` say which
  annotation placed and translated a gene.
- **Build identity:** local builds stamp `Schema_info.git_sha` / `git_sha_short` / `git_branch` /
  `git_dirty` from the checkout.
- **Paperconfig:** `background_organisms` (partners present but not under test), `control_timing`
  / `design_notes`, `fold_change_type: signed_linear`, `asterisk_min_level`, and a required
  `logfc_threshold` (no default). `validate_paperconfig.py` enforces them and flags tables whose
  values look like an undeclared signed-linear scale.

### Changed

- **`Schema_info.mcp_min_version` `0.1.0a5` → `0.1.0a6`** (alpha.7 stamped `0.1.0a5`): connect
  with explorer 0.1.0-alpha.6 or later.
- **Tester guide (`docs/kg_mcp_guide.md`) pins explorer `@v0.1.0-alpha.6`** and says 42 tools
  (was ~37, an unpinned `main` install, and a KG tag as the explorer pin).
- **Controlled vocabularies: 135 → 154 entries, so `Schema_info.controlled_vocabularies_hash`
  moves.** Added: `Gene_has_tcdb_family.{tcdb_call, tcdb_gate, rank, scov, bitscore,
  bitscore_ratio}`, `TcdbFamily.{direction, direction_basis, tcdb_substrate_count}`,
  `Tests_coculture_with.partner_role`, `Experiment.control_timing`,
  `Gene.{coordinate_source, sequence_source}`, `ClusteringAnalysis.omics_type`, the metabolite
  identity set (`Metabolite.{identity_basis, structure_kind, kegg_functional_categories,
  kegg_brite_classes}`, `MetaboliteClass.{level_kind, tree}`, `ChemicalRole.level_kind`,
  `Assay_{quantifies,flags}_metabolite.stereo_assignment`, `sources` / `evidence` on the three
  metabolite relation edges). Removed with the TCDB cleanup: `Gene_has_tcdb_family.{evidence_score,
  source_agreement, pfam_support, go_support, attachment_depth, confidence_score, consensus_n}`,
  `Gene.{tcdb_evidence_score_max, transport_substrate_resolution}`,
  `Tcdb_family_transports_metabolite.substrate_depth`. New values: `treatment_type` `mutant` /
  `essentiality`, `omics_type` `BIOINFORMATIC`, `DerivedMetric.metric_type` `sbp_nutrient_class` /
  `sbp_predicted_substrate`; `TcdbFamily.level_kind` `tc_specificity` → `tc_system`.
- **KEGG and TCDB refreshed from upstream (2026-11-01).** KEGG REST data was from May 2026; KEGG now
  lists 28,559 KOs / 12,530 reactions / 19,677 compounds. The KG keeps the same 4,808 KOs and
  2,443 reactions; KEGG pathways 270 → 273, the new ones being Phagocytosis, Peroxisome - yeast and
  Integrated stress response signaling, which KEGG files under Cellular Processes / Environmental
  Information Processing, so the exclusion rule keeps them. Two tRNA-modification compounds
  (`C20753`, `C20755`) leave the graph: KEGG moved them to a reaction no gene reaches. TCDB's
  tables list 122 more families and 342 more accession mappings: `TcdbFamily` 9,725 → 9,762 nodes
  (592 → 618 families, 7,609 systems) and substrate edges 8,954 → 8,984; after a full name
  re-scrape 125 kept systems are still unnamed upstream. Gene → TCDB edges are unchanged: TCDB's sequence FASTA was last updated
  2025-08-04, so `/tcdb-diamond` against it reproduces the existing calls. ChEBI (release 256), GO
  (2026-07-26) and MetaNetX (4.5) were already current.
- **InterPro reference release 110.0** (was 109.0). Names, GO and EC cross-references follow the
  new release (e.g. the vague EC `6.3.5.-` is dropped from 201 genes). 38 accessions our scans
  still call are retired in 110.0 (mostly auto-named PANTHER families); their nodes and 1,665 gene
  edges are not emitted until the strains are re-scanned.
- **GO release 2026-07-26** (was March 2026; 85 terms added, 732 obsoleted). Annotations to an
  alternative id of a live term are now kept on the live term (23,462 recovered); annotations to
  obsolete terms are dropped, not remapped.
- **prepare_data:** step 7 is folded into step 6; default steps are `0 9 1 2 3 4 5 6 8 10`. GO is
  refreshed only by step 6 `--refetch-raw`, never during a KG build.

### Fixed

- **`Schema_info.release_highlights` / `release_breaking` were null on every release** (alpha.7,
  alpha.8), so `kg_release_info` showed no highlights or breaking changes. No compose file forwarded
  the CHANGELOG sections into the post-process container; once forwarded, cypher-shell would also
  have rejected the multi-line value and mis-decoded non-ASCII. The three compose files now forward
  `KG_RELEASE_HIGHLIGHTS` / `KG_RELEASE_BREAKING` / `KG_RELEASE_NOTES_URL`, `post-import.sh` runs
  cypher-shell under UTF-8 and escapes newlines, `/release-kg` sets the release URL and fails when
  a stamped section's length differs from the tagged CHANGELOG, and
  `.claude/skills/release-kg/restamp_release_notes.py` stamps an already-deployed release.
- **3,837 Cyanorak-only genes had no position or sequence.** Genes Cyanorak called and NCBI did
  not (MIT9313 517, MIT9303 504, WH8109 362, CC9311 339, MED4 96, …) had roles and clusters but no
  `contig` / `start` / `end` / `strand` or `sequence`, so `gene_neighbors` could not place them.
  Positions now come from Cyanorak, mapped onto the NCBI assembly, and the sequence from Cyanorak's
  translation; sequence coverage is 100% of genes. See
  `docs/kg-changes/cyanorak-coordinate-fallback.md`.
- **TCDB names.** Inline markup became spaces ("CO 2", "Na + " in 1,100 names and 930
  descriptions, so "CO2" found 2 of ~117 systems), and names were cut at an unclosed parenthesis or
  a bare `<` (MED4's urea system `3.A.1.4.4` read "The high-affinity ("; now "The high-affinity
  (<1 μM) urea porter"). Names are rebuilt from TCDB's pages.
- **Genes annotated with retired TCDB ids land on the ids TCDB moved them to** (e.g. 14 CorC genes
  `9.A.40.1.2` → `1.C.126.1.2`, 15 MipA / OmpV genes `9.B.99.1` → `1.B.93.1`), and the retired
  subtrees leave the graph.
- **`ClusteringAnalysis.omics_type` is never `''`.** Hackl 2023's 11 genomic-island analyses read
  `BIOINFORMATIC`.
- **`ControlledVocabulary` descriptions showed `^` for every apostrophe** (64 nodes); the texts are
  reworded.
- **`Gene_has_merops_family.qcov` is declared as a percent (0–100)**, its real scale; data
  unchanged.
- **A paperconfig with no supplementary tables lost its `Has_experiment` and
  `Tests_coculture_with` edges**; one organism listed under two spellings now gives one partner
  edge.
- **"Alteromonas mediterranea AltDE1" could resolve to AltDE** in organism-name lookups.
- **alpha.7's `Schema_info.git_sha` names the commit before the tag** (`6bf6e513`; tag `9a2c9610`,
  the trees differ only in `CHANGELOG.md`). `/release-kg` now stamps the tag's commit, and the
  published alpha.7 `metadata.json` carries the tag's SHA.

## [0.1.0-alpha.8] - 2026-11-01 [WITHDRAWN]

Withdrawn the same day and superseded by **0.1.0-alpha.9**, whose section carries every change
alpha.8 shipped (alpha.9 is described against alpha.7). alpha.8 shipped with
`Schema_info.release_highlights` / `release_breaking` null and its tag rebuilds that way; `/release-kg` skips it (`[tool.release-kg.withdrawn]` in `pyproject.toml`)
and `--bringup` refuses it. Do not deploy it.

## [0.1.0-alpha.7] - 2026-09-15

### Highlights

- **Seven papers from the GEO drop: RNA lifetimes, promoter architecture,
  genomic islands, and phage infection across three Synechococcus hosts.**
  You can now ask how long a MED4 transcript lives (genome-wide half-lives,
  Steglich 2010), whether a gene has mapped antisense or internal promoters
  (Voigt 2014 TSS scalars, MED4 + MIT9313), whether it sits inside a
  predicted genomic island (Hackl 2023, 11 Prochlorococcus strains), and how
  the same cyanophage (Syn9) rewires three different Synechococcus hosts
  side-by-side (Doron 2016; WH8109 newly onboarded for it) — plus MIT0604
  DNA-damage responses (mitomycin C / UV, Hackl 2023), MED4 diel
  light-perturbation responses (Johnson 2026b), and the full unfiltered
  he 2022 tables replacing 113-row significant-only subsets.
- **TCDB node names (T6).** 916 of the 1,515 `TcdbFamily` nodes rendered as
  their bare TC id — 60% of the transporter ontology was reachable only by
  exact id. Names are now scraped from tcdb.org into a committed
  `cache/data/tcdb/tcdb_names.json` (browse.php + one `result.php` page per
  kept family; 351 families, 0 failures) and folded in by step 6. Unnamed
  drops **916 → 487**, all genuinely unnamed upstream (482 subfamilies TCDB
  never named, 2 specificities, 3 retired families) — those keep the bare id
  by design (`t.name = t.tcdb_id` is the fallback marker). `tc_specificity`
  nodes gain a sparse 400-char `description` (284 nodes; `name` is the
  citation-stripped first sentence, 150-char capped); `tcdbFamilyFullText`
  now covers `name, tcdb_id, superfamily, description`, so "sugar porter" /
  "ammonia" searches reach transporter nodes for the first time. Two class
  names were wrong vs upstream and are fixed (`Channels/Pores`, `Accessory
  Factors Involved in Transport`); the hardcoded `_TC_CLASS_NAMES` table is
  deleted. New standalone scraper
  `multiomics_kg/download/scrape_tcdb_names.py` (resumable, 2.5 s cadence,
  scoped to kept families); step 6 warns with a top-up command when a strain
  onboarding introduces families the scrape hasn't covered. See
  `docs/kg-changes/tcdb-two-source-upgrade.md` ("Node names") and
  `docs/superpowers/specs/2026-08-12-tcdb-node-names-design.md`.

- **InterPro domains.** Every gene now carries direct InterProScan domain/family
  calls: ask "which InterPro entries does gene X have?", "which genes carry the
  RuBisCO large-subunit family?", or filter genes by protein domain — a
  method-independent cross-check on the existing eggNOG/Pfam annotations, with
  domain coordinates and member-DB evidence on each edge, and a curated
  description on every entry node (searchable full-text).
- **NCBIfam families — a new ontology.** Genes carry direct hits from NCBI's
  curated prokaryotic family HMMs (4,957 `NcbifamFamily` nodes, 67K edges,
  47K genes): function-precise identity ("catalase-peroxidase katG", not just
  "peroxidase domain"), comparable across all 42 strains on one library
  version. The katG Black-Queen check works at family level now: present in
  every Alteromonas, absent from every Prochlorococcus. NCBIfam product names
  and HAMAP descriptions also backfill gene naming where UniProt (which is
  removing most of our strains) goes dark.
- **InterPro now enriches gene function, with provenance.** InterPro domain/
  family calls feed each gene's GO, EC, CAZy and Pfam annotations (thousands of
  genes gain a first functional term), and every GO/EC/Pfam/CAZy edge now says
  *who* asserted it (`sources`) and *how strong* the claim is (`evidence`:
  curated vs domain-inferred). Ask "which genes have this EC — from curated
  sources only?" or tell a domain-inferred guess from a reviewed annotation.
- **Transporter substrates now say whether they can be trusted.** Every gene with
  a transporter call carries a `resolved` / `family_inferred` verdict, so you can
  tell "this gene moves nitrate" from "this gene is *some* ABC transporter, and
  ABC transporters collectively move 554 things". Substrate counts per metabolite
  and per gene were corrected to match, and every transported metabolite now
  reports how many distinct transporter systems move it.
- **What *Alteromonas* releases into the medium.** A new publication (Lu 2026)
  adds the EZ55 exudate proteome — which proteins are detected in the >50 kDa
  cell-free supernatant versus the matching whole-cell lysate, for the ancestral
  strain and two lineages evolved under elevated pCO₂. Ask which EZ55 proteins
  are exuded, and whether that set shifted with pCO₂ adaptation.
- **Proteases and their inhibitors are now classified.** Every strain's proteome
  was scanned against MEROPS, the authoritative peptidase classification: ask
  "which subtilisin-family (S08) peptidases does this Alteromonas carry?", count
  an organism's proteases honestly, or join with the signal-peptide and
  localization layers for secreted exoproteases. Each call says up front whether
  it is a real peptidase, a protease *inhibitor*, or a catalytically dead
  look-alike (`call_class`), so dead homologs never inflate protease counts.
- **Ask the graph what a filter accepts, instead of guessing.** Every value a
  property or edge can take — which "evidence" strengths are possible, which
  sources contributed an annotation, which categories a transporter's substrate
  breadth falls into — is now published as data in the graph itself, so a tool
  built against the KG can look the allowed values up rather than hard-coding a
  list that silently goes stale when the graph changes.
- **Heterotroph genes can now be found by JCVI functional role.** Every
  *Alteromonas*, *Shewanella*, *Pseudomonas*, *Ruegeria* … gene can be asked
  "what functional role is this?" in the same role vocabulary
  *Prochlorococcus* / *Synechococcus* already carried from Cyanorak — inferred
  from the gene's NCBIfam equivalog families via JCVI's frozen TIGRFAMs role
  archive. Roles also roll up: the two-level mainrole/subrole scheme that was
  buried inside compound names is now real hierarchy, so a genome can be
  summarised at "Energy metabolism" rather than only at its 100-odd subroles.
  Coverage on the inferred side is thinner than curated Cyanorak coverage, so
  enrichment over roles needs a per-organism background of genes that have a
  role at all.

### Breaking

- **`evidence` on eggNOG-only GO / EC / Pfam / CAZy edges is now `family_inferred`, not
  `curated`** (explorer docs review DOC-001). The shared ladder has always defined
  `family_inferred` as orthology transfer, and KO / COG / TCDB edges already said so — but the six
  merge-derived edge types defaulted untouched tokens to `curated` and counted `eggnog` as a
  curated source, so `evidence = 'curated'` meant "curated *or* eggNOG-transferred" there. Expected
  movement on the 2026-08-29 build: GO-BP −434K, GO-MF −180K, GO-CC −100K, EC −11.7K, Pfam −24.7K,
  CAZy −744 (eggNOG-only) plus the `['eggnog','interproscan']` pairs on EC / CAZy / GO (a
  key-alignment artefact made the same pair read `signature` on Pfam and `curated` on CAZy; Pfam
  keeps `signature`, the others become `family_inferred`). `evidence_score` on those edges drops by
  one signal (the "curated or signature" +1). Curated-source edges (`ncbi` / `cyanorak` / `uniprot`
  in `sources`) are unchanged. `Gene_has_pfam.evidence` gains `family_inferred`. The rung is now
  derived from `sources` at build time (`annotation_provenance.derive_evidence`), so no
  `prepare_data` rerun is needed. Verify: `MATCH ()-[r]->() WHERE r.sources = ['eggnog'] AND
  r.evidence = 'curated' RETURN count(r)` → 0.
- **`KeggTerm.is_uninformative` now also flags 11 KEGG global / overview maps** (DOC-002):
  `ko01100` Metabolic pathways, `ko01110`, `ko01120`, `ko01200`, `ko01210`, `ko01212`, `ko01220`,
  `ko01230`, `ko01232`, `ko01240`, `ko01250` — parentless pathway-level nodes that are unions of other
  pathways, the standard KEGG-ORA exclusion. The two other parentless maps, `ko01310` Nitrogen cycle
  (16 KOs ⊂ `ko00910`) and `ko01320` Sulfur cycle (22 KOs), are narrow subsets, not unions, and stay
  informative. Any `informative_only`
  consumer now drops them; `annotation_state` is unaffected (the `kegg` bucket reads KO edges).
- **`KeggTerm.direct_gene_count` is omitted on pathway / subcategory / category nodes** (DOC-006):
  genes attach to KOs only, so it was a constant 0 on 499 nodes; now absent, matching
  BriteCategory / PfamClan. Use `gene_count` (subtree) on those levels.
- **`Experiment.compartment` closed vocabulary shrinks to `whole_cell | vesicle | exoproteome |
  extracellular`** (DOC-004): `spent_medium` and `lysate` were declared but never emitted on any
  label; `COMPARTMENTS` and the paperconfig validator reject them until a paper re-adds them.

- **`TigrRole` is now two-level (114 → 136 nodes), and `Gene_has_tigr_role`
  spans all 43 organisms instead of 22.** `level` is no longer `0` everywhere:
  existing role nodes keep their ids and compound names but become `level = 1`
  with the new `level_kind = 'tigr_subrole'` (115 subroles, 3 of them new from
  inference), and 19 new mainrole nodes (`tigr.role:<slug>`, `level = 0`,
  `level_kind = 'tigr_mainrole'`) sit above
  them via the new `Tigr_role_is_a_tigr_role`. **`gene_count` on the new
  mainrole nodes is a subtree count** (subrole counts are unchanged in
  meaning) — do not mix levels in one over-representation analysis.
  `Gene_has_tigr_role` grows 49,213 → 65,542 edges (16,329 inferred-only +
  9,640 corroborated merges) as equivalog-family-inferred
  edges join the curated Cyanorak ones: **`sources` may now be
  `['cyanorak', 'interproscan']`, so filter with `'cyanorak' IN r.sources`,
  never list equality**, and `evidence` gains `family_inferred` alongside
  `curated`. `gene_category` changes on ~720 genes — `Unknown` → a real
  category only, never a category → a different one. `annotation_quality` /
  `annotation_state` are unaffected (measured: 0 genes move).
  See `docs/kg-changes/tigr-role-bridge.md`.
- **`Gene.tcdb_family_count` now counts most-specific attachments only** (explorer ask
  `2026-08-29-gene-overview-family-counts-asks.md`). It counted every `Gene_has_tcdb_family` edge,
  including ancestors carrying `attachment_depth = 'superseded'` because the same gene is attached
  to a descendant — over-reading 7,045 genes (PMM0392 8 → 7). Now the same deepest-attachment
  projection as `transported_metabolite_count` / `Metabolite.transporter_gene_count`; still not
  tier-gated. `cazy_family_count` / `merops_family_count` unchanged. New invariant:
  `tcdb_family_count > 0 ⟺ transport_substrate_resolution IS NOT NULL`.

- **~423 `ncbigene:` Gene nodes disappear and 359 expression/metric rows move to a different
  gene id** (position-fallback rewrite in step 0, see *Fixed*). Each vanished node was a
  Cyanorak-only shadow of an NCBI gene (no coordinates, no protein, no eggNOG/InterPro) — e.g.
  MIT9313 `PMT0040` → now `PMT_0040`, MED4 `PMM0624` → `TX50_RS09915`, WH7803 `SynWH7803_1285`
  → `SYNWH7803_RS12825`; the old tag survives in `old_locus_tags` / `all_identifiers`, so
  `resolve_gene` still finds it. Rows that moved: Aharonovich 2016 MIT9313 (80), Hackl 2023
  MIT0604 (72), Doron 2016 WH7803/WH8102/WH8109 (59), tolonen 2006 (47), Voigt 2014 (34), 22
  more papers with ≤ 10 each; 0 rows lost. Cached gene ids from earlier releases for those
  shadow nodes no longer resolve as node ids.

- **The last eight `"true"`/`"false"` string properties are now named pairs (house rule R5).**
  `Experiment.is_time_course` → `time_course | single_time_point`; `Experiment.reports_fold_change` →
  `fold_change | no_fold_change`; `DerivedMetric.rankable` / `MetaboliteAssay.rankable` →
  `rankable | not_rankable`; `DerivedMetric.has_p_value` → `p_value | no_p_value`;
  `Derived_metric_quantifies_gene.significant` → `significant | not_significant`;
  `Derived_metric_flags_gene.value` → `flagged | not_flagged`; `Assay_flags_metabolite.flag_value`
  → `detected | not_detected` (this one was never declared in the vocabulary). Property names
  unchanged; paperconfigs unchanged (adapters map the author-facing `"true"`/`"false"`).
  Any Cypher comparing against `'true'`/`'false'` on these returns nothing. `bool_string` is no
  longer an admissible vocabulary `value_type`. See `docs/kg-changes/two-state-strings.md`.
- **Treatment organism *Meiothermus ruber* had NCBI taxid 1299 — which is *Deinococcus
  radiodurans*.** Corrected to 277, so its node id moves `ncbitaxon:1299` → `ncbitaxon:277`
  (Bernstein 2017 `Tests_coculture_with` edges retarget with it).

- **UniProt `Protein` nodes are now restricted to proteins linkable to one of
  our assemblies — ~14.3K nodes disappear (67,024 → 52,735 on the offline dry
  run).** UniProt is queried per taxid, and a taxid can be species-level
  (28108 = every *Alteromonas macleodii* isolate UniProt knows) or backed by a
  different annotation build than our RefSeq download. Those proteins were
  never ours; they sat in the graph as orphans with no organism and no gene.
  A protein is kept iff it joins by RefSeq WP_, by locus tag, or belongs to the
  assembly's own UniProt proteome. `uniprot:` ids of dropped proteins no longer
  resolve. Details: `plans/orphan_proteins.md`.

- **`InterproEntry.gene_count` is now SUBTREE, not DIRECT** (KG-SYNC-005, ONT-009) — the same
  semantics as every other hierarchical ontology. The old direct number lives on the new
  `direct_gene_count` (also added to TcdbFamily / CazyFamily / MeropsFamily and the newly counted
  GO / EC / KEGG / CyanorakRole nodes). ORA over InterPro must read `direct_gene_count`.
- **`Gene_has_ncbifam_family.score` → `bit_score`** (ONT-011; `score` is PSORTb's unrelated
  confidence scale) and **`MeropsFamily.family_type` → `family_class`** (ONT-012, R1b collision
  with `NcbifamFamily.family_type`). Both ontologies are unreleased.
- `Gene_has_ncbifam_family.match_count` struck from the contract — it was documented but never emitted.


- **`Gene_has_interpro_entry` no longer carries `score`.** Member-DB scores are
  incomparable scales (HMMER bits vs HAMAP/PROSITE profile units), so the old
  max-across-libraries value was meaningless whenever two libraries were
  involved. The edge now carries `evalue` (best/min, nullable) + new
  `evalue_library` (which member DB produced it); cross-library confidence is
  `size(libraries)` / `match_count`, by counting not arithmetic.
  `Gene_has_ncbifam_family` (single library, homogeneous HMMER scale) keeps
  both `evalue` and `score`.
- **`annotation_state` semantics tightened.** The quality source buckets grew
  8 → 9 (`ncbifam` added; deliberately NO `interpro` bucket — it is a conduit
  routing evidence into the go/ec/pfam/cazy buckets, and counting it would
  double-count the same HMM hit). `has_any_edge` now includes
  `Gene_has_interpro_entry` + `Gene_has_ncbifam_family`, so 420 genes whose
  only annotation was an InterPro/NCBIfam edge moved `no_evidence` →
  `catch_all_only` (they were misread before); ~184 more climbed into
  informative states via the new bucket. Whole-KG: `no_evidence` 12,481 →
  12,061, `catch_all_only` 5,752 → 5,988.
- **`<strain>.interproscan.calls.json` format changed completely** (faceted:
  per-member-DB `libraries` facets + `interpro_entries` rollups + attributed
  `go_terms`; no `matches[]` list, no pathways) and the per-strain
  `entry_xrefs.json` sidecars were **deleted** (the central
  `interpro_reference.json` replaces them). Any external consumer of the old
  artifact shape must migrate.
- **The catalysis-arm metabolite counts are split out AND renamed** (arm split
  2026-08-12; renames 2026-08-19, KG-SYNC-001): `Gene.metabolite_count` →
  `Gene.catalyzed_metabolite_count`, `OrganismTaxon.metabolite_count` →
  `OrganismTaxon.catalyzed_metabolite_count`, `Metabolite.gene_count` →
  `Metabolite.catalyst_gene_count`; the bare names are retired on these three
  labels (absent, not aliased). The old union previously mixed a p90-of-11
  catalysis signal with a p90-of-554 transport one; 23,137 genes had transport
  evidence only, so their number was entirely the inflated arm. The transport
  arm lives in `transported_metabolite_count` (`Gene`, `OrganismTaxon`) and
  `transporter_gene_count` (`Metabolite`). The renames make every stale reader
  of the narrowed counts fail loudly (null) instead of silently getting the
  narrowed number, and end the overloading of `metabolite_count` (the measured
  metabolomics concept keeps that name on `Publication`/`Experiment`). Readers
  wanting the old union must now add the two arms.
- **`Metabolite.transporter_count` changed definition** from "distinct
  `tc_specificity` nodes" to "distinct transporter systems at maximal depth". It
  was reading 0 for 83% of transported metabolites, so any `transporter_count > 0`
  filter was silently excluding most of them.
- **Substrate queries must use `Tcdb_family_transports_metabolite.substrate_depth
  = 'most_specific'`**, not `level_kind = 'tc_specificity'` — the latter now matches
  only 466 of 11,263 substrate edges.
- **Controlled-vocabulary alignment pass** (`docs/kg-changes/vocabulary-contract.md`).
  `TcdbFamily.is_promiscuous` and `InterproEntry.is_promiscuous` are **deleted** — both
  only ever restated a threshold over a count the node already publishes
  (`level >= 2 AND metabolite_count >= 50`, `gene_count >= 1000` respectively); query
  the predicate directly instead. `evidence_score` is now a **float in `[0,1]`** (was
  int 0–3) on every gene→ontology annotation edge, with paired `signal_count` /
  `signals` so `round(score × signal_count)` recovers the old integer.
  `Gene_has_tcdb_family.tcdb_evidence_score` is renamed `evidence_score` (also now
  float `[0,1]`, was int 0–5) and `Gene.tcdb_best_evidence_score` is renamed
  `tcdb_evidence_score_max`; its three component booleans
  (`agrees_across_sources`/`pfam_corroborated`/`go_corroborated`) are renamed
  `source_agreement`/`pfam_support`/`go_support` and are now meaningful-pair strings,
  not native `bool`. `Tcdb_family_transports_metabolite.substrate_depth` values rename
  `deepest`/`ancestor` → `most_specific`/`inherited`. `sources` values rename
  `interpro` → `interproscan` and `diamond` → `tcdb_diamond` (every value is now the
  `id` of a `DataSource` node). The Layer-A router edges
  (`Interpro_entry_related_to_ec_number` / `_cazy_family`) lose their `ambiguous`
  (native `bool`, uniformly `false` in every shipped build — BioCypher never
  round-trips adapter-emitted `bool`) and `source_db` (a hardcoded literal) properties
  entirely; they now carry no properties. See the doc for full derivation recipes and
  a migration checklist.
- **The Lu EZ55 exudate study moved from its bioRxiv preprint to the published
  AEM paper, and every node id it owns changed with it.** alpha.5 and alpha.6
  shipped it as `Lu 2025` / `10.1101/2025.05.28.656624`; it is now `Lu 2026` /
  `10.1128/aem.00798-26`. Because `Publication`, `Experiment`
  (`{doi}_{experiment_key}`) and `DerivedMetric` ids are all DOI-derived, the
  old ids no longer resolve — anything pinned to them returns empty rather than
  stale. The two **numeric** metric types the preprint reported
  (`exoproteome_detection_replicates`, `whole_cell_detection_replicates`:
  detection counts 0–3 across the three LTPE strains) are **removed from
  `KNOWN_METRIC_TYPES`** and replaced by 6 **boolean** per-strain detection
  metrics, so the same evidence is now queried as presence/absence per named
  lineage instead of a count. A `metric_type` filter on either old name now
  matches nothing.

### Data

- **Bernstein 2017** — the coculture partner's `treatment_taxid` corrected 1299 (*Deinococcus
  radiodurans*) → 277 (*Meiothermus ruber*). The sequenced isolate MruberA (`GCF_000836395.1`,
  taxid 172827) is *Meiothermus taiwanensis* in NCBI and UniProt; `preferred_name` deliberately
  keeps the paper's *Meiothermus ruber*, and both nodes now carry
  `name_synonyms = ['Meiothermus taiwanensis']` + a `taxonomy_note`.

- **Bernstein 2017 (10.1128/mSystems.00181-16) treatment/background
  relabelled.** The KG asserted `treatment_type: [coculture, light]`,
  `background_factors: []` on the BP-1 / *M. ruber* experiment and
  `treatment_type: [coculture]`, `background_factors: []` on all four
  clustering analyses. The paper manipulates three variables — partnership
  (axenic vs binary), irradiance, and dissolved-O₂ tension — while every
  clustered sample is in binary coculture — and only the coculture samples
  are wired into the KG. Now: experiment `treatment_type: [light, oxygen]`,
  `background_factors: [coculture]` (`treatment_organism` still drives
  `Tests_coculture_with`); light clusters
  `treatment_type: [light]`, `background_factors: [coculture]`; oxygen
  clusters `treatment_type: [oxygen]`, `background_factors: [coculture,
  light]` (held at high light). `oxygen` is a new `Experiment.treatment_type`
  vocabulary value (`config/controlled_vocabularies.yaml`, validator,
  kg_validity, CLAUDE.md) — the first pO₂ perturbation in the KG.
- **Characterization studies now carry a non-empty `treatment_type`.** A
  non-empty list is the explorer's "this is a real experiment" indicator, so
  instead of `[]` they name what was measured: Steglich 2010 → `rna_decay`
  (experiment + decay clusters), Voigt 2014 → `tss_mapping` (MED4 + MIT9313),
  Hackl 2023 genomic islands (11 `ClusteringAnalysis`) → `genomic_analysis`.
  Three new closed-vocabulary values; `Experiment.treatment_type` and
  `.background_factors` declare `min_size: 1` (new vocabulary key, asserted
  generically on the live graph). The denormalized copies on
  `ClusteringAnalysis` / `DerivedMetric` / `MetaboliteAssay` get their own six
  `ControlledVocabulary` entries (`min_size: 1` except
  `ClusteringAnalysis.background_factors`, where `[]` is legal).

- **GEO processed-supplements drop (2026-08-19 pass)** — seven papers wired or
  upgraded from the staged GEO/journal files (branch
  `data/geo-processed-supplements`; plan `plans/geo_paperconfig_updates.md`;
  deferred arms filed in `plans/backlog.md` under "GEO processed-supplements
  drop"). Individual papers below.
- **Steglich 2010** (new publication, `10.1186/gb-2010-11-5-r54`) — MED4
  genome-wide mRNA half-lives from rifampicin transcription arrest
  (microarray). One Experiment (`treatment_type: []` — rifampicin is the
  measurement method, not a perturbation), 3 numeric DerivedMetrics
  (`rna_half_life_min`, `rna_decay_time_min` — the paper's 'decay rate' is a decay TIME, min per twofold decrease — `expression_at_t0_log2`) + an `expressed_above_background` reliability flag
  over 2,043 features at 94.5% resolution (1,930 genes), plus 12 Mfuzz
  decay-pattern GeneClusters (1,102 clustered rows, 1,010 resolved; new
  `cluster_type: decay_pattern`).
- **Voigt 2014** (new publication, `10.1038/ismej.2014.57`) — MED4 + MIT9313
  transcriptome-architecture (TSS) maps reduced to per-gene routing scalars.
  2 Experiments, 10 DerivedMetrics (5 per strain: `has_primary_tss`,
  `antisense_tss_count`, `internal_tss_count`, `minus10_element_score`,
  `tss_distance_to_cds`); MED4 1,775 genes / MIT9313 2,548 genes from
  4,190 / 8,746 TSS rows, 99.8% resolution of ID-bearing rows. Deliberately
  NOT the paper's TSS/UTR/operon/ncRNA catalogue (no schema slot; Tier 3).
- **Doron 2016** (new publication, `10.1038/ismej.2015.210`) — cyanophage
  Syn9 infection microarray time courses on THREE Synechococcus hosts
  (WH7803, WH8102, freshly onboarded WH8109). 3 viral Experiments x 7
  timepoints over 0-4 h = 21 analyses; ~7.6K resolved host rows per-timepoint
  (97.9% / 97.1% / 93.9% per host); 232 Syn9 phage probes per file dropped
  (no Gene nodes). limma's omnibus series-level `adj.P.Val` rides only on
  each terminal 4 h analysis (decision D7(a)) — earlier timepoints carry
  log-ratios with null adjusted_p_value.
- **Hackl 2023** (new publication, `10.1016/j.cell.2022.12.006`) — two
  independent layers: (1) predicted genomic islands as `gene_clusters`
  across 11 Prochlorococcus strains (139 islands with genes, 6,003
  membership rows, 100% resolved; membership by coordinate containment,
  frames verified vs mmc1; MIT1327 excluded pending coordinate remap;
  explicitly NOT a core/flexible label, decision D6); (2) MIT0604
  mitomycin-C / UV DNA-damage RNA-seq — 3 Experiments (MMC vs control
  [chemical], UV vs control [light], MMC vs UV with the UV arm as stated
  control), unfiltered DESeq2 tables (2,047 rows each) at 97.9% resolution
  via a generated `CK_Pro_` prefix id_translation. Antisense arm deferred
  (D8). First emitter of `treatment_type: chemical`.
- **Johnson 2026b** (new publication, `10.64898/2026.04.15.718746`,
  GSE314951) — MED4 diel light-perturbation DE from the PNNL iModulon
  preprint: dark shift during the light period (2 h / 4 h) and light
  exposure during the dark period (diel hours 14 / 16), 2 Experiments,
  4 analyses, 1,920 rows each at 97.8% resolution. Directory renamed from
  `johnson 2026 a/`; the triage doc's attribution of GSE314951 to the
  whole-cell-modeling preprint `2026.01.21.700212` was corrected (F8).
  iModulon memberships, diel cosinor metrics, and module-activity layers
  deferred (`plans/backlog.md`, D5).
- **he 2022 — DE source replaced with the full GEO tables** (correction).
  The KG previously carried only the paper's "highly DE" supplementary
  subsets (MED4 31 rows, NATL1A 82 rows, `significant_only`); it now
  carries the full `GSE195946_Group_*_DE_anno` tables (MED4 2,042 /
  NATL1A 2,239 rows, `all_detected_genes`, real FDR as adjusted p).
  Unblocked by the B1 placeholder-merge fix (`a84db12b`).
- **Huang 2020** (new publication, `10.1002/mbo3.1150`) — WH7803 cyanophage
  S-SBP1 infection RNA-seq, 5 timepoints (15 min - 7 h) vs the 30-min
  control, ~2,528 rows per contrast. Raw p carried in the adjusted-p slot
  per the documented precedent (source reports unadjusted p only).
- **Synechococcus WH8109 onboarded** (`GCF_000161795.2`, taxid 166314,
  Cyanorak `Syn_WH8109`, sub-cluster 5.1
  clade II, complete genome NZ_CP006882) — third Doron 2016 host; canonical
  locus tags are natively the array's `Syncc8109_*` form. Full per-strain
  tool suite run at onboarding. Organism totals: 8 Synechococcus-clade
  strains, 48 OrganismTaxon nodes (41 genome strains).
- **Wang 2014 / Thompson 2016 — B1 correction propagated** (correction).
  The a84db12b placeholder fix re-resolved MED4-dependent papers: Wang 2014
  drops 97 false gene resolutions (RNA/asRNA features with `--` locus tags
  that the old runaway merge had attached to real genes — each was a
  factually wrong expression edge); Thompson 2016 similarly drops `RNA_15`.
- **Lu 2026** (new publication, `10.1128/aem.00798-26`) — *Alteromonas macleodii*
  EZ55 exudate proteomics. Two `compartment` experiments over the same cultures:
  the >50 kDa cell-free supernatant (EV-enriched exudate, `omics_type:
  EXOPROTEOMICS`, `compartment: exoproteome`) and the matching crude cell lysate
  (`PROTEOMICS`, `whole_cell`). Table S1 is a detection table, not a fold-change
  table, so it is wired as two `derived_metrics_table` entries carrying **6
  boolean DerivedMetrics** over 602 proteins — presence/absence in each
  compartment for each of the three LTPE strains (LTPE26 ancestor, LTPE397 and
  LTPE403 evolved 500 generations at 400 / 800 ppm pCO₂; distinct evolved
  lineages, not replicates). **Supersedes the bioRxiv preprint of the same
  study**, which shipped in alpha.5 and alpha.6 as `Lu 2025`
  (`10.1101/2025.05.28.656624`) and is now de-registered — see `### Breaking`.
  The registered-paper count is therefore unchanged at 36. Note the current
  `Lu 2025` directory is **a different paper** (ISME `10.1093/ismejo/wrae259`,
  the same group's pCO₂ coevolution survey): `48ca7103` reused the path after
  the preprint was renamed away. It is staged, not registered.
- **Weissberg 2025** — 4 new RNA-seq contrasts wired onto the existing
  experiments: HOT1A3 coculture-with-MED4 vs axenic at day 18 and day 31,
  MED4 long-term starvation (days 60 + 89 vs log-exponential day 7), and MED4
  coculture-with-HOT1A3 vs axenic at day 18. All resolve via `locus_tag_ncbi`.
- **Per-strain tool artifacts regenerated across all 42 strains** — InterProScan
  re-run with `--goterms --pathways` enabled by default, and the TCDB
  `calls.json` regenerated without derived fields. Artifact refreshes only; the
  schema-side consequences are in `### Added

- Gene-ID resolution: `heuristic_multi:<col>` (heuristic candidates such as `AAV93747` → `.1`
  now also match Tier-2 singletons), `multi_named:<col>` (an ambiguous symbol resolves to the one
  gene that carries it as `gene_name` over synonym-only claimants), a `gene-`/`cds-`/`rna-`
  prefix heuristic, and a `[RUNAWAY]` guard in `gene_id_mapping_report.json`
  (`tier1_count_median` / `tier1_count_max` / `runaway_genes`).

- First relationship-property indexes: `evidence` + `evidence_score` on the three GO edge types and
  `Gene_has_pfam`, `evidence` on `Gene_has_interpro_entry` (explorer HO-003; the trust filters over the
  >100K-edge types). `sources` stays unindexed (list property).

- `OrganismTaxon.name_synonyms` (str[], sparse) + `OrganismTaxon.taxonomy_note` (str, sparse), fed
  by two new optional registry columns in `cyanobacteria_genomes.csv` / `treatment_organisms.csv`,
  and a new full-text index `organismTaxonFullText` (preferred_name, organism_name, strain_name,
  species, name_synonyms, taxonomy_note) so a search for a reclassified species name finds the node.

- **Organism annotation-capability rollups (KG-SYNC-006 ORG-001).** Four
  dense post-import `OrganismTaxon` ints — `peptidase_gene_count`,
  `nonpeptidase_homolog_gene_count`, `interpro_gene_count`,
  `ncbifam_gene_count` — distinct genes per organism scoped by
  `Gene_belongs_to_organism`, so the explorer's `list_organisms` can answer
  "which organisms are protease-rich / have thin domain coverage" from a flat
  node scan. Registered as `ControlledVocabulary` entries.
- **`ClusteringAnalysis.cluster_type` is now a registered closed vocabulary**
  (6 values; the GEO pass added `decay_pattern` and `genomic_island`).
- **`controlled_vocabularies_hash` recipe documented** in
  `docs/kg-changes/vocabulary-contract.md` (what is hashed, what is not, and
  the rebuild-stability guarantee) so consumers can pin the string.
- **`/release-kg` enforces and publishes the vocabulary contract.** Phase 5
  recomputes the hash from the tag checkout and dies when the staged
  `Schema_info.controlled_vocabularies_hash` is null or differs (alpha-color
  build checked the same way); `metadata.json` gains a
  `controlled_vocabularies` manifest (`hash`, `entry_count`, `entry_ids`); the
  "What changed since kg-X" notes block reports hash moves with added/removed
  entry ids; preflight warns when `config/controlled_vocabularies.yaml`
  changed since the last tag without a CHANGELOG mention.
- **`/release-kg <version> --bringup --target local`** — stand up an
  already-published release on a new machine (release port, auth on, shared
  `explorer` login) without cutting, tagging or publishing: clone the tag,
  rebuild via the blue/green alpha deploy, then refuse to call it the release
  unless the rebuilt `Schema_info` reproduces the release's `metadata.json`
  (headline counts, vocabulary hash, git SHA). No MNX / eggNOG / API keys
  needed — every build input is committed at the tag.

- **Uniform annotation-trust surface (KG-SYNC-005).** `sources` + `evidence` on all 14
  gene→ontology edge types (was 7 / 6): KO, COG, CyanorakRole, TigrRole, InterPro, NCBIfam,
  MEROPS gain constant `sources`; `evidence` gains the rung **`homology`** (direct sequence hit
  vs. a curated reference DB — diamond TCDB/MEROPS; strength within it = `tier`) on the shared
  ladder `curated > signature > homology > family_inferred > domain_inferred`. New:
  `Gene_has_merops_family.evidence_score` (2 signals) + sparse `Gene.merops_evidence_score_max`;
  `Gene_has_tcdb_family.attachment_depth` (`most_specific | superseded`, read by the three
  transport-arm rollups); `gene_count` / `organism_count` on every ontology label (GO×3 via
  `is_a ∪ part_of`, EC, KEGG all levels, CyanorakRole, Pfam, PfamClan, TigrRole, COG) with
  `direct_gene_count` on the hierarchical ones; `MeropsFamily.peptidase_organism_count`;
  `NcbifamFamily.family_type = 'retired'` on the 10 retired nodes; ~50 `ControlledVocabulary`
  entries incl. the numeric edge props. `docs/kg-changes/annotation-trust-surface.md`.
` (InterPro two-layer integration,
  TCDB two-source upgrade).
- **biller 2016 — corrected contrast semantics on the two MIT1002 experiments**
  (filed against this repo by the downstream `multiomics_analysis` consumer,
  ticket 3). Both are *within-coculture* time contrasts
  (24 h and 48 h vs 12 h after addition), but `control` read
  "Co-culture with *Prochlorococcus* NATL2A", dropping the reference timepoint —
  a reader querying the KG alone misread the denominator as a generic coculture
  state or as t0. The 12 h reference is restored, and `experimental_context`
  now records it (indexed in `experimentFullText`, so it is searchable rather
  than recoverable only from the ingestion config). `coculture` also moves from
  `treatment_type` to `background_factors` and the treatment becomes
  `growth_phase`: the study has no axenic *Alteromonas* arm, so a
  `treatment_type = coculture` filter was surfacing two experiments with no
  coculture-vs-axenic handle at all. **`Tests_coculture_with` and
  `coculture_partner` are unaffected** — both are gated on `treatment_organism`.
  A sweep of all 36 registered paperconfigs / 174 experiments found no other
  collapsed time-contrast reference. `validate_paperconfig.py` now accepts a partner
  organism in either `treatment_type` or `background_factors` and warns only
  when it is accounted for in neither.

### Added

- **Presence markers declared in the vocabulary contract.** `is_uninformative`
  (9 ontology labels) and GO `level_is_best_effort` (3 labels) — the two
  sentinel-or-absent `'true'` flags R5 had exempted in prose — now have
  `ControlledVocabulary` entries (12, closed, `sparse`, single value `'true'`,
  with a `value_descriptions` line stating that absence is the negative
  state). The loader refuses a `'true'`-only entry that is not `sparse`, so a
  dense stringified bool cannot be declared. Property names and values are
  unchanged — nothing for consumers to do; `Schema_info.controlled_vocabularies_hash`
  changes. Closes the `plans/backlog.md` "two `'true'`-only markers" item
  (declare, not convert: conversion would write a value onto ~100K terms to
  say nothing and break the explorer's `coalesce(t.is_uninformative,'') <> 'true'`
  filter for no consumer gain).

- **`TigrRole` hierarchy + NCBIfam role bridge + inferred gene roles.**
  New `Tigr_role_is_a_tigr_role` (subrole → mainrole, one parent each; Cyanorak-only
  codes with no `" / "` in their description stay level-0 roots). New bridge edge
  **`Ncbifam_family_has_tigr_role`** (NcbifamFamily → TigrRole, ~1.9K edges, `TIGR*`
  families only, **no properties**, one per (family, role); dangling-proofed by an
  injected `tigr_role_node_ids` set, TCDB `pfam_node_ids` contract) carrying JCVI's
  frozen TIGRFAMs 15.0 assignments — the role metadata NCBI dropped when it absorbed
  TIGRFAMs into NCBIfam (`hmm_PGAP.tsv` has no role column). New **equivalog-gated
  inferred `Gene_has_tigr_role`** edges (`sources: ['interproscan']`,
  `evidence: 'family_inferred'`): only `family_type = 'equivalog'` families transfer a
  role to a gene, and a curated Cyanorak edge naming the same role **merges
  adapter-side into one edge** (`sources` union, `evidence: 'curated'`) because both
  use the id `{locus_tag}-tigrrole-{code}`; disagreements stay as two edges. New
  `[tigr_role_inferred] <Main> / <Sub>` lines in `alternate_functional_descriptions`
  (deduped against the curated `[tigr_role]` text), making ~13.7K heterotroph genes
  role-searchable via `geneFullText`. New `gene_category` priority 4 — Cyanorak role →
  Cyanorak TIGR role → COG → NCBIfam-bridged TIGR role — **fill-only**, so the 7,837
  TIGR-vs-COG disagreements produce zero churn. New post-import
  `TigrRole.ncbifam_family_count` plus subtree `gene_count` / `direct_gene_count` /
  `organism_count` (CyanorakRole pattern), indexes `tigr_role_level_idx` /
  `tigr_role_level_kind_idx`, and three junk **mainrole** nodes
  (`hypothetical_proteins`, `unknown_function`, `unclassified`) added to the F1.1
  `is_uninformative` list. New committed step-9 artefact
  `cache/data/ncbifam/tigr_roles.json` (116 named roles / 19 mainroles / 2,862
  role-bearing families, 294 of them multi-role; unnamed role `719` excluded;
  outage-tolerant reuse of the committed file, TCDB precedent) and shared gate/naming
  helpers in `multiomics_kg/utils/tigr_roles.py`. New vocabulary entry
  `TigrRole.level_kind`; `Gene_has_tigr_role.sources` / `.evidence` value sets widened.
  See `docs/kg-changes/tigr-role-bridge.md`.
- **Per-value descriptions on the trust vocabularies (explorer B1).** 39 of
  the 122 `ControlledVocabulary` nodes — every `evidence` and `sources` edge
  vocabulary plus `call_class`, `best_hit_kind`, `attachment_depth`,
  `substrate_depth`, `pfam_support`, `go_support`, `source_agreement`,
  `detection_status`, `table_scope`, `annotation_state` — now carry a sparse
  `value_descriptions: str[]` of `"<value>: <one line>"` elements in `values`
  order (split on the first `: `). Declared as an optional
  `value_descriptions` map in `config/controlled_vocabularies.yaml`; the loader
  rejects a described value that is not declared and a closed vocabulary that
  describes only some of its values. Not part of `controlled_vocabularies_hash`
  (wording may improve without a re-pin — hash unchanged, `sha256:d7191e2a…`).
  A unit test pins every described `sources` value to a `logical_sources` id in
  `config/gene_annotations_config.yaml` so the two files cannot drift.

- **Annotation-state distribution baseline tool.**
  `tests/kg_validity/capture_annotation_state.py` (`--save` / `--compare`,
  omics-edge-snapshot pattern) captures the Gene `annotation_state` /
  `annotation_quality` / `annotation_types` / `informative_annotation_types`
  distributions (global + per-organism) into the committed
  `annotation_state_baseline.json`, so bucket-movement claims across rebuilds
  (e.g. the 2026-08-17 has_any_edge fix's −420 no_evidence) are reproducible
  from artifacts. First baseline captured from the 2026-08-18 build: 124,751
  genes — no_evidence 12,061 (9.7%) / catch_all_only 5,988 (4.8%) /
  informative_single 12,642 (10.1%) / informative_multi 94,060 (75.4%).
- **Live annotation-state invariant tests**
  (`tests/kg_validity/test_annotation_state.py`, `@pytest.mark.kg`): valid
  enum coverage on every gene, state ↔ quality 1:1 correspondence, state vs
  bucket count recomputed from `informative_annotation_types` +
  `gene_category`, and the has_any_edge contract in both directions — the
  test shape that would have caught the 2026-08-17 InterPro/NCBIfam-only
  no_evidence miscount before it shipped. Complements the distribution
  baseline (invariants fail loudly; distributions only shift).
- **`ControlledVocabulary` nodes — the value sets a property or edge can take,
  published as data** (design
  `docs/superpowers/specs/2026-08-16-vocabulary-contract-design.md`, consumer doc
  `docs/kg-changes/vocabulary-contract.md`). One node per (label-or-edge-type,
  property) pair — `applies_to`, `property`, `value_type`, `closed`, `values`,
  `description`, plus sparse `min_value`/`max_value`/`signal_count`/`signals` for
  numeric/score vocabularies — sourced from `config/controlled_vocabularies.yaml`
  (THE source of truth) via `multiomics_kg/utils/controlled_vocab.py` and emitted
  by the node-only `controlled_vocabulary_adapter.py` (`DataSource`-adapter
  pattern). A four-gate test suite (adapter unit checks, `--test`-build CSV
  scan, `slow`-build CSV scan, live-graph) checks that no `closed` vocabulary
  ever emits an undeclared value; the loader's `VOCAB.check()` is wired into
  only one adapter (`tcdb_adapter.py`) today, so this is a detection net across
  test runs, not a build-time guard on every emitter. The reverse
  direction — everything declared was actually observed — is a separate,
  opt-in coverage check (`exhaustive: true`).
  `Schema_info.controlled_vocabularies_hash` (sha256 over the emitted set) lets a
  consumer detect drift between releases instead of discovering it through a
  wrong answer. Five house rules now govern every vocabulary the KG ships: **R1**
  lowercase `snake_case` for KG-minted values, external database terms preserved
  verbatim; **R1b** namespace a value only when it collides across labels; **R2**
  every `sources` value joins a `DataSource` node via `id = 'data_source:' + value`; **R3** don't materialize a
  threshold over an already-stored count; **R4** one score name per concept, on
  one `[0,1]` float scale. **R5 — no native `bool`.** A two-state fact is now
  required to be a categorical string naming both states meaningfully (the
  existing `OrthologGroup.has_cross_genus_members: cross_genus | single_genus`
  is the precedent), because BioCypher does not round-trip adapter-emitted
  `bool` — the one place it shipped was silently `false` on every edge in every
  build ever deployed. `value_type` in the contract admits `string`,
  `string_array`, `float`, `int`, `bool_string`, never `bool`.
- **MEROPS peptidase ontology** (merops-diamond Phase 2; design
  `docs/superpowers/specs/2026-08-17-merops-kg-integration-design.md`, release
  notes `docs/kg-changes/merops-extension.md`). 155 `MeropsFamily` nodes
  (clan → family → subfamily, observed-only; ids `merops.clan:SC` /
  `merops.family:S14`; catalytic type as full words, inhibitor families typed
  `family_type='inhibitor'`) + ~4.2K scored `Gene_has_merops_family` edges
  (`call_class` peptidase|inhibitor|nonpeptidase_homolog, tcdb-parity `tier`,
  `confidence_score`, alignment stats, `best_hit_id`/`best_hit_kind`) + 108
  `Merops_family_is_a_merops_family` edges. New `merops_diamond` merge source
  (`merops_ids`, 9th DataSource node), committed
  `cache/data/merops/merops_reference.json` (prepare_data step 9 sub-builder),
  post-import rollups (`gene_count`/`peptidase_gene_count`/`organism_count`/
  `member_count`), Gene routing `merops_family_count` + `merops_classes`,
  tier-gated `annotation_types`/`informative_annotation_types` += `merops`
  (no annotation_quality bucket). Indexes + `meropsFamilyFullText`.
  **2026-08-18 follow-up** (design
  `docs/superpowers/specs/2026-08-18-merops-pfam-bridge-cleavage-design.md`):
  new `Merops_family_has_pfam_domain` bridge edge (MeropsFamily → Pfam,
  family-level only, 156 live edges, `member_id_count` property) built
  from MEROPS's own curated `interpro.txt` family→Pfam map, giving the
  single-source `Gene_has_merops_family` edge an independent corroboration
  signal via new post-import property `pfam_support`
  (`corroborated`|`uncorroborated`, same shape as the TCDB analog); three new
  sparse family-level `MeropsFamily` cleavage-specificity properties from
  `Substrate_search.txt` (`cleavage_p1_residues`, `cleavage_summary`,
  `known_cleavage_count` — e.g. "cleaves after Lys (36%) / Arg (34%) - 39567
  known cleavages"), `cleavage_summary` folded into `meropsFamilyFullText`;
  the corresponding MEROPS→GO bridge was evaluated and rejected on
  measurement (all-kingdom rollup too noisy, see `plans/backlog.md`); 5 new
  controlled-vocabulary entries complete the merops set of 10 in
  `config/controlled_vocabularies.yaml`; MEROPS reference build moved from
  prepare_data step 9 to a new step 10 (own log), and prepare_data gained a
  `--rebuild` flag that reruns every derived step (`9 1 2 3 4 5 6 7 8 10`)
  with `--force` in one call.

- **InterPro two-layer integration** (design
  `docs/superpowers/specs/2026-08-10-interpro-two-layer-integration-design.md`).
  - **Layer B** — InterPro entry xrefs propagate into `go_terms` (+45K),
    `ec_numbers` (+9.5K), `cazy_ids` (+642), `pfam_ids` (+14K net-new), noise-gated
    (GO/CAZy: FAMILY+DOMAIN, fold excluded; EC: FAMILY+single-EC only; Pfam:
    direct HMM hits). `alternate_functional_descriptions` gains `[interpro]` names.
  - **Edge provenance** — `sources` (str[] `ncbi|cyanorak|uniprot|eggnog|interproscan`;
    `interpro` renamed `interproscan` — see `### Breaking`),
    `evidence` (`curated`>`signature`>`family_inferred`>`domain_inferred`),
    `evidence_score` (now a float `[0,1]`, advisory — see `### Breaking`) on all six gene→ontology edge types
    (`Gene_involved_in_biological_process`/`_located_in_cellular_component`/
    `_enables_molecular_function`, `Gene_catalyzes_ec_number`, `Gene_has_pfam`,
    `Gene_has_cazy_family`). Backed by per-token `<field>_source`/`<field>_evidence`
    maps in `gene_annotations_merged.json`.
  - **Layer A** — `Interpro_entry_related_to_ec_number` (~6,961) +
    `Interpro_entry_related_to_cazy_family` (~122): a recall-biased **router**
    (weak `related_to` verb; carries no properties — the `ambiguous` bool and
    `source_db` it originally shipped with were both deleted, see `### Breaking`)
    homing the multi-EC/DOMAIN ECs and fold CAZy Layer B refuses to stamp on genes.
    **Not an annotation** — never assign gene function from it.
  - Reference cache (step 9) gains sparse `ec_numbers`/`cazy_ids` per entry.
  - See `docs/kg-changes/interpro-two-layer.md`.
- **InterProScan InterPro-entry ontology** (`/integrate-a-tool` Phase 2, then
  rebuilt by the multi-ontology redesign — see below). `InterproEntry` nodes
  (12,999; `interpro:IPR*`) with `interpro_type`, is-a `level`, and sparse
  curated `description` (400-char abstract; in `interproEntryFullText`);
  `Gene_has_interpro_entry` edges (397,342; 102,895 genes, ~85%) carrying
  domain envelope + best e-value with `evalue_library` attribution + member-DB
  `libraries` + `match_count` (no `score` — see Breaking);
  `Interpro_entry_is_a_interpro_entry` hierarchy; `Pfam_in_interpro_entry`
  bridge linking the eggNOG Pfam layer to InterPro (a link, not a merge).
  Post-import `gene_count`/`organism_count`/`member_count`/`is_promiscuous`;
  scalar + full-text indexes. `Gene.annotation_types` gains `'interpro'` +
  `Gene.interpro_entry_count`. **ORA over InterPro must stratify by
  `(interpro_type, level)`** (type primary). `prepare_data` **step 9**
  (central references, ordered before the merge) + committed
  `interpro_reference.json`; `interproscan` `DataSource` node. No e-value
  cutoff (evidence-only). See `docs/kg-changes/interpro-multi-ontology.md`.
- **NCBIfam family ontology** (multi-ontology redesign,
  `docs/superpowers/specs/2026-08-17-interpro-multi-ontology-redesign-design.md`).
  4,957 observed-only `NcbifamFamily` nodes (2,204 TIGR\* + 2,753 NF\*; flat —
  no hierarchy exists in the data; `family_type` is the specificity label,
  71% `equivalog`) with `name`/`gene_symbol`/`description` from the new
  committed `ncbifam_reference.json` (`hmm_PGAP.tsv`, prepare_data step 9).
  67,459 `Gene_has_ncbifam_family` edges (direct HMM hits only; `evalue` +
  `score`, single homogeneous scale) + 2,630 `Ncbifam_family_in_interpro_entry`
  bridges (double-sided dangling guard). Node IDs `ncbifam:TIGR*`/`ncbifam:NF*`
  (colon-CURIE form since 2026-08-19, KG-SYNC-002 — a house-minted prefix:
  `ncbifam` is registered nowhere (bioregistry/identifiers.org/Biolink all
  verified; `tigrfam`'s `^TIGR\d+$` pattern cannot hold NF accessions), but
  every peer cross-referenced ontology uses colon CURIEs, so uniform consumer
  id grammar wins; upstream bioregistry registration request filed as
  follow-up). Post-import
  `gene_count`/`organism_count`, `Gene.ncbifam_family_count`,
  `annotation_types` + informative buckets gain `'ncbifam'`,
  `is_uninformative` on 195 unknown-function families (126 via the typed
  `hypoth_equivalog` rule — a new third rule kind in
  `config/uninformative_terms.yaml` — + 69 via name patterns), 3 scalar
  indexes + `ncbifamFamilyFullText`.
- **Naming recovery from local scans.** `[ncbifam]`/`[hamap]` tokens join
  `alternate_functional_descriptions` (skipped when they merely echo the
  product — NCBI products are themselves PGAP-derived from NCBIfam), and
  NCBIfam `gene_symbol` fills `gene_name` as a lowest-priority fallback
  (never overwrites; `gene_name_source: ncbifam`). Compensates for UniProt
  removing most project strains from its database.
- **Calls↔merge consistency guard** (`tests/test_interproscan_consistency.py`):
  per-strain exact set-equality between the merged seeds
  (`interpro_entries`, `ncbifam_ids`) and the calls.json facets — a
  re-normalize without re-running the step-2 merge now fails loudly instead
  of silently skewing. Plus a static 9-bucket gate
  (`tests/test_annotation_quality_buckets.py`) pinning the bucket list and
  `.cypher`/`.sh` agreement (the bucket-count test CLAUDE.md referenced but
  which never existed).

### Changed

- **`Schema_info.mcp_min_version` bumped `0.1.0a1` → `0.1.0a5`** (PEP 440 for explorer
  `v0.1.0-alpha.5`, released 2026-09-15). Explorer MCP builds older than alpha.5 now get an
  incompatible verdict from `kg_release_info` against this release; update the explorer
  (`uvx` picks up the latest tag) before connecting.

- **`ControlledVocabulary.description` is researcher-facing text** (DOC-003): the explorer's
  `list_filter_values` prints it verbatim, so 17 entries whose description was build provenance
  ("Harvested from COMPARTMENTS in …", "matches CLAUDE.md once its Phase-2 addendum …") were
  rewritten to say what the property means, with the provenance moved to a `# provenance:` comment
  above the entry; `Experiment.compartment` gains `value_descriptions`. Enforced by
  `tests/test_controlled_vocab.py::test_descriptions_carry_no_build_provenance`.
  `Metabolite.evidence_sources`'s "UNRESOLVED CONTRADICTION" note is resolved against the live graph
  (`metabolomics` is live — 149 nodes).
- KG review of the explorer's 2026-08-29 docs-review asks appended to
  `multiomics_explorer/docs/kg-specs/2026-08-29-docs-review-kg-asks.md`; change note in
  `docs/kg-changes/docs-review-asks.md`. DOC-005 answer: `Gene.ec_numbers` / `cog_category` /
  `kegg_ko` were removed on 2026-03-16 (`285d95a5`), before the first tagged release — never
  in a released graph. DOC-007 / DOC-008 confirmed as already true (`e91f20ce`; both `270` and
  `856` are in the F1.1 list — 9 flagged `TigrRole` nodes).

- TCDB multi-substrate threshold (`level >= 2 AND metabolite_count >= 50`) re-measured on the
  pruned 1,515-node graph and **kept**: ≈p99 at `tc_family` (p99 = 79) and `tc_subfamily`
  (p99 = 55), 13 nodes flagged. No natural gap at 50 (79 → 50 → 48 → 44 …); the nearest one (≥ 75)
  would only relabel 55-substrate families as `resolved`. `docs/kg-changes/tcdb-two-source-upgrade.md` §4.

- **`Experiment.table_scope` is sparse.** Experiments with no DE table
  (metabolomics and derived-metric-only, ~35 nodes) used to carry
  `table_scope = ""`, a value outside the closed vocabulary; the property is
  now omitted on them. Read `coalesce(e.table_scope, null)`.

- **Faceted InterProScan artifacts.** All 42 strains' calls.json re-normalized
  (from cached raw output, no re-scan) to the multi-ontology format: sparse
  per-member-DB `libraries` facets (all 17 DBs, `ipr: null` preserved for
  non-integrated hits), per-protein `interpro_entries` rollups (min-evalue +
  `evalue_library`; count-don't-combine — no cross-library score), `go_terms`
  with donating-entry attribution, no pathways (Reactome/MetaCyc dropped from
  per-strain files; MetaCyc parks in the central reference). New
  `interproscan-run --normalize` re-parse mode (NORMALIZED/NO_RAW/FAILED,
  batch-safe).
- **GO/EC/CAZy gates re-implemented donor-attributed** in the step-2 merge:
  a GO transfers iff ≥1 donating entry is FAMILY/DOMAIN (evidence
  `family_inferred`/`domain_inferred`); EC stays single-EC-FAMILY-only; the
  gates now read the artifact's attribution instead of re-deriving.
- **InterPro reference descriptions ship observed-only** (full corpus would be
  27.1 MB > the 25 MB gate): descriptions cover the 12,999 observed entries +
  ancestors. Corpus-coupling consequence: onboarding a strain ⇒ re-run
  prepare_data step 9, else new entries fail-soft to missing descriptions.
- **prepare_data step 9 = central references** (InterPro + NCBIfam builders)
  and the default step order is now dependency-ordered (`0 9 1 2 …`) — the
  references must exist before the step-2 merge that consumes them.

### Fixed

- **Gene-ID mapping: NCBI↔Cyanorak position fallback now pairs by stop codon and reading
  frame, per contig** (`_position_fallback_merge`, step 0). The old overlap ≥ 0.9 / start ≤ 50 bp /
  end ≤ 3 bp gates were strand-blind and start-codon-hostile, so one gene whose start PGAP and
  Cyanorak call differently stayed two rows — MIT9313's `PMT0040` (Cyanorak) vs `PMT_0040`
  (NCBI) "two locus-tag families" (49 of its 62 Tier-1 conflicts, `P9313_xxxxx → [PMT_nnnn,
  PMTnnnn]`) — and, ignoring contigs, merged 2 wrong pairs on the draft genomes PAC1/SB. Now 923
  merges over 21 Cyanorak strains (was 500), each translation-verified against the
  NCBI protein (0 false); `gene_mapping.csv` −423 duplicate rows (MIT9313 −42, PAC1 −53,
  WH8102 −51). MIT9313 Tier-1 conflicts 62 → 33 (the rest are the stale `MIT9313_genbank.tsv`
  `PMTid` rows, see backlog). Step 4 re-resolution: 359 supp-table rows across 27 papers moved
  from a coordinate-less Cyanorak-only shadow gene onto the NCBI-backed gene (Aharonovich 2016
  MIT9313 80, tolonen 2006 47, Doron 2016 59, Hackl 2023 72); 0 rows lost, 0 gained.
  `docs/methods_position_fallback_merge.md` rewritten. Needs a Docker rebuild to reach the graph
  (−423 Gene nodes; snapshot refresh expected).

- **Gene-ID mapping: GFF `Name=` symbols are no longer Tier-1 locus tags** (`_gff_name_type`).
  A shared gene symbol had been declared gene-unique, merging KT2440's 12 `tnpB` IS copies into
  one gene (40 Tier-1 ids) and MED4's 5S rRNA `rrf` (RNA_41) into `frr`. `Name == gene` → Tier 3,
  `Name == protein_id` → Tier 2. Across 43 strains: max Tier-1 ids per gene 40 → 14, Tier-1
  conflicts 2,300 → 114. 100 of 210,247 supp-table rows and 68 of 1,373 narrative mentions that
  resolved through that accident (multi-copy `psbA`/`pstS`/`petF`/`dnaK`) are now honestly
  `ambiguous`, and 159 rows move to the gene their accession actually names (biller 2022 `rplW`
  → PMT9312_1648, Kratzl `ftsH` → FtsH3, 62 Beliaev rows off a junk "Gene abbreviation" bridge);
  he 2022 MED4 gains 6 rows. Paper columns can no longer promote an annotation-known gene symbol
  to Tier 1 (`known_gene_names` demotion). `plans/gene_id_mapping_hygiene.md`.
- **barreto 2022 `pro_9312_anot.csv` — `uniprot_acc` is shifted by one row in several blocks**
  (PMT9312_1637/rpsH carried Q318J8 = rplF). `scripts/barreto_align_uniprot.py` now writes
  `_modified` tables (MIT9312, WH8102) with the accession blanked where it contradicts the KG's
  UniProt join or fits a neighbouring row's product as well as its own; the kept rows are the only
  accession anchor for genes UniProt no longer lists for these taxids. biller 2022's mixed
  "Gene Number" columns retyped `gene_name`.
- **Gene-ID resolution Pass 3 tries protein-level (Tier-2) tokens across all columns before gene
  symbols**, so a row's accession beats its symbol regardless of column order — biller 2022
  `groL1`/`groL2` follow the paper's UniProt accessions (CH601/CH602_PROM9), not Cyanorak's
  swapped numbering.

- **`Experiment.treatment_type` / `background_factors` are dense again.**
  The adapters emit `[]` for the three characterization experiments
  (Steglich 2010 half-lives, Voigt 2014 TSS maps ×2), but `neo4j-admin
  import` materializes an empty `string[]` cell as *no property*, so those
  nodes — and the denormalized copies on 12 `ClusteringAnalysis` (Steglich
  decay clusters + Hackl 2023 genomic islands) and 14 `DerivedMetric` nodes —
  came out with `treatment_type IS NULL`, and the explorer's
  `gene_clusters_by_gene` raised a pydantic error on them. Post-import now
  re-materializes `[]` on Experiment / ClusteringAnalysis / DerivedMetric /
  MetaboliteAssay. Semantics: `treatment_type = []` = characterization
  experiment (no perturbation), **not** missing data; `background_factors`
  is non-empty on every Experiment. New `kg_validity` assertions:
  `count(e) = count(e.treatment_type) = count(e.background_factors)` on
  Experiment (and the three denormalized labels), `size(background_factors)
  > 0` on every Experiment. `validate_paperconfig.py` now errors on an empty
  `background_factors` and on an empty `treatment_type` (also fixed a crash
  on an explicit `background_factors: null`). See
  `docs/kg-changes/experiment-list-props-dense.md`.
- **Validator vocabulary drift closed.** `validate_paperconfig.py` kept one
  hand-maintained 18-value set for both `treatment_type` and
  `background_factors`, so a paperconfig could pass validation with
  `nitrogen` as a background factor or the never-used `mutant` anywhere and
  then fail the kg_validity canonical test after the build. It now loads
  `CANONICAL_TREATMENT_TYPES` / `CANONICAL_BACKGROUND_FACTORS` from
  `config/controlled_vocabularies.yaml` (`mutant` dropped; the union
  `CANONICAL_CONDITION_TYPES` is kept for callers), and `gene_clusters`
  entries are checked against the same sets.

- **Orphan proteins (38% of `Protein` nodes had no `Protein_belongs_to_organism`
  and no `Gene_encodes_protein`).** Two causes: the organism edge had been a
  regression from the Feb 2026 adapter refactor (`fe5c2bb` tied it to the
  RefSeq join; it is again emitted for every kept protein, from the assembly
  it belongs to), and 7,596 entries carried no RefSeq xref but a `gene_oln`
  locus tag already in `gene_mapping.csv` — now a fallback gene join. After
  the fix every protein has an organism edge and 92.6% (was 62%) have a gene
  edge; the remaining 7.4% are own-proteome proteins absent from our RefSeq
  build. `test_no_orphan_proteins` re-tightened to `== 0`,
  `test_no_orphan_proteins_without_gene` to `< 10%` (both were loosened to
  `< 50%`). Not yet verified on a live rebuild.

- **InterPro redesign deferred cleanups (all 7 from
  `plans/interpro_redesign_backlog.md`).** NCBIfam `is_uninformative` DUF
  name-pattern aligned with `config/uninformative_terms.yaml`
  (`.*DUF\d.*` → `.*\bDUF\d.*` in both post-import scripts; verified a no-op
  on the live graph — same 9 nodes match). `DataSource` `interproscan`
  `info_types` now lists the Layer-B enrichment contributions
  (go_terms/ec_numbers/cazy_ids/pfam_ids/alternate_functional_descriptions/
  gene_name) via a new `info_types_extra` YAML override (spec §4.2).
  `interproscan-run --normalize` `sentinel_rate` denominator now matches scan
  mode (FASTA header count, falling back to call count). New multi-xref
  fan-out test pins the parser's shallow-copy contract. Stale mid-branch
  comments trimmed; `enrich_interpro_fields` docstring overclaim reworded;
  `acc_to_ipr` last-write-wins documented in code.
- **Duplicated KEGG reaction cross-references in `kegg_data.json`.** KEGG's
  `/link/pathway/reaction` endpoint serves **both** prefix forms for every link
  (`path:map00220` *and* `path:rn00220` — 19,775 of each, an exact pairing), and
  `_parse_reaction_to_pathways` normalizes both to the same `ko` id, so a plain
  append stored every pathway twice: 2,105 of 2,375 reactions carried 6,408
  duplicate entries. `_parse_reaction_to_compounds` had the same missing dedup
  against ~165 literally duplicated upstream rows (a compound on both sides of a
  reaction, e.g. H+ `C00080`), affecting 45 reactions. Both parsers now dedup
  order-preservingly. **No graph impact** — `Reaction_in_kegg_pathway` (6,408)
  and `Reaction_has_metabolite` (10,149) were already one-edge-per-pair, since
  edge ids collapse at import; this was cache bloat (6,408 spurious lines per
  rebuild) that would have misled any consumer counting occurrences rather than
  distinct values.

- **Dangling gene→EC and Layer-A EC edges.** `EcNumber` nodes are the Expasy
  hierarchy (7,337 ids), but InterPro's entry-level EC xrefs include obsolete
  (`1.2.8.1`) and invalid (`2.8.3.183`) numbers that `normalize_ec` cannot remap,
  so Layer B propagated them onto genes and `neo4j-admin import` skipped 9 edges
  (5 `Gene_catalyzes_ec_number` + 4 `Interpro_entry_related_to_ec_number`).
  `MultiEcAnnotationAdapter` now prunes gene→EC edges to `all_ec_node_ids()` and
  logs what it drops; that set is injected into `MultiInterproAnnotationAdapter`
  as `ec_node_ids` so Layer A prunes against it too (`None` → no Layer-A EC
  edges, mirroring `pfam_node_ids`). No count changes — import was already
  dropping these. `output/import.report` is now empty.

- **`Protein.catalytic_activities` was being split apart by the array delimiter.**
  `build_protein_annotations` sanitised `|` and `'` only on the scalar
  (`_resolve_passthrough`) path, never on the list (`_resolve_passthrough_list`)
  one, and `uniprot_adapter` was the only adapter not applying `_clean_str` at the
  yield point. 239 pipe-bearing UniProt values therefore reached the CSV where
  BioCypher's `|` array delimiter re-split them, producing 385 fragment elements
  across `Protein.catalytic_activities` (e.g. `"Release of an N-terminal amino
  acid, Xaa-"` + `"-Yaa-, in which Xaa is preferably Leu…"` as two entries), and
  1,568 Protein nodes retained raw `'`. Sanitisation now runs on every token in
  both paths, with `_clean_value` in the adapter as defense in depth;
  `protein_annotations.json` regenerated for all 39 taxids (3,002 lines, pure
  character substitution). Gene nodes were never affected.

- **Fabricated UniProt release on ~89K edges.** `uniprot_adapter` hardcoded
  `data_version = "2024_03"` and stamped it on every `Gene_encodes_protein`
  (44,646) and `Protein_belongs_to_organism` (44,515) edge, while the underlying
  `uniprot_raw_data.json` was actually fetched in 2026 — nothing in the download
  path captures a release at all. The `version` property is dropped rather than
  guessed; `source` / `licence` are unchanged. (It never reached Protein *nodes*:
  `version`/`source`/`licence` are not in the `protein` schema whitelist.)

- **TCDB substrate rollup had no depth marker, inflating three scalars.** Step 6
  materialises every descendant's substrates onto every ancestor (deliberately —
  it is what keeps an ancestor substrate-reachable after its leaves are pruned),
  but nothing distinguished "this node is the transporter system" from "this node
  is an ancestor of one". Consequences, all fixed together and folded into the
  existing unreleased TCDB upgrade contract
  ([`docs/kg-changes/tcdb-two-source-upgrade.md`](docs/kg-changes/tcdb-two-source-upgrade.md) §7):
  - `Tcdb_family_transports_metabolite` gains **`substrate_depth`** (`'most_specific'` |
    `'inherited'` — see `### Breaking` for the 2026-08-18 rename from `'deepest'`/
    `'ancestor'`). A (node, substrate) fact — a node can be most-specific
    for one substrate and inherited for another. Categorical string, not bool.
  - `Metabolite.transporter_count` read **0 for 1,218 of 1,462 (83%)** transported
    metabolites: it filtered `level_kind = 'tc_specificity'`, but only 466 of
    11,263 substrate edges now sit there after the ancestor-only prune. Now counts
    distinct `substrate_depth = 'most_specific'` sources — non-zero for all 1,462.
  - The transport arm now counts each gene's **deepest TC attachments only**.
    6,950 genes are annotated at both an ancestor and its own descendant (e.g.
    `3.A.1` *and* `3.A.1.14`) and were inheriting the superfamily's whole rollup
    anyway; p90 drops 554 → 97 while keeping 26,813 of 26,894 genes (99.7%).
  - New `Gene.transport_substrate_resolution` (`'resolved'` 28,405 / p90 33 ·
    `'family_inferred'` 1,671 / p90 554), sparse — absent when the gene has no
    TCDB edge. Answers the friction logged by the Alteromonas coculture analysis
    ("carry a confident-vs-inferred flag on every substrate tag"). Deliberately
    **not** tier-gated: 11,871 `resolved` genes are tier-3-only narrow `2.A.x`
    carriers, exactly what a tier gate would wrongly discard.
  - **Bridge-map fetch failures no longer degrade silently.** `tcdb_pruned.json` is
    committed, so a failed tcdb.org fetch used to be caught, logged at WARNING, and
    written out with empty `pfam_bridge`/`go_bridge` — durably dropping ~8.4K bridge
    edges. Step 6 now raises when the download fails with no cached TSV, and when a
    rebuilt bridge comes out empty beside a populated committed one. Verified the
    happy path is untouched: a full `--force` re-run reproduces `tcdb_pruned.json`
    and `kegg_data.json` byte-identically.
  - **`--test` no longer produces a broken TCDB layer.** `MultiTcdbAnnotationAdapter`
    was the only ontology adapter capping its *node* output at 100 (cazy, interpro,
    psortb and signalp all cap the per-gene edge loop and emit the full ontology),
    so gene/parent/substrate/bridge edges pointed at ~1,400 unemitted nodes and
    `skip_bad_relationships: true` dropped them silently. The ontology is bounded
    reference data; only the 53K gene edges needed capping.
  - **Removed the adapter's dead `_TC_CLASS_NAMES` copy.** `build_tcdb_hierarchy`
    (step 6) owns the authoritative table and names every class, so the fallback
    never fired — and could not have helped the one unnamed class, TC `6`, because
    the adapter's copy had no entry for it. Verified no-op: node-name hashes across
    all 1,515 `TcdbFamily` nodes are unchanged.
  - **`consensus_collapse` now enforces its 5-part assumption** instead of assuming
    it. `parse_tcdb_subject_id` accepts 3-5 part TCIDs and list slicing does not pad,
    so a group of 4-part hits would have matched at depth 5, reported `"5_part"`,
    inflated the agreement weight to 1.0 and mislabelled a subfamily call as
    `tc_specificity`. Latent only — TCDB ships 5-part headers throughout
    (40,520/40,520 candidates across 42 strains).

- **Adapter INFO logging was being discarded.** Twelve adapters use stdlib
  `logging.getLogger(__name__)`; with no handler configured, the root logger's
  `lastResort` fallback emits WARNING and above only, so every INFO diagnostic
  they produced was dropped from the build log — node/edge tallies, TCDB
  seed-alias remap counts, and the substrate depth breakdown. Only warnings
  survived, which is why the safety nets looked healthy while the accounting was
  mute. `create_knowledge_graph.configure_logging()` attaches a handler to the
  `multiomics_kg` package logger with `propagate = False`. Deliberately not
  `logging.basicConfig()`: BioCypher's logger sets `propagate = True` *and*
  attaches its own StreamHandler, so a root handler would print every BioCypher
  record twice (verified: 1x each after the fix).

- **Duplicate `Protein_belongs_to_organism` edges.** The adapter deduped both
  gene- and organism-edges on `(locus_tag, ncbi_acc)`, but the organism edge
  depends only on the assembly — so the 80 proteins mapping to several locus tags
  within one assembly emitted ~131 duplicate organism edges per build, absorbed
  silently by BioCypher's `Deduplicator` (with a `Duplicate edge type
  Protein_belongs_to_organism found` warning). Now deduped on the correct key.
  No graph change: the deduplicator was already collapsing them.

## [0.1.0-alpha.6] - 2026-06-13

### Highlights
- **Preflight release summary in your MCP/explorer client.** Each KG release
  can now ship two short markdown bullets — what's new and what changed
  meaning — that your client surfaces the moment it connects. Lets you
  answer "what can I now ask that I couldn't before?" and "did anything
  silently change under me?" before you start querying, instead of
  discovering a redefined field through a wrong answer.
- **Two more Prochlorococcus strains: MIT1327 (LLIV) and MIT1314 (HLII).**
  The last two strains of the Soussan 2025 N/P-starvation panel are now in the
  graph, so cross-strain queries and ortholog comparisons span the full panel.
  MIT1327 includes curated CyanoRak ortholog clusters and roles.

### Added
- **Prochlorococcus MIT1327 + MIT1314** — the two Soussan 2025 N/P-starvation
  panel strains previously deferred for lack of a public assembly, completing
  the 15-strain panel (47 OrganismTaxon nodes / 40 genome strains total).
  Genome-only (no DE paper). MIT1327 (`GCF_001632125.1`, taxid 1801626, clade
  LLIV) carries full CyanoRak annotation (CK ortholog clusters + CyanoRak/TIGR
  roles) on 2308 genes, bridged from a CyanoRak-team gbff via diamond
  protein-sequence matching because the strain has no public CyanoRak server
  export — see the new reusable converter
  `multiomics_kg/download/convert_cyanorak_gbff_to_gff.py`. MIT1314
  (`GCF_034093315.1`, taxid 3096220, clade HLII) is NCBI/eggNOG-only. Both
  carry eggNOG, PSORTb, SignalP, and tcdb-diamond annotation.
- New optional string properties on the `Schema_info` node:
  `release_highlights` and `release_breaking`. Sourced from `### Highlights`
  and `### Breaking` subsections inside each version's CHANGELOG entry,
  extracted at build time by `extract_preflight_subsection()` in
  `release_kg.py`, and stamped by `post-import.sh` (Group 4). Absent or
  empty subsections → real `null` property (not empty-string), so legacy
  KGs and no-subsection releases are indistinguishable on the wire.
  Existing `kg_release_info` callers pick both up automatically (they
  already return `Schema_info { .* }`).
- CHANGELOG preamble: authoring conventions for the two preflight
  subsections (~5 bullets each, omit `### Breaking` entirely when nothing
  to flag rather than leaving an empty heading).
- New string property `deployment_role` on the `Schema_info` node: the KG
  **self-declares** its deployment identity (`local-dev` / `staging` /
  `production`) so the explorer-side `kg_release_info` preflight can echo it
  instead of guessing from port heuristics. Sourced from `KG_DEPLOYMENT_ROLE`
  (forwarded to the `post-process` container by all three compose files),
  stamped by `post-import.sh` (Group 4); defaults to `local-dev` on a plain
  `docker compose up`. `/release-kg` sets `staging` for its staging stack and
  `production` for the Track A (`--target local`) deploy. The explorer-side
  consumer is separate, out-of-repo work.

### Fixed
- `/release-kg --target local`: two **re-deploy** bugs surfaced cutting
  kg-0.1.0-alpha.6 — the first release to redeploy over a *live* alpha stack
  (alpha.5 was the bootstrap cut, so neither path had run against existing
  containers before).
  - **Blue/green build collided with the live `alpha-deploy`.** Both the
    transient `kg-alpha-build` verify project and the live `kg-alpha` project
    sourced `docker-compose.alpha.yml`, which hardcoded `container_name:
    alpha-deploy`. Container names are daemon-global, so the build project
    couldn't create its verify-deploy while the live blue container was up
    (`Conflict. The container name "/alpha-deploy" is already in use`). Fixed by
    parameterizing all four alpha `container_name`s with `${ALPHA_CONTAINER_SUFFIX:-}`;
    the build project sets `-build` (→ `alpha-deploy-build` etc.) while the live
    flip leaves it unset and owns the canonical `alpha-deploy`.
  - **Stale `staging-deploy` locked the Neo4j volume on staging re-runs.** A
    prior release leaves `staging-deploy` `Up`; its volume lock made the next
    run's `neo4j-admin import` fail with "The database is in use." Phase 5 now
    tears the staging stack down (volume preserved) before building.
- `/release-kg --target local`: two first-cut deploy bugs surfaced while cutting
  kg-0.1.0-alpha.5 to the lab box.
  - **Live flip re-stamped `Schema_info` to `0.0.0-dev`.** `_alpha_flip_live_deploy`
    brought the live `alpha-deploy` up with `docker compose -p kg-alpha up -d deploy`;
    `deploy`'s `depends_on` chain re-ran build→import→post-process in the live
    project, and because that env intentionally omits `KG_RELEASE_VERSION`, the
    re-import re-stamped the release graph with the dev fallback version. Fixed by
    adding `--no-deps` so the live deploy just *mounts* the already-built/verified
    `kg-alpha-<color>` volume. (Also added to the rollback path.)
  - **Explorer provisioning aborted the deploy on a fresh volume.**
    `_alpha_provision_explorer_user` ran `CREATE USER explorer IF NOT EXISTS …` then
    `ALTER USER explorer SET PASSWORD …` to the same value; on a fresh blue/green
    volume the `ALTER`-to-identical-password is rejected by Neo4j ("Old and new
    password cannot be the same"), crashing the deploy after the graph was already
    live. Replaced with a single idempotent `CREATE OR REPLACE USER explorer …`.
- `/release-kg` SKILL.md: un-stubbed the `--target local` documentation (it was
  still described as raising `NotImplementedError`); documented the two flip/provision
  gotchas above.
- `scripts/alpha_firewall.sh`: new operator helper to apply the `DOCKER-USER`
  allowlist restricting the alpha ports (`17474`/`17687`) to a confirmed lab subnet
  (plan §2.6). Parameterized on the CIDR, idempotent (`-C` check before `-I`), and
  refuses to run against the campus-wide `/16`.

## [0.1.0-alpha.5] - 2026-06-09

### Added
- **Publication "discusses" edges** — a narrative literature index linking each
  publication to the genes and KEGG pathways it discusses in prose (regulators,
  model genes, pathways named in text), distinct from the supplementary DE-table
  expression data. Recall-biased *router* ("which papers discuss gene/pathway X?"),
  best-effort, not exhaustive. New relationship types:
  - `Publication_discusses_gene` (Publication → Gene)
  - `Publication_discusses_kegg_pathway` (Publication → KeggTerm, pathway-level)

  Both carry `prominence` (`central` | `peripheral`) and the extraction `evidence`
  quote. ~1,099 gene + ~140 pathway edges across 40 publications.

  Three-stage pipeline (`plans/publication_discusses_edges.md`):
  - **Extract** — `multiomics_kg/extraction/topics/` + `/extract-discussed-topics`
    skill: full-PDF LLM extraction with 15-page chunking and reference-page skipping
    (fits per-request token caps; large PDFs no longer fail). Writes
    `publication_topics/topics.json`. Strain-aware (attributes each gene to one of the
    paper's strains); captures verbatim locus tags; self-reports an
    `uncaptured_identifiers` triage signal.
  - **Resolve** — `prepare_data.sh` **step 8**
    (`multiomics_kg/download/resolve_paper_topics.py`): genes resolved
    per-strain via `gene_id_mapping` (identifiers-first; gene families fan out to one
    edge per member; `all`/`unspecified` mentions resolve in each paper strain);
    pathways via a global `kegg_data.json` lookup (dangling-proof — only resolves to
    KeggTerm nodes that exist). Writes `topics_resolved.json` + a `resolution_report.txt`
    (per-paper stats, method breakdown, truncated-id count, `unresolved_reasons` tally).
  - **Adapter** — `multiomics_kg/adapters/publication_topics_adapter.py`: pure edge
    adapter; source = the paper's Publication node id (DOI from paperconfig or
    PDF-extraction cache); targets `ncbigene:{locus_tag}` / `kegg.pathway:ko*`. Wired
    into `create_knowledge_graph.py` after the omics adapter.
- Post-import rollups: `Publication.discussed_gene_count` / `discussed_pathway_count`,
  `Gene.discussed_in_publication_count` (in both `post-import.cypher` and `.sh`).
- Two `config/schema_config.yaml` edge types for the above.
- Tests: 44 unit tests (resolution, chunking/merge, adapter) + 8 KG-validity tests
  (`tests/kg_validity/test_discuss_edges.py`: endpoint correctness/no-dangling,
  prominence enum, evidence presence, post-import rollups).
- Shared `multiomics_kg/extraction/pdf_utils.py` helpers: `upload_pdf` (lifted from
  cluster extraction), `count_pages`, `find_references_page`, `page_chunks`,
  `write_page_range_pdf`.

### Changed

### Fixed

## [0.1.0-alpha.4] - 2026-06-08

### Added
- Track A infrastructure scaffolding (no behavior yet — these wire
  into `/release-kg --target local` in a follow-up):
  - `docker-compose.alpha.yml` — alpha-stack compose override
    matching the plan §2.4 sketch. Renames containers `alpha-build` /
    `alpha-import` / `alpha-post-process` / `alpha-deploy`, forwards
    `KG_*` env vars to post-process, drops the Biochatter UI, and
    hands the data volume off to a `${ALPHA_DATA_VOLUME}`-selected
    external name (default `kg-alpha-blue`) for the blue/green flip.
  - `.env.alpha.example` — committed template for the operator-only
    secrets (`ALPHA_BIND_IP`, `NEO4J_AUTH`, `ALPHA_EXPLORER_PASSWORD`).
  - `scripts/alpha_up.sh` / `scripts/alpha_down.sh` — operator
    wrappers around the `-p kg-alpha -f … -f …` invocation. Read the
    active color from `.alpha_active_color` (written by the release
    flow) and refuse to run if `.env.alpha` or the marker is missing.
  - `.gitignore` adds `.env.alpha` and `.alpha_active_color`.
- `/release-kg --target local` now implements the Track A lab-box
  deploy (was a stub). Replaces `deploy_local_stub` with the real
  blue/green flip orchestration in `release_kg.py`:
  - Reads `.env.alpha` for `ALPHA_BIND_IP`, `NEO4J_AUTH`,
    `ALPHA_EXPLORER_PASSWORD`; refuses to run on unfilled
    `REPLACE_WITH_…` / `<...>` placeholders.
  - Determines active/inactive colors from `.alpha_active_color`
    (first cut bootstraps into `blue`).
  - Builds the alpha-inactive color via a transient
    `kg-alpha-build` compose project on temp localhost ports;
    verifies Schema_info via `docker exec`. Pytest L2 is skipped
    here because Phase 5 already ran it against the same tagged
    KG on the staging stack (same tag + env = same KG).
  - Flips: stops the live alpha-deploy (if any), brings it up on
    the new color bound to `ALPHA_BIND_IP`. Best-effort rollback
    to the previous color on flip failure.
  - Provisions the shared `explorer` read login idempotently via
    `CREATE USER explorer IF NOT EXISTS … + ALTER … CHANGE NOT
    REQUIRED`.
  - Warns (does not block) if the `DOCKER-USER` chain has no rule
    for `:17474`/`:17687` — the firewall allowlist needs sudo on
    the lab box.
  - Updates `.alpha_active_color`, prints an operator summary
    (Bolt URI, browser URI, distribute-credentials reminder).
  - 18 new unit tests cover the deterministic pieces — color
    rotation, marker round-trip, env-alpha parsing, validation
    (missing keys, unfilled placeholders, malformed NEO4J_AUTH).

### Changed
- Decision (2026-06-06): the alpha runs on **Track A** — the lab box
  at `132.75.249.47` (leadership choice). Aura (was Track B) archived;
  `/release-kg` drops the `--target aura` backend. Plan
  (`plans/alpha_release.md`) and tester guide
  (`docs/kg_mcp_guide.md` §2) reframed accordingly. Remaining
  agnostic-vs-local design split stays intact; `--target local`
  is now implemented (see Added above) and this release is the
  first cut deployed to the lab box via it.

### Fixed

## [0.1.0-alpha.3] - 2026-06-06

### Added
- `/release-kg` Phase 5 now gates the release on the KG validity suite
  passing against the staging stack (`uv run pytest tests/kg_validity/
  --neo4j-url bolt://localhost:27687 -q`, ~73 s, 1012 assertions).
  Catches structural / semantic regressions before Phase 7 publishes a
  GitHub Release. `--skip-kg-tests` flag bypasses for emergencies. On
  failure, the staging stack is left running so the operator can
  inspect.
- `/release-kg` Phase 7 now embeds a "What changed since kg-X.Y.Z"
  diff block in the GitHub Release notes. Compares the prior published
  release's `metadata.json` to the current build's metadata: headline
  Schema_info count deltas (papers / experiments / genes / organisms /
  expression edges) + per-publication expression-edge changes (new /
  changed / removed). The per-publication detail catches the
  net-zero-but-paper-A-lost-paper-B-gained regression class that
  Schema_info totals would hide. `metadata.json` now also carries the
  full `per_publication_edges: {doi: count}` map for the *next*
  release's diff. Soft-fails on first-ever release / older prior
  releases without `metadata.json` — release still publishes.

### Changed
- `/release-kg`'s default `--mcp-min` value now reads from
  `[tool.release-kg].mcp_min_version` in `pyproject.toml` (hard
  fallback `0.1.0` if the file/section is missing). Previously the
  default was a Python constant inside the skill script. Repo-wide
  bumps of the cross-repo explorer-MCP contract now live in
  declarative config; per-release override via `--mcp-min` is
  unchanged.
- Bumped `[tool.release-kg].mcp_min_version` from `0.1.0` to
  `0.1.0a1` (PEP 440 alpha). Matches the current
  `multiomics_explorer` version, so the explorer's
  `kg_release_info()` compat check passes against builds off this
  branch (string equality on `mcp_min_version`).

### Fixed

## [0.1.0-alpha.2] - 2026-06-02

### Added

### Changed

### Fixed
- `docker-compose.staging.yml` now forwards `KG_RELEASE_VERSION` and
  `KG_GIT_*` env vars from the compose process into the `post-process`
  container, so post-import.sh Group 4 stamps `Schema_info.version` with
  the tagged version instead of silently falling back to `0.0.0-dev`.
  The 0.1.0-alpha.1 cut built and deployed successfully but stamped the
  wrong version because of this gap, which is why the tag exists but no
  GitHub Release was published for it; this release is the first cut
  with a correctly-stamped staging verify.

## [0.1.0-alpha.1] - 2026-06-02

### Added
- `Schema_info` release metadata, stamped at post-import (every build): `version`,
  `built_at`, `git_sha`, `git_sha_short`, `git_branch`, `git_dirty`,
  `mcp_min_version`, `release_notes_url`, plus computed counts (`paper_count`,
  `experiment_count`, `gene_count`, `organism_count`, `expression_edge_count`).
  Dev builds stamp `0.0.0-dev`; releases stamp the tagged version. Added in both
  `scripts/post-import.sh` (Group 4) and `scripts/post-import.cypher`.

### Changed

### Fixed
