# Backlog

Deferred and cross-cutting work that has no home in a single plan file.

**Convention.** One bullet per item: *what*, *why it was deferred*, and a pointer
to the spec section, plan file, or code comment that created the deferral. Add
the bullet in the **same commit** that creates the deferral — that is the whole
discipline, and the reason this file lives beside the code rather than in an
issue tracker (the GitHub issues opened in Jan–Feb 2026 were all completed and
none were ever closed).

Remove a bullet when the work lands; the CHANGELOG records that it did. (Last sweep
2026-11-25: done and superseded items removed, measured-and-parked items grouped,
DE-table items gathered under their section.)
Items that are one focused change get their own `plans/<topic>.md` when picked
up — this file is the index, not the plan.

---

## KG semantics

- [ ] **Annotate Cyanorak-only genes with the protein-level tools (explorer triage T1, 2026-12-03; target alpha.11).**
      23,723 genes over 95 genomes have `sequence_source = 'cyanorak'` and no RefSeq `protein_id`
      (3,837 over 21 strains on 2026-10-13; the Ford 2021 genomes added the rest). Every per-strain
      tool runs on NCBI `protein.faa` and the step-2 merge joins on `protein_id`, so all of them have
      0 eggNOG seeds / KOs, 0 InterPro, 0 TCDB, 0 PSORTb, 0 SignalP (live 2026-12-02 build). MED4 has
      96, incl. hli19 PMM0815 / hli9 PMM1396 (their twins PMM0816 / PMM1397 are annotated).
      Plan: (1) per strain, write `<strain>.cyanorak_only.faa` from the Cyanorak translations, header
      = locus tag; (2) run eggNOG, InterProScan, tcdb-diamond, merops-diamond, PSORTb, SignalP on it
      (~24K proteins; InterProScan is the long pole); (3) teach the step-2 merge a second join key
      (`locus_tag`) for these outputs; (4) `prepare_data.sh --steps 2 3 4 6 8 --force`, rebuild;
      `/omics-edge-snapshot` + `capture_annotation_state.py` before/after. Check: the explorer's
      Cypher in `multiomics_explorer/docs/kg-specs/2026-12-03-backlog-triage-kg-asks.md` (T1) —
      `no_seed` near the RefSeq-gene rate, `with_ko` > 0. (`contributing_sources` for these genes was
      fixed in alpha.10: they read `['cyanorak']` until the tools run.)
      Seen again in the spock *hli* non-MED4 analysis (2026-12-07): more than 25 Cyanorak *hli* genes
      (SS120, MIT9312, MIT9301, MIT9303, Ford 2021 strains) have no eggNOG group, so they drop out of
      cross-strain ortholog grouping.
- [ ] **Audit author-id bridges derived from an id pattern (follow-up of the Hackl 2023 MIT0604 fix, 2026-12-09).**
      Hackl 2023's bridge assumed the authors' `MIT0604_NNNNN` = Cyanorak `CK_Pro_MIT0604_NNNNN` and
      put 1,892 of 2,047 rows on a neighbouring gene; its "97.9% tier-1" match rate measured that the
      ids existed, not that they named the right gene. Fixed by a position bridge. Check every other
      `id_translation` built from a naming rule (prefix strip, renumbering) rather than sequence or
      coordinates: spot-check a few named genes per table against the paper's product column.
      Spock `docs/release-0.2.0-alpha.3-open-issues.md` L2.
- [ ] **Light phase of the control arm at each sampling time (spock *hli* non-MED4 analysis, 2026-12-07; target alpha.10).**
      For experiments whose treatment changes the light regime (`treatment_type` ∋ light / darkness /
      diel), and for experiments under a light–dark cycle when the paper reports it, write in the control
      description (`control_condition` → `Experiment.control`) which light phase the control arm was in
      at each sampled time. Why: in Biller 2018 NATL2A extended darkness, all three sampled times (36,
      40, 48 h) fall in the controls' light period, and the analysis found this only in the PDF. That
      overturned a planned darkness test, because hli genes cycle daily. Scope (live 2026-12-09): 74
      experiments with a DE table over 16 papers, 14 of them time courses. Start with free text, curated
      from each paper's Methods. Consider a structured per-time-point field parallel to
      `time_point_orders` (closed vocabulary, e.g. light / dark / continuous_light) only if the explorer
      needs to filter on it. Source: `spock_osnat/analyses/2026-12-04-hli_non_med4/gaps_and_friction.md`
      (Evaluation milestone, S1).
- [ ] **PCC 7942: move from the draft to the complete genome (explorer triage T2, 2026-12-03; target alpha.11).**
      Loaded from `GCF_014698905.1` (contig level, 9 contigs, `H6G84_`, 2,717 genes), chosen because
      Kratzl 2024 uses `H6G84_` ids. The draft collapses multi-copy genes: one psbA, no psbD, so no
      M00161 edge. Plan: re-onboard on `GCF_000012525` (`Synpcc7942_`, complete) via `/add-a-strain`;
      bridge Kratzl's `H6G84_` ids with a `diamond_protein_match` `id_translation` (EZ55 pattern);
      Rubin 2015 (`Synpcc7942_` / `SYNPCC7942_RS*`, 122 of 2,723 rows unresolved on the draft) should
      resolve directly. Re-run all per-strain tools; 3 experiments / 2 papers to re-verify with
      `/check-gene-ids` and `/omics-edge-snapshot`. Check: `assembly_level = 'complete_genome'`,
      a psbD gene with K02706, an M00161 edge for the strain. CHANGELOG `### Data` + `### Breaking`
      (locus tags of the strain change).
- [ ] **Load Swiss-Prot: the UniProt download is TrEMBL-only (QA, 2026-12-01).** `download_uniprot.py`
      calls pypath with `rev=False` → query `reviewed:false`, so all 68,647 cached entries and all
      Protein nodes are unreviewed; MED4 alone has 382 Swiss-Prot entries (e.g. psbA Q7V365) missing.
      Fix: `rev=None` (both), re-download every taxid (step 0 sub-step 3), steps 1–4 + 8, rebuild;
      measure gene-ID mapping (`uniprot_accession` Tier 2), GO/EC/Pfam edge and Protein-node deltas.
      Then let reviewed entries read `curated` again (per-entry, via `is_reviewed`), unreviewed stay
      `family_inferred` / Pfam `signature` (2026-12-01 interim rule in `annotation_provenance`).
      Agreed with the explorer (open-items spec X5, 2026-12-02): reviewed entries get their own
      `sources` value `uniprot_reviewed` (+ a `DataSource` node and citation entry) reading `curated`;
      `uniprot` keeps meaning TrEMBL and never reads `curated` (the explorer lints for that). The change
      note must give the edge counts that move to `curated` — both downstream changelogs list it under
      "may change your script's output".

- [ ] **Eukaryotic KEGG pathways kept by the category rule (2026-11-01).** The KEGG refresh
      brought in ko04145 Phagocytosis, ko04149 Peroxisome - yeast and ko04156 Integrated stress
      response signaling; KEGG files them under Cellular Processes / Environmental Information
      Processing, which `config/kegg_pathway_exclusions.yaml` keeps (as it already keeps Endocytosis,
      Peroxisome, Autophagy - animal, Lysosome biogenesis). Decide whether to exclude subcategory
      "Transport and catabolism" eukaryotic maps by id, then rebuild step 6.
      **Measured 2026-11-29:** the problem is wider. ~60 eukaryotic signalling / cell-death /
      organelle maps survive the category rule, and several are reached by many bacterial genes
      through shared KOs (HIF-1 722, Peroxisome 631, Necroptosis 617, Peroxisome - yeast 600,
      ISR 573, Phosphatidylinositol 471; ~6K gene→pathway memberships in all). **Do not pick the
      maps by name.** KEGG's organism-specific lists (`/list/pathway/<org>`) are taxonomy-filtered:
      MED4 (`pmm`) has HIF-1 / Necroptosis / AMPK KOs, but KEGG does not draw those maps for it.
      They also overturn the name-based picks. Peroxisome 04146 and ISR 04156 *are* drawn for
      `pmm` and `eco`, while Cell cycle - Caulobacter 04112 is not. Candidate rule: keep a map only
      if KEGG draws it for ≥ 1 KG organism (or a KEGG genome in the KG's genera). Needs an id-level
      exclusion key in `kegg_pathway_exclusions.yaml` (only category names are accepted today) and
      a `### Breaking` entry.

- [ ] **Migrate CB0101 to GCF_000179235.2 (2026-11-18).** The registry pins the 2010
      contig-level `GCF_000179235.1`; NCBI's current record is `.2` (Complete Genome, 2019, PacBio,
      same sequence per `revision_history`). The organism node says so
      (`assembly_status = previous`, `assembly_current_accession`). Re-onboard via `/add-a-strain`
      (new GFF/protein ids, Cyanorak bridge, gene-ID mapping, paper re-resolution); may also place
      some of its 17 unplaced Cyanorak genes. → `docs/superpowers/specs/2026-11-18-organism-assembly-quality-design.md` finding 2

- [ ] **Review the 10 RefSeq-suppressed assemblies (2026-11-18).** BS11, WH7803, HNLC1, HNLC2,
      A18-46.1, WH8103, A18-40, RCC307, RS9915, BOUM118 read `assembly_status = suppressed`
      ("unverified source organism" ×6, "missing strain identifier" ×2, unstated ×2). The genes
      are still valid KG content; decide per strain whether a current replacement assembly exists
      (WH7803 and BS11 carry paper data) or the status note is enough.

- [ ] **TCDB FASTA lags the TCDB tables (2026-11-01).** `/public/tcdb` was still the 2025-08-04
      build, so systems TCDB added since then are in the hierarchy (range-only) but no gene can be
      called onto them. Re-run `/tcdb-diamond --refresh-tcdb --force` + steps 2 6 once
      `last-modified` moves.

- [ ] **Metabolite identity review lists (2026-10-31).** Two lists in
      `cache/data/metabolomics/metabolite_identity_report.json` are written every step-6
      run but nobody has worked through them. `alias_stereo_review` (3): curated
      `metabolite_aliases.yaml` `stereo_assignment` values that differ from the name rule —
      biller 2022 "Adenosyl Methionine", Kujawinski 2023 "2,3-dihydroxypropane-1-sulfonate"
      and "n-acetyl muramic acid" (curated `dominant_form_assumed`, rule `as_reported`);
      keep or drop each override. `anomer_xref_review` (18): HMDB / ChEBI ids MNX files
      under one anomer of a generic sugar; curate with `xref:` overrides in
      `config/metabolite_identity_overrides.yaml` where wrong. Then `--steps 6 --force`.

- [ ] **43 Cyanorak-only genes still have no position (2026-10-28).** The neighbour-based
      coordinate mapping leaves genes that sit at a layout break (where Cyanorak's genome is
      rotated, reverse-complemented or re-ordered against NCBI's) unplaced: CB0101 17, CB0205 11 and
      15 elsewhere. They have `sequence` but no
      `contig`/`start`/`end`/`strand`, so `gene_neighbors` skips them. Could be placed by
      translating Cyanorak's protein against the NCBI genome. → `docs/kg-changes/cyanorak-coordinate-fallback.md`

- [ ] **Zero-count fold-change magnitudes (2026-10-31, documented, not changed).** Capovilla
      2023 (to ±21.5; only VST counts published), Anjur-Dietrich 2026 (two genes at +24 / +26;
      no count table) and Huang 2021 (unreplicated) keep extreme |log2FC| from zero-count genes,
      which dominate `rank_by_effect`. Fix needs raw count tables from the authors (then
      recompute with a one-read pseudocount, as for Beliaev 2014 / Aharonovich 2016).
      → `plans/signed_linear_fold_change.md`

- [ ] **WH8020 left out of the Ford 2021 strain batch (2026-10-28).** Cyanorak annotates a
      2.29 Mb assembly NCBI does not carry, so the NCBI ↔ Cyanorak gene-merge QC failed; its
      Ford 2021 rows are dropped. Revisit if NCBI gains that assembly or a Cyanorak-only genome
      path is added. (UH18301 has only SRA reads, no assembly: not actionable.)

- [ ] **MIT9313 — 17 Tier-1 conflicts left after the stale-RS fix (2026-11-11).**
      The 8 rows of `MIT9313_genbank.tsv` whose RS `locus_tag` named a paralog
      are blanked in `MIT9313_genbank_modified.tsv` (33 → 17 conflicts; the
      `PMTid` column was *not* the stale one — genome position sides with it in
      every disagreeing row). The 17 left, in
      `cache/data/Prochlorococcus/genomes/MIT9313/gene_id_mapping.json` `conflicts`:
      (a) `PMT_nnnn`/`PMTnnnn` twins the position merge did not pair —
      `PMT_0637`/`PMT0637`, `PMT_0849`/`PMT0849`, `PMT_2063`/`PMT2063` (same
      start 2171875), likely position-fallback misses worth checking against
      `docs/methods_position_fallback_merge.md`; (b) a `P9313name` or `PMT_`
      tag claimed by two genes (`PMT_0166`/`PMT_2291`, `PMT0837`/`PMT1609`,
      `PMT1389`/`PMT1390`, `PMT_2023`/`PMT_2022`, `PMT2133`/`PMT1611`, …),
      needing the same position arbitration row by row. Low value; the conflict
      mechanism already refuses them. Experiment harness: rerun steps 3+4 with
      `--strains MIT9313 --force --no-ipg` and diff the resolved CSVs.

## Measured and parked (revisit only with a concrete use case)

Each was measured and judged not worth landing; the bullet keeps the numbers so a later
revisit starts from them.

- [ ] **MEROPS GO bridge — rejected on measurement (2026-08-18), revisit only
      with a concrete use case.** All-kingdom member rollup yields median 19 /
      max 389 GO terms per family incl. eukaryote-only terms; completeness win
      is 338 genes (~8%) vs the 1,311 that justified TCDB's GO bridge. Needs a
      filtering design (e.g. >= N supporting identifiers) before it can land.
      → `docs/superpowers/specs/2026-08-18-merops-pfam-bridge-cleavage-design.md`

- [ ] **Multi-source `Gene_has_ncbifam_family` — measured 2026-08-28, deferred.**
      The edge is `interproscan`-only; two other sources name NCBIfam/TIGRFAM
      families and were checked because the TIGR-role merge discards them.
      Cyanorak `protein_domains` `TIGR*` tokens are **93% already in** the
      gene's InterProScan hits (1,244 extra ids over 903 genes, Pro/Syn only).
      PGAP `inference` HMM ids are **84% `NF*` `domain` / `PfamEq` models that
      InterPro's NCBIfam member DB excludes by design** — 0 of 1,860 `PfamEq`
      and 108 of 14,234 `domain` families are ever observed across 43 genomes,
      and the ids interleave numerically with observed ones, so this is a
      deliberate member-DB scope difference, **not a version gap**. Adding both
      would buy corroboration only (~480 TIGR + ~205 `NF*` PGAP confirmations)
      and no new families of consequence. If ever done, gate on `for_naming` /
      family-grade `family_type`s rather than ingesting every token.
      → `docs/superpowers/specs/2026-08-28-tigrrole-hierarchy-ncbifam-bridge-design.md` §2
      ("Dropped sources"), `docs/kg-changes/tigr-role-bridge.md`

- [ ] **NCBIfam→GO bridge — rejected on measurement (2026-08-18), revisit only
      with a GO-corroboration design that discounts same-scan sources.**
      `hmm_PGAP.tsv`'s curated per-family `go_terms` are already parsed into
      `cache/data/ncbifam/ncbifam_reference.json` (11,480 families, 8,279 NF* +
      3,201 TIGR*) but unused; 3,387 of our 4,957 observed families carry GO
      (~8.3K would-be bridge edges). Measured over all 47,324 genes with an
      NCBIfam edge: 120,222 candidate (gene, GO) pairs, **93% already on the
      gene** — and 77% of that corroboration is circular (the existing edge
      already lists `interproscan`, the same scan lineage that would deliver
      the bridge; eggNOG-Pfam/InterPro-Pfam one-source precedent). Informative
      additive content: 7,118 pairs (2,617 refinements + 4,501 novel; 1,429
      coarser no-ops) across 5,618 genes; dark-gene rescue (no GO at all →
      gains a specific level ≥ 4 term) is **344** — at the MEROPS-GO rejection
      line (338) and far under TCDB's justifying 1,311. Independent (non-scan)
      corroboration exists (25,978 pairs, ~24.4K single-source terms could gain
      a second voice) but has no consumer until a GO evidence-score design
      exists. The `ncbi` GFF GO source is the same curation lineage frozen at
      assembly-annotation date, which is why the marginal gain concentrates on
      old assemblies. The same measurement covers the alternative of folding NCBIfam
      GO into gene `go_terms` in the step-2 merge (InterPro Layer B pattern; today
      `enrich_interpro_fields` uses `ncbifam_reference.json` for naming only). NCBIfam
      **EC** propagation was never measured; do that first if this is revisited.

- [ ] **InterPro MetaCyc pathway xrefs — measured 2026-08-18, benefit is thin;
      revisit only with a concrete use case.** Populated in
      `cache/data/interpro/interpro_reference.json` (`pathways`, 5,091 entries)
      but not in the graph. InterPro ships no KEGG xrefs, so this would be a new
      pathway vocabulary rather than an extension of the KO-derived layer.
      Measured over all 42 strains (124,751 genes): 23,744 genes would gain a
      MetaCyc pathway, but 76% already have a KEGG pathway (and the delivery is
      entry-level family inference, weaker than the per-gene KO layer). The
      no-KEGG win (5,836 ungated / 3,792 FAMILY-gated) is driven by fold-level
      superfamilies with heavy fan-out (p90 = 55 pathways/gene among gainers);
      the truly dark-gene rescue (no KEGG *and* no GO) is **554 ungated / 271
      FAMILY-gated** — MEROPS-GO-rejection territory (338) vs the 1,311 that
      justified TCDB's GO bridge. Practical blocker: `interpro.xml` xrefs are
      bare dbkeys (no name attribute), and MetaCyc pathway names are
      registration/license-gated, so nodes would ship as unreadable `PWY-XXXX`
      ids. Reactome remains excluded by default (species-expanded, noisy for
      marine bacteria).
      → `docs/kg-changes/interpro-multi-ontology.md` (supersedes
      `interproscan-extension.md`)

## InterPro / NCBIfam follow-ups

Merged in from `plans/interpro_redesign_backlog.md` (2026-11-11; that file is retired).
Origin: the 2026-08-17 multi-ontology redesign
(`docs/superpowers/specs/2026-08-17-interpro-multi-ontology-redesign-design.md`,
`docs/kg-changes/interpro-multi-ontology.md`); all triaged OK-to-defer. The NCBIfam→GO,
MetaCyc and multi-source NCBIfam items sit under "Measured and parked" below.

- [ ] **antiSMASH BGC detection.** `/add-a-tool` candidate: siderophore / vitamin
      cross-feeding currency; per-genome region calls (a new calls.json shape, per the
      add-a-tool table).
- [ ] **Further member-DB elevation** (PANTHER, HAMAP-as-ontology, CDD, folds …). Each is one
      merge-config line + a small adapter under the faceted design. Only on demonstrated need.
- Not a task, watch note: if several adapters ever need the same pruned InterPro tree,
  materialize a committed pruned artifact then (spec §3.2). (The `acc_to_ipr` last-write-wins
  check in `ncbifam_adapter.get_edges` was re-run after the 2026-11-18 IPS6 rescan: 0 of 2,706
  NCBIfam accessions map to two InterPro entries over 118 strains; re-run after the next rescan.)

## GEO processed-supplements drop

Deferrals created by the 2026-08-19 execution pass of
`plans/geo_paperconfig_updates.md` (the "easy parts" shipped; these did not).
Section references below are into that plan file, which holds the full designs.

- [ ] **Johnson 2026b — diel periodicity metrics (§2.1B).** `media-3`
      `all_cosinor_fit` (1,872 rows) → `derived_metrics_table` with 2–3 numeric
      metrics (`diel_acrophase_rad` new, `diel_amplitude`, `peak_time_h`).
      Design fully written; deferred as a scope choice (only §2.1A DE shipped).
      → `plans/geo_paperconfig_updates.md` §2.1B

- [ ] **Johnson 2026b — MED4 iModulons as `gene_clusters` (§2.1C).** 32 modules,
      1,011 membership rows already long-form in `media-8`; per-module
      descriptions transcribed from the published `iModulons` sheet (no LLM).
      The one genuinely new mechanic of the GEO drop (multi-membership +
      signed `gene_weight` as `score_col`); check `Gene_in_gene_cluster` 1:1
      assumptions in MCP/explorer before wiring. PCC7942's 78-module model and
      the `media-5` module↔module homology ride behind it.
      → `plans/geo_paperconfig_updates.md` §2.1C–D

- [ ] **iModulon activity layer (D5).** The A matrix (32 modules × 248 samples)
      and DIMA tables have no schema slot — a measurement whose subject is a
      gene set. Needs its own spec; preferred shape is a `MetaboliteAssay`-style
      assay node. Settle together with the TF-binding-site layer, where a
      `RegulatoryModule` promotion becomes worth revisiting.
      → `plans/geo_paperconfig_updates.md` D5

- [ ] **Hackl 2023 — antisense DE arm (D8, open).** Three antisense DESeq2
      tables report DE of the antisense transcript at a sense gene's locus;
      recommended encoding is separate Experiments whose `name` /
      `table_scope_detail` say "antisense-strand transcription at this locus".
      Sense arm shipped without it.
      → `plans/geo_paperconfig_updates.md` §2.5 + D8

- [ ] **Hackl 2023 — MIT1327 island remap.** Hackl used a different MIT1327
      assembly (2.58 Mb / 23 contigs vs our `GCF_001632125.1` / 31); its 11
      islands need a contig+coordinate remap before transfer. The other 11
      strains' islands shipped.
      → `plans/geo_paperconfig_updates.md` §2.4 + Tier 3

- [ ] **munoz 2022 (GSE154594).** Environmental station-ALOHA samples on a
      custom Agilent array (`GPL28884`); needs probe→gene mapping AND a
      reference-proteome-match-style organism (`Marinobacter (MarRef v6)`
      precedent), plus a 129 MB RAW.tar download. A different kind of
      integration — needs its own plan, not a strain add.
      → `plans/geo_paperconfig_updates.md` Tier 3;
      `docs/kg-changes/reference-proteome-match-organisms.md`

- [ ] **TSS / operon / UTR / ncRNA entity layer.** No node types today. Would
      serve Voigt 2014 (TSS/operons/UTRs/ncRNAs — shipped only as reduced
      per-gene scalars, §2.6), Steglich 2010 (operon half-lives, MOESM6/7) and
      Doron 2016 (45 asRNAs, moesm38) together — three papers in hand is what
      makes it a spec rather than a one-off.
      → `plans/geo_paperconfig_updates.md` Tier 3 + §2.6

- [ ] **TF binding sites / regulator→target layer.** Johnson `media-4` (75 RpaB
      sites with coordinates, motif, q-value) + `TF_regs` on every iModulon.
      The KG has no regulator→target edge. Related to D5 — an iModulon's
      regulator and a TFBS are two views of the same missing edge; settle the
      two specs together.
      → `plans/geo_paperconfig_updates.md` Tier 3 + D5

### Post-review additions (2026-08-19 subagent review of all wired paperconfigs)

- [ ] **Voigt 2014 — Table S7 conserved-TSS ortholog comparison.** Per
      MED4↔MIT9313 ortholog pair: TSS distance in each strain + delta.
      Reducible to a promoter-conservation DerivedMetric, but a two-strain
      fact sits awkwardly in DerivedMetric's single-organism shape — needs a
      small design decision before wiring. Table S8 (prochlorosin/procA TSS
      scalars) also skipped: mostly new-annotation genes absent from the gene
      layer, near-zero resolution expected.
- [ ] **Hackl 2023 — tycheposon element catalog (`pro-623-elements.tsv`).**
      937 elements with coordinates; contigs of 7 deployed strains appear
      (AS9601, MIT0604, MIT1314, MIT9303, MIT9312, MIT9313, RSP50 + excluded
      MIT1327). Could ride the same coordinate-containment machinery as the
      islands (cluster_type e.g. `tycheposon_element`) — arguably the paper's
      core contribution. mmc3 (HMM profiles) / mmc4 (element-type summary) /
      mmc5 (RT-qPCR primers) reviewed and correctly out of scope.
- [ ] **Johnson 2026b — `media-7` per-iModulon enrichment tables** (GO / COG /
      KEGG-Module / KEGG-Pathway per module). Not independently wired-worthy —
      should feed the §2.1C cluster `functional_description`s when 2.1C lands.

## Analysis-driven asks — pro_n_import_coculture (2026-10-13)

Filed from `multiomics_analysis/analyses/2026-10-06-pro_n_import_coculture/gaps_and_friction.md`
and `docs/methodology-review-2026-10.md` (round-2 review). Only the KG-side items;
the explorer tool bugs (non-unique paging sort, `gene_neighbors` window OOM, silent
`min_gene_set_size` defaults, `metabolite_elements` drop count, flat `list_metabolites`
reach) are filed in the explorer repo. Sizes below were measured on 2026-10-13 against
the committed caches, not taken from the log. Ordered by proposed priority.

**P2 — needs a design pass**

- [ ] **TCDB substrate plausibility per gene** (the one live part of the old "Deferred TCDB
      spec"; its `substrate_depth` / `substrate_breadth` / most-specific-reach / name-hygiene
      items were removed or fixed by 3a and the 2026-10-24/25 TCDB review). Since 3a a gene
      reaches only the substrates of the `tc_system` it hits directly, but a system's TCDB
      substrate list can still be broader than the gene's biology (MED4 cyn system 3.A.1.16.1
      reads as a nitrate/nitrite porter in a strain with no nitrate assimilation; NitT/TauT is
      genuinely bispecific). Candidate signal, post-import, feasible on canonical identity:
      `catalysis_support ∈ {corroborated, uncorroborated}` on the (gene, substrate) pair = the
      same organism has a `Gene_catalyzes_reaction` touching that metabolite. Probably belongs
      in the 3b design. → friction log 2026-10-06 "TCDB most-specific substrate for MED4's cyn
      system", `docs/kg-changes/tcdb-cleanup.md`

- [ ] **ChEBI roles on `Metabolite` (curated allow-list) — measured 2026-10-14, deferred from
      the metabolite identity + classes spec.** ChEBI `has_role` is a facet ("what it does / is
      used for"), not a class, and the step-6 ChEBI cache will already hold it. Raw: 1,562 of
      2,985 ChEBI-linked metabolites carry ≥ 1 direct role (508 distinct), but 2,269 assignments
      are organism-observation roles ("mouse / human / *E. coli* / yeast metabolite") and much of
      the rest is pharmacology. A rule-based filter (biological + chemical role, minus the
      "metabolite" subtree) still leaves 578 metabolites (19%) / 328 roles, dominated by drug
      roles that ChEBI files under *biological* role (antibacterial 81, anti-HIV 41, analgesic 38;
      CO₂ → "analgesic", ammonia → "NMR chemical shift reference compound"). A useful version
      needs a **curated allow-list of ~15–20 roles** (cofactor 74 rolled up, coenzyme 12,
      prosthetic group, antioxidant 52, nutrient / micronutrient 33 / 26, toxin 15, signalling
      molecule 10, siderophore 8, osmolyte 8, xenobiotic, pigment). Shape:
      `Metabolite_has_chemical_role` edges → the existing `ChemicalRole` nodes (introduced by
      the identity spec for TCDB role-typed substrates), direct assertions only,
      `sources: ['chebi']`, `evidence: 'curated'`. This is a different edge type from
      `Tcdb_family_transports_chemical_role`: "has the role" vs "transports something with the
      role", joinable on one node.
      → spec `docs/superpowers/specs/2026-10-13-metabolite-identity-and-classes-design.md` §13

- [ ] **Metabolite identity follow-ups (deferred from the 2026-10-14/15 implementation reviews).**
      None blocked the merge (final review triaged all as "can wait"); grouped by what they touch.
      → plan `docs/superpowers/plans/2026-10-14-metabolite-identity-and-classes.md`;
      `docs/kg-changes/metabolite-identity-and-classes.md`
      - *Curation to confirm (researcher call).* cyanocobalamin → `C02823` overrides the Kujawinski
        export's `C08230` (hydroxocobalamin); chitotriose → `chebi:143141` (triacetyl form);
        "nicotinamide adenine dinucleotide" → NAD⁺ `C00003` while the export's "NAD pos" rows keep
        NADH `C00004`; Biller "Vitamin B3" → nicotinate `C00253` (Ingalls standard). All in the
        papers' `metabolite_aliases.yaml` with reasons; re-run step 6 after any change.
      - *Semantics.*
        - `names._GEOMETRIC` also strips ring cis/trans (relative configuration, i.e. diastereomers),
          so e.g. `C04314` cis-1,2-dihydronaphthalene-1,2-diol → `C06205` lost its stereo link.
          **Measured 2026-11-29:** of the ChEBI pairs (with KEGG xrefs, touching a KG compound)
          that the name rule calls geometric, 38 differ only in the InChI `/b` layer (double bond,
          correct), 3 differ in `/t` (wrong; all hydroxyproline: C03440/C03651, C01157/C01015 ×2),
          plus C04314/C06205, which the scan misses because CHEBI:15561 has no InChI (its sibling
          CHEBI:44343 does, with a `/t` layer). Names cannot separate the cases; structure can.
          Fix: keep the name test but call a pair geometric only when the two nodes' terms do not
          differ in the `/t` layer. Needs a `/t` field in `chebi_metabolite_xrefs.json` (raw
          `chebi.obo` carries `chemrof:inchi_string` for 190K terms; the cache keeps only the
          key), the three call sites in `stereo.py` (`is_geometric_pair`, `stereo_distinct_kegg`,
          `kegg_stereo_forms`), tests, and `--steps 6 --force` with a diff of the stereo edges.
          Measurement script: rebuild from this note (parse obo, group by InChI main layers,
          compare `/b` vs `/t|/m|/s`).
        - ~20 abstract KEGG compounds with no formula and no ChEBI class term (`C00028` Acceptor,
          Quinone, …) are `structure_kind = defined` by default; consider a curated list or a
          KEGG-name rule.
        - `member_basis` records the first link that touched a member, not the link that attached
          it to the canonical node (manual-first ordering can misattribute); a manual merge
          blocked transitively by `keep_separate` is silent (no report entry).
        - Remap fallback basis labels are approximate (conjugate / zwitterion relocations read
          `chebi_primary_id` / `rekey_chebi_kegg_xref`); `repoint_reason`'s `identity` / `rekeys`
          parameters are unused.
        - Committed ChEBI cache lacks `CHEBI:176566/176629/176584/10809`, so a cache-only rerun
          (raw obo unavailable) could relabel 3–4 remap rows.
        - `identifier_tokens` includes bare ChEBI numbers, so digit-only full-text queries match
          them — document in the explorer contract.
      - *Test gaps.* `download_chebi_obo` / `download_compound_brite` / `metabolite_identity_tsvs.py`
        edge cases; stale `keep_separate`, 3+-member union, `member_basis`, tie-breaks;
        first-block-mismatch stereo link; boolean assay-edge `ValueError`; validator non-str key /
        missing `id` / cross-file `name_key` conflicts; ChemicalRole multi-parent is_a; the
        `tests/kg_validity/snapshot_data.json` re-sample dropped `data_source:merops_diamond`.

**P3 — large or blocked on researcher input**

- [ ] **Culture-level measurement node type.** Cell counts, N biomass, DON and
      fluorescence have no target entity (every measurement edge points at a
      Gene or a Metabolite). Needs a node off Experiment (organism, condition,
      culture/bottle id, time, growth phase, value, unit,
      `value_kind ∈ {measured, derived}`, extraction method + uncertainty since
      most papers publish growth only in figures) plus a paperconfig entry type,
      and a sample-level link from omics samples to their culture measurements.
      Medium NH₄⁺/NO₃⁻ could ride `metabolite_assays_table` today **except** that
      `compartment: spent_medium` was pruned from the vocabulary on 2026-08-29
      (DOC-004) and must be re-added in both `controlled_vocabularies.yaml` and
      `vocab/non_de_evidence.py`. Blocked on the researcher: measured vs derived,
      the NH₄⁺ rerun reconciliation, fractional days vs omics day labels, and
      whether the Weissberg CC1A3 data is published or loaded as unpublished.
      → friction log 2026-10-12 "The anchor study's culture measurements are not
      in the KG"; `docs/kg-changes/metabolomics-extension.md` (advises a separate
      type, not an extension of `MetaboliteAssay`)

**Reframed — no KG change**

- KO coverage of transporters: `amt1` (PMM0263) carries K03320 and TC 1.A.11;
  what it lacks is a KEGG *pathway*, because KEGG files transporters under
  BRITE (`ko02000`), not pathway maps. Use `Kegg_term_in_brite_category` for the
  transporter ↔ enzyme link; a doc line in `docs://analysis/metabolites` is the
  fix. No KEGG reactions on di/tripeptides is upstream KEGG.
  → friction log 2026-10-08 open items 6–7

## Transport programme (design `docs/superpowers/specs/2026-10-18-go-transport-substrates-design.md`)

- [ ] **Project 3: TCDB nodes/edges redesign** — split 2026-10-22 into three; 3a (TCDB cleanup) done 2026-10-23 → `docs/kg-changes/tcdb-cleanup.md`:
  - [ ] **3b gene transport layer** (needs its own design): entry via TCDB, KEGG BRITE, transport Pfam/InterPro domains, Cyanorak Q roles, GO; per-gene subunit role, purpose, direction, confidence; no per-gene compound edges. Answer keys: the two `multiomics_analysis` transport analyses (2026-10-06 N import, 2026-07-06 Alteromonas carbon) and the Ford 2021 SBP table (`data/Synechococcus/papers_and_supp/Ford 2021/`). POC + draft paper section: claude.ai artifact PKYdYsmr4YefKhCBmemAqA.
    - [ ] Reciprocal check recall cost (from project 2): ~2,990 gate-passing proteins fail it corpus-wide, ~1,300 hold-out ones with transporter-like products (paralogous ABC components in heterotrophs). Decide in the 3b design (e.g. family-level reciprocity) — measured, not tuned.
  - [ ] **Systems project** (after 3b): group genes into transport systems (genomic neighbourhood + subunit role + shared TCDB lineage, as both analyses did) and assign substrates per system from the binding protein; per-gene `Gene` → `Metabolite` transport edges belong here.
- [ ] **Catalysis-only pathway creation — needs scoping, not agreed** (raised 2026-10-23). Today a pathway enters the KG via catalysis (gene KO/reaction), transport (any TCDB substrate under kept nodes) or papers (measured compounds); the GO route already never creates pathways. 66 of 452 pathways have no gene (animal signalling via Ca²⁺/Na⁺/K⁺/Cl⁻/cAMP/DAG, antibiotic and plant secondary-metabolite biosynthesis via efflux substrates). Proposal: only catalysis creates pathways; transported/measured compounds still get `Metabolite_in_pathway` to existing ones. Open: is a measured compound's pathway useful context even with no gene? Overlaps the category filter. The 2026-10-15 Phagosome / Focal adhesion pull-in (Deferred TCDB spec item (f)) is resolved by 3a itself: dropping the class-level roll-up removes 65 off-target transport-only Metabolite nodes and exactly 3 gene-less pathways (Phagosome, Focal adhesion, chondroitin sulfate GAG biosynthesis); the other 63 gene-less pathways remained for this item. After the KEGG category filter (2026-10-24) dropped 32 of them, **31 of 267 pathways have no gene** (measured on the 3a graph): 16 Metabolism (antibiotic / plant / fungal secondary metabolites, steroid hormones, heparan sulfate, GPI anchors, bisphenol), 9 Environmental Information Processing → Signal transduction (MAPK, ErbB, Ras, mTOR, Wnt, Hedgehog, TGF-beta, VEGF, sphingolipid), 6 Cellular Processes (yeast cell cycle, cellular senescence, actin cytoskeleton; Transport and catabolism: autophagy other / animal, endocytosis).
- [ ] **TCDB substrate overrides — needs curation and scoping** (decision 2026-10-25: we do not silently fix TCDB's mistakes in code). The review found ~60 upstream errors on gene-carrying systems (findings: session scratchpad `tcdb_review/findings_substrate_biology.json` + `findings_resolver_identity.json`; re-derive if lost): wrong ChEBI ids (PstABCS 3.A.1.7.6 → triphosphate, 100 genes; DAPI given as nifedipine 3.A.1.106.5 / 2.A.7.1.11; TPP = tetraphenylphosphonium read as thiamine diphosphate 2.A.7.1.10/.11; AmtB methylammonium as tetramethylammonium; PhnCDE 3.A.1.9.1 → iron(3+); UDP-sugar for a free sugar on 3.A.1.2.22/.24/.25/.27, SemiSWEET 2.A.123.2.2; ThiXYZ 3.A.1.17.13 → riboflavin; PcaM 3.A.1.4.7; CHEBI:35274 "ammonium ion derivative" for ammonium; safranin O = phenosafranine; diaminopimelate → 7,8-diaminononanoate on CysXYZ 3.A.1.3.10; arsenopyrite on ArsAB 3.A.4.1.1), non-transported compounds (PSII O₂/plastoquinone 3.E.2.2.3; Mla tetracycline from mutant phenotype 3.A.1.27.3; fructose 6-phosphate on MurJ 2.A.66.4.x), and missing substrates (F-ATPase 3.A.2.1.10 none; tetracycline on TetA 2.A.1.2.4; Fe-pyochelin on FptA 1.B.14.1.8). Scope: a `config/tcdb_substrate_overrides.yaml` (replace / remove / add per system, reason + reference), reported in the identity report, and reported upstream to TCDB. Also ChEBI-side: "corrinoid" → C06021 "Co(I) corrinoid protein" via ChEBI's own KEGG xref (3.A.1.14.9).
- [ ] **Project 4: transport-analysis recipe** (`docs://analysis/transport`, explorer-owned).
- [ ] **Direction gap**: no project answers question 3's "in which direction"; GO target start/end location is too sparse (5 MED4 import annotations, one gene).
- [ ] **GO taxon-constraint flag**: 1,912 of 1.4M gene to GO annotations violate a GO taxon constraint; flag on the gene to GO edge.
- [ ] **GO MF to Rhea / EC / KEGG reaction xref bridge** (unmeasured).
- [ ] **Obsolete gene GO annotations** (pre-existing, found in Task 0): ~330,594 gene `go_terms` in the merged annotations reference ids not live in GO 2026-07-26 (139K obsolete with no replacement, 145K with a single `replaced_by`, 45K `consider`-only); alt-id annotations are remapped (23,462), the rest dropped at build, before and after the refresh. Source annotations (eggNOG, UniProt, Cyanorak) carry old ids; consider a `replaced_by` remap or refreshing the sources.

## Paper batch 2026-10-28 — tables that need a new concept

Deferred from the 2026-10-28 paper batch (Manck 2020, Tetu 2009, Barber 2026, Ferrer 2020,
Durham 2015, Rubin 2015, Oleza 2012, Ostrowski 2010, Oleza 2015b, Koch 2019, Koch 2020,
Doré 2020/2023, Schroer 2023). Rule applied: wire what fits existing concepts; a table that
would need a new KG concept waits here instead of being forced.

- [ ] **Cross-strain protein families (multi-organism clusters).** Manck 2020 Data Set S3:
      1,804 TonB-dependent transporters over 31 *Alteromonas* genomes in 98 sequence-similarity
      network clusters (user: TBDTs are important). `gene_clusters` / `ClusteringAnalysis` is
      single-organism, so one cluster spanning strains has no home; options: a multi-organism
      ClusteringAnalysis, or attaching to OrthologGroup-like family nodes. In-KG strains: ATCC27126,
      AD45, BS11, AltDE1 resolve today; AltDE (`MADE_00089`, our assembly has only `MADE_RS`) and
      HOT1A3 (IMG `Ga0125132_`) need diamond `id_translation`s. Would make EC673 + the other 24
      genomes worth onboarding. Same concept covers Barber 2026's TRAP sequence-similarity-network
      sheet (Supplementary Data 3). → `data/Prochlorococcus/papers_and_supp/Manck 2020/paperconfig.yaml`
- [ ] **Curated transporter → substrate tables (Schroer 2023).** Table S1: 128 *R. pomeroyi*
      DSS-3 organic-carbon influx transporters, each a multi-locus unit (`SPO0050; SPO0051; ...`)
      with a mutant-confirmed substrate. Needs a transporter-unit concept and a substrate link to
      `Metabolite` (not a free-text category). Also the natural answer key for transport 3b
      validation. (Ford 2021's SBP classes shipped as categorical metrics — this is the
      substrate-linked, experimentally confirmed version.) → `plans/transport_validation_publications.md`
- [ ] **Unnamed natural-community partner + seawater-origin treatment (Oleza 2012).** DSS-3
      whole-cell proteome, 20 h in natural seawater from 4 Marseille sites, Table S2 panels A-J
      (PatternLab AC-test, p < 0.01 and |FC| ≥ 2). A-D = natural community present vs 0.22 um
      filtered (needs a treatment organism for "natural seawater microbial community"; H-J need it
      as background); E-J = beach / ferry basin / marina vs cape seawater (anthropogenic nutrients
      + copper; no `treatment_type` fits, `chemical` is a stretch). Parsed CSV is ready
      (`oleza2012_table_s2_wide.csv`, builder `build_oleza2012_table_s2.py`; 10 contrasts, log2).
      Once both concepts exist: 4 experiments, PROTEOMICS, `control_timing: matched`. Tables S3
      (30 one-shot conditions) and S4 (fractions incl. exoproteome) also unintegrated.
- [ ] **Ortholog-group-level genomics (Doré 2020, Doré 2023).** Core/accessory genes, genomic
      islands, phyletic patterns and eCAG modules keyed by Cyanorak CLOG cluster x genome. The KG
      has no attachment at OrthologGroup level for a paper's classification.
- [ ] **Formula-level metabolite features (Koch 2019, Koch 2020).** FT-ICR-MS exometabolomes
      give molecular formulas (thousands of masses per strain/phase) with no compound identity;
      `metabolite_assays_table` needs a resolvable metabolite. Needs a formula-feature concept.
- [ ] **Non-gene genomic features (Rubin 2015).** sd04 ncRNA essentiality, sd05 upstream
      regulatory-region essentiality, sd06 essential intergenic regions: no Gene nodes to attach to.
- [ ] **Bacteroidetes ortholog level (Ferrer 2020 *Polaribacter* MED152).** Full RNA-seq table in
      coculture with *T. pseudonana*; MED152 would join only at Bacteria-level COGs (no family
      level in `ORGANISM_GROUP_LEVELS`). Revisit with a second flavobacterial paper/strain.
      (*Stenotrophomonas* SKA14: skipped, off-theme.)
- [ ] **Knocked-out gene link for `mutant` experiments.** Tetu 2009 (phoB SYNW0947, phoR SYNW0948)
      and Ostrowski 2010 (ptrA SYNW1019) name the deleted gene only in experiment text; an
      Experiment → Gene "knocks out" edge would make mutants queryable by gene.

Smaller ID follow-ups from the same batch (not concepts, just mapping work):

- [ ] Rubin 2015: ~57 PCC7942 chromosomal genes have no bridge from the old GCF_000012525 tags to
      the GCF_014698905 (`H6G84_`) assembly — needs a protein-sequence `id_translation`.
- [ ] Ferrer 2020: 48 DSS-3 SPO tags absent from the current annotation; Oleza 2015b: 14 WH7803
      YP_ accessions skipped (paralog ambiguity).
- [ ] IPG legacy-accession bridge gaps: WH8102 NP_ maps only to the GCA `CAE` accession
      (`find_assembly_match` vs the GCF returns None) and `ZP_` is not matched by
      `looks_like_legacy_protein_acc` — Oleza 2015b used diamond instead. **The two are one fix**
      (measured 2026-11-11): IPG returns retired `ZP_` accessions with only an INSDC row on the
      paired GenBank assembly (`ZP_01467679.1` → `EAU71572.1` on `GCA_000153805.1`, which
      `genomic_gca.gff` anchors to `BL107_12230`, the gene diamond chose), so adding `ZP_` to the
      regex alone does nothing. Accepting the same-number `GCA_` as the target assembly is not
      small: over the cached IPG bodies it would newly match up to ~3.7K accessions on 34
      strains (WH7803 1,161, DSS-3 861, BS11 137; upper bound — the cache is not keyed by
      strain), re-resolving paper rows through each strain's GenBank annotation. Needs a
      measured step 3 + 4 run (`/omics-edge-snapshot` before/after). No paperconfig types a
      `ZP_` column `protein_id_refseq` today.
      → `multiomics_kg/utils/ncbi_protein_xref.py` (`LEGACY_PROTEIN_ACC_RE`, `find_assembly_match`)
- [ ] Oleza 2015b and Oleza 2017: PatternLab TFold raw p-values are mapped to
      `adjusted_p_value_col` (open policy item).

## DE table quality — follow-ups (spec `docs/superpowers/specs/2026-11-18-de-table-quality-design.md`)

The first delivery is the mechanism plus the cases the spec names (spec §7.6). Everything below
was deferred out of it on 2026-11-19. Done since: the caveat backfill reviewed all 193 DE
experiments (spec §3.4 suspects included), and low-signal level columns are declared in 10
papers. Zero-count fold-change magnitudes stay under KG semantics.

- [x] **Control-arm growth phase is not queryable (spock hli_light_stress re-check, 2026-11-30).**
      Closed 2026-11-30 without a new field: `design_notes` (required on every `baseline` / `mixed`
      experiment, in `experimentFullText`) already names the control arm's sampling time and growth
      phase on all 28 of them; the validator now warns when one names no `growth_phase` term. A
      filterable `control_growth_phase` would only add exact filtering over 28 experiments.
- [ ] **Two table rows → one gene: 14 edges left over 3 papers (2026-11-25).** Root-caused and
      fixed where the second row was a resolution error (85 → 14 colliding edges; step-4
      `enforce_one_row_per_gene` + Domínguez / Ferrer / Coe builder fixes, CHANGELOG `### Data`).
      Left, because nothing in the data says which row is right: **Biller 2018** nirA PMN2A_1298 —
      two adjacent rows, identical in every id and annotation column, values differ (axenic 48 h
      6.47 vs 0); probably the NCBI/RAST doubling seen in Coe 2024 (same lab), but the table lost
      the model column; **Thompson 2016** — three rows whose locus tag is wrong in the source
      (PMM0870 rpmG vs an rpsR/S18 row, PMM0817 / PMM1399 hli paralog rows); fix only from the
      authors' feature ids. **Ma 2022** E. coli proteomics repeats are identical (INFO log only).
      Also unchanged: Fang 2019 PMT2276 is now unresolved, but its values run opposite in sign to
      PMT0173a (petL) at every time point, so it may be a different feature, not a second petL model.
      → `multiomics_kg/utils/gene_id_utils.py` (`enforce_one_row_per_gene`)

- [ ] **Low-signal follow-ups (2026-11-25, from declaring level columns).** Capovilla 2023
      would need a `_modified.csv` builder joining sd04 / sd05 VST counts (floors 5.84 / 9.85)
      into the DE tables. Al-Hosani 2015 drops 26 zero-arm rows with non-finite fold change
      (A9601_03971, A9601_15911 have p = 0: genes switched off in salt) — same family as the
      `#NAME?` loss in the caveat follow-ups. Validator QA counts footnote / blank rows as
      low-signal (Beliaev S5: 7 vs 5); the adapter does not. Not declared on purpose (no usable
      floor): Thompson 2016, Domínguez 2017 (significant-only tables), Fuszard 2012 (iTRAQ
      ratios; spec §4.4 wrongly lists it), Moreno 2023 (no zero floor in 115 of 120 columns),
      Koch 2019 (NSAF is proteomics, the contrasts RNA-seq), Capovilla 2023 (counts in separate
      files).

- [ ] **Caveat backfill follow-ups (2026-11-19 curation).** Found while reviewing; nothing here
      was changed. Agent reports: session scratchpad `curation/report_{A..G}.md` (not kept).
      - *Problems no caveat value fits* (candidate new values, decide before minting):
        Kratzl 2024 P. putida proteomics loads sheet 11 (232 proteins), whose values differ from the
        paper DAP list (sheet 12, 96; 15 missing, KG significant overlaps paper on 79) — "table values
        differ from the paper own DE list"; Hennon 2017 MIT9312 (26 vs 35) and Read 2017 down calls
        (125/160 vs 86/107) do not reproduce the paper counts under its own rule — "table does not
        reproduce paper counts"; Lindell 2007 stars increases only, so every decline reads not
        significant — "significance tested in one direction only"; Moreno 2023 / WH8102 single
        replicate spikes give large not-significant fold changes.
      - *KG data loss*: Moreno 2023 proteins absent from every replicate of one arm have published FC
        0, the builder turns log2(0) into NaN and the row is dropped (~8 rows, the strongest off
        responses); Al-Hosani 2015 two significant `#NAME?` (-Inf) rows dropped.
      - *Gene ID*: Thompson 2016 repeated rows (PMM0817, PMM1399 at 0.5 h; PMM0870 rpmG vs rpsR
        at 8.5 h) — see "Two table rows → one gene" above. (Domínguez 2017 / Coe 2024: fixed 2026-11-25.)
      - *Paperconfig text to check* (Ma 2022, Lindell 2007, Oleza 2017, Johnson 2026b and He 2022
        fixed 2026-11-29): Moreno 2023 design_notes say unpaired t-test (cyano) vs paired
        (heterotroph), and the heterotroph blocks use 3 of up to 6 raw runs undocumented; barreto
        2022 analysis ids say vs_axenic but the tables are partner minus mean of partners (renaming
        changes edge ids); Thompson 2016 key `light_stress_constant_dark_med4_rnaseq_dark` is the
        uninfected experiment (renaming changes the Experiment id); directory "Tal 2009" is Tai 2009
        (a path rename across configs). Stale READMEs: barreto 2022, Al-Hosani 2015, Hennon 2017,
        Moreno 2023 (growth_phase), Read 2017 (adjusted p confirmed).
      - *Borderline calls to revisit*: Moreno 2023 Alteromonas MED4 light/dark 5 mM and SS120 light
        5 mM (shifted but summed signal < 1.9x, untagged); Kratzl S. elongatus proteomics tagged on a
        9% gap; Tai 2009 tagged on the authors words only; He 2022 headline counts (525/277) are raw
        p < 0.05 while the KG uses the paper "highly DE" rule (81/30), untagged; Biller 2018 NATL2A
        axenic 48 h median -3.0 from library collapse, tagged only as low-count inflation;
        Aharonovich `inoc_05e6` (median -0.36) untagged; Weissberg 2025 HOT1A3 day 89 vs 11
        (median -0.36) untagged.
      - *Validator QA stated-count parser* (name / decimal / threshold false positives fixed
        2026-11-29): "516 down and 645 up significant" still reads only the last number (Ostrowski 2010).
- [ ] **Microarray probe-level features** (removed from the DE-table-quality spec 2026-11-19,
      §10): `Experiment.array_design`, shared-probe paralog twins (edge `shares_probe_with` +
      caveat), and the per-design gene universe (which genes a significant-only array table could
      have reported; explorer backlog 2d.5(b)). Deferred as complex for a handful of paralog pairs;
      until then a gene missing from a microarray table reads "not significant or not on the
      array" (`omics_type = 'MICROARRAY'`). If picked up, use **probe lists**, not inference from
      fold changes: the GEO platform tables (GPL5471 has 9,947 probe rows) or the probe lists some
      supplements carry. Findings from a 2026-11-19 GEO lookup: a GPL id does **not** identify an
      array (one per submission) — Affymetrix MD4-9313a520062 = GPL5471 (Lindell 2007), GPL11412
      (Thompson 2011; title doesn't name the design), GPL19747 (Bagby 2015, MED4 probes only), and
      Tolonen 2006 names MD4-9313 in its Methods; Affymetrix SYN-PHGa520786F = GPL19456 (Doron 2016);
      JCVI WH8102 19K v1.0 / v2.0 = GPL7448 / GPL7449 (Ostrowski 2010, Tetu 2009). Unresolved:
      Martiny 2006, Steglich 2006, Steglich 2010, Zinser 2009 (Affymetrix, probably MD4-9313), Tal
      2009. → spec §10
- [ ] **Value provenance fields F2–F6** from the explorer ask (how each value was made). Deferred
      as a possible later spec; F1 `fold_change_type`, F7 and F8 are done by this spec. Carry the
      explorer's shape requests into it (ask §6): F6 stores the control phase even when equal to
      the treatment's, `""` = unknown only; F3's `-1.0` sentinel is registered in the description;
      once F3 exists, `fold_change_provenance: significance_rule_differs_from_paper` is derived from it post-import, not
      curated. F5 (`paper_reported_significant_count`) would also replace the validator's parse of
      `table_scope_detail` free text for the "significant count far from the paper's" prompt
      (spec §11). → spec §2;
      explorer `docs/superpowers/specs/2026-11-18-kg-side-de-value-provenance-ask.md`
- [ ] **Revisit the existing recomputations under line B** (Aharonovich HOT1A3 ×2, Beliaev 2014,
      Fuszard 2012 NATL2A). Kept "for now" with `fold_change_provenance: computed_by_kg`; strict B would
      load the published values instead. → spec §1

- [x] **Resolve DE rows through the other `id_columns` when `name_col` is empty (paper review, 2026-12-02).**
      DONE 2026-12-02: `resolve_table` skips a row as `empty` only when `name_col` and every declared id column
      are empty (`row_has_no_id`). Step 4: +95 rows over 7 tables (Biller 2016 +5, Biller 2018 S3 +18, Coe 2024
      S2 +17 / S4 +45, Tetu 2019 +9, Capovilla 2023 MIT9313 +1), 0 lost, 0 moved; Moreno 2023's empty-name rows
      now read `unresolved` (their other ids match nothing). Same skip remains in the gene_clusters and
      derived-metrics resolvers (no case found there).

- [ ] **Fang 2019: 238 of 665 rows unresolved (paper review, 2026-12-02).** Investigated 2026-12-02: Fang
      writes `PMTnnnn`; the MIT9313 genes it names are keyed `PMT_nnnn`, and RefSeq lists the no-underscore
      form as an old locus tag only for PMT0001-2275 (199 rows). A blanket "insert/remove underscore" match
      was rejected (would recover 162 rows) — needs a sourced mapping instead. The other 76 rows have no Gene
      node: 35 tRNAs, 3 ncRNAs (incl. 6S RNA `PMT_ncRNA_Yfr7`), 25 `_pseudo`, 13 short 2003-annotation ORFs.

- [ ] **Ford 2021: record the Fig. 1 structural-relative star (optional).** The Fig. 1 caption marks SBP clusters
      with a structural relative (`*`); `build_ford2021_sbp_classes.py` drops it, so every `sbp_predicted_substrate`
      reads as equally unvalidated. Possible `substrate_basis` (`structural_relative` | `annotation_only`) per
      cluster from Fig. 1 cross-checked with Table 1; the starred clusters are only in the figure image.

## Explorer / MCP coordination

- [ ] **Apostrophes in Publication text: an encoding the explorer can undo (spock *hli* non-MED4 analysis, 2026-12-07; target alpha.10).**
      `_clean_str` turns `'` into `^` because BioCypher's CSV quoting can't hold a single quote. Titles
      and abstracts therefore reach the explorer and analysis references as "the ocean^s most abundant".
      A bare `^` can't be reversed safely, because a real `^` (superscripts, formulas) looks the same.
      Agree with the explorer on a token that never occurs in source text (for example a named
      sequence), use it for `'` on Publication title / abstract / description (other labels can follow),
      publish it on `Schema_info`, and have the MCP layer decode it. Check that the token survives
      `publicationFullText` tokenisation, so a search for "ocean's" still matches. Source:
      `spock_osnat/analyses/2026-12-04-hli_non_med4/gaps_and_friction.md` (Methods milestone).

- [ ] **KEGG KO catalogue as a `KeggKoCatalog` node (open-items spec X4 / K4, after alpha.10).**
      QA found KEGG-valid KOs (ArgZ K27545/K27542, tnaA K01667, tpl K01668, PAL K10775) that are
      absent from the KG, and "not in the KG" cannot be told apart from "not a KO". Agreed shape
      (2026-12-02, explorer + template): one node per build with `kegg_release` and parallel
      `ko_ids` / `ko_names` arrays from KEGG `/list/ko` (step 6 already fetches it for the
      deleted-KO check), so a tool call can say "valid KEGG KO, no gene in the KG carries it". Not
      KeggTerm nodes (they would inflate KO listings and enrichment backgrounds) and not on
      `Schema_info` (~27K ids on every `kg_release_info` read). Explorer side: backlog 2e.4
      (`search_ontology` / `ontology_term_details` not-found handling). Spec:
      `spock_osnat/docs/superpowers/specs/2026-12-01-open-items-synced-release.md` X4.

- [ ] **Explorer: treat `structure_kind = 'generic'` substrate targets as a class of compounds.** TCDB lists ChEBI structural classes as substrates (alpha-amino acid → C00045 on 76 systems, peptide, lipid, fatty acid, nucleoside …); they stay generic `Metabolite` nodes by design (classes, not placeholders), so a transport answer that lands on one should say "a class of compounds", not a single molecule. From the TCDB integration review (2026-10-25). Raised with the explorer as E1 of `multiomics_explorer/docs/kg-specs/2026-10-29-transport-small-followups-explorer-asks.md`.

- [ ] **File an upstream Bioregistry new-prefix request for `ncbifam`.**
      KG-SYNC-002 (2026-08-19) minted `ncbifam:` as a house colon-CURIE prefix
      for `NcbifamFamily` node ids — `ncbifam` is registered nowhere today
      (verified live against bioregistry, identifiers.org, and the Biolink
      prefix map; only `tigrfam` exists and its `^TIGR\d+$` pattern cannot hold
      NF accessions). NCBIfam is a real, active NCBI resource (InterProScan's
      member-DB name; successor of TIGRFAMs), so a registration request at
      https://github.com/biopragmatics/bioregistry (new-prefix issue template)
      would make the graph retroactively registry-correct. Suggested entry:
      pattern `^(TIGR|NF)\d+$`, homepage
      https://www.ncbi.nlm.nih.gov/genome/annotation_prok/evidence/.
      → explorer `docs/kg-specs/2026-08-19-presync-kg-asks.md` KG-SYNC-002 / §6
