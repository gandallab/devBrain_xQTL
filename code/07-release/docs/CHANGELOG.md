# CHANGELOG — shared/dev-brain-bulk/wen-science-2024

## 2026-12-21 · Release 3.1

- Restored two splicing labels before adjustment for study and rebuilt all eight splicing panels. Sample membership, gene and transcript results, genotypes and gene prediction weights match 3.0.
- Added ordinary nominal P cutoffs for splicing. For all 22 panels use `qval < 0.05` for significance. The fitted threshold pairs with `pval_true_df`.
- Corrected the reported maximum difference across indexed lookups. Each original lookup passed the same tolerance. See the [validation results](release_3.1/validation/README.md).
- Published the [analysis code](../release_3.1/README.md) and [release guide](release_3.1/README.md). The dataset remains on Respublica. The historical `wen_coloc` command still uses 2.1.

## 2026-12-16 · Release 3.0

The first GRCh38 rebuild used re-called HDBR genotypes, TOPMed imputation, dosage-based mapping in 22 panels and rebuilt gene prediction weights. This version remains available for reproduction. Both 2.1 and 3.0 retain the original splicing assignments.

## 2026-12-02 (cleanup: release 2.0 files superseded in 2.1 deleted)
- Decision (M. Gandal): delete the files superseded in release 2.1, as on 2026-11-29. 58 files, 3.7 GiB, listed with bytes, md5, reason and
  replacement in `99-superseded/DELETED_2026-12-02.tsv` (summary: `99-superseded/README.md`).
- `99-superseded/v2.0/` (44 files: the release 2.0 variant and intron annotation, the LD panel files with hg19 `.pvar` positions, wen_coloc v1.1,
  the release 2.0 hub runner files and table converter, and the SCZ example made with wen_coloc v1.1) deleted; a README is left in its place.
  The release 2.0 outcome of each SCZ feature stays in `05-example-runs/scz_pgc3_2021/` (`comparison_with_published_coloc.tsv`,
  `h4_changes_v2.0_v2.1.tsv`, `coloc_v2.0_vs_v2.1.tsv`).
- `MANIFEST/v21_final_backup/` (13 backups of pre-2.1 docs and manifests) and `MANIFEST/undo_v21_moves.sh` deleted (the script could no longer
  run correctly); release 2.1 is final. `MANIFEST/v21_moves.tsv` keeps the record of the 2.1 changes.

## 2026-12-01 (release 2.1: corrections after an external code review)
- `tools/wen_coloc` v1.2 (v1.1 in `99-superseded/v2.0/tools/wen_coloc_v1.1/`).
  - The QTL trait table holds every coloc-usable tested variant of the feature in the pair span. v1.1 passed only variants shared with
    the GWAS and the UKB LD panel, so the runner's QTL-side evidence gate could not see a QTL lead or QTL evidence on other variants.
  - Evidence gates on both sides (decision M. Gandal): the trait's lead variant, or a shared variant with r2 >= 0.8 to it, must be in the
    shared set; r2 from UKB EUR 20k for the GWAS, from the panel's own QTL samples for the QTL. With the hub default on the QTL side
    (lead + >= 95% of the regional ABF weight) 82.5% of SCZ pairs stopped at that gate.
  - The 0.5 variant-overlap minimum applies to the GWAS side only (runner patch 3, `min_overlap_traits`): with the full QTL table, the
    QTL-side variant fraction measures panel content (indels, variants the GWAS lacks), not lost evidence; the evidence gate judges that side.
  - QTL LD = mean-imputed Pearson r in the panel's samples (positive semidefinite by construction). New columns: per row
    `hits_r2_qtl_panel`, `low_cs_lead_r2`; per pair `qtl_gate`, `qtl_best_proxy`, `qtl_best_proxy_r2`, `qtl_lead_variant`, `qtl_lead_shared`,
    `gwas_locus_lead_in_span`, `gwas_region_lead_in_ukb`, `fraction_gwas`, `fraction_qtl`. The 39 v1.1 `coloc_all.tsv` columns keep their positions.
  - Palindrome strand check accepts only effect-allele frequency columns (v1.1 also accepted a MAF column, which cannot verify strand).
  - `coloc_hits_by_gene.tsv` keeps hits whose feature has no gene symbol (v1.1 dropped them, mostly sQTL introns).
- `tools/hub_colocalization/scripts/run_coloc.R`: patch 3 `min_overlap_traits` (md5 eb221ac3dc16678c8df4b207879fa362 ->
  c27ce59327a2a683516a9b05a1b0f009); new tests `test_overlap_traits.R`, `test_qtl_proxy_gate.R`. 9 test suites pass on the installed
  tools (`docs/release_2.1/test_results.tsv`).
- `02-annotation/`:
  - `variants_{mixed,eur,amr,afr}.tsv.gz`: `indel_alleles_inverted` is set for indels only (5,617-5,882 SNVs per set were flagged); other
    columns unchanged.
  - `features_introns.tsv.gz`: 845 minus-strand introns had start > end in GRCh38 (now start <= end); `lift_ok` TRUE 270,443 -> 271,099.
  - New `palindromic_swapped_snvs.tsv.gz`: the 1,321-1,430 palindromic SNVs per set with `match = swapped` on a minus-strand
    GRCh37->GRCh38 mapping; for 454-553 of them the effect/other labels are inverted. All are `coloc_usable = FALSE`.
  - New `hdbr_genotype_flags.GRCh38.tsv.gz`: 298,065 variants at which the HDBR genotypes are wrong (Known issue 8).
- `00_restricted/ld_genotypes/*.pvar`: POS is the GRCh38 position of the ID (v1 rows had the hg19 position); IDs, samples and genotypes unchanged.
- `00_restricted/sample_qc/` (new): RNA-versus-genotype identity of all 654 BAMs and the sample exclusions planned for release 3.0.
- `05-example-runs/scz_pgc3_2021/` re-run with wen_coloc v1.2 (settings otherwise unchanged): pairs 29,002 -> 34,345; complete 10,887 -> 11,993;
  review_required 5,021 -> 7,953; PP.H4 >= 0.8 credible-set pairs 356 -> 426 at 47 loci (92 genes); paper SCZ coloc features with
  PP.H4 >= 0.8 162 -> 195. Reasons per feature in `h4_changes_v2.0_v2.1.tsv`. The release 2.0 run is in `99-superseded/v2.0/05-example-runs/`.
- `docs/release_2.1/` (new): review report, HDBR genotype forensics, genome-wide fill-in calibration, verification table, release 3.0 plan.
- README: Known issue 8 (HDBR genotypes) added; Known issue 5 updated (all 654 BAMs checked); low-MAF fill-in calibration; QUICKSTART resources.
- Unchanged: every association in `01-coloc-ready/`, `feature_min_p`, TWAS weights and `00-original/`. Release 2.0 versions of replaced files are
  in `99-superseded/v2.0/` (map `MANIFEST/v21_moves.tsv`, undo `bash MANIFEST/undo_v21_moves.sh`).

## 2026-11-29 (cleanup: superseded files deleted)
- Decision (M. Gandal): delete every superseded file that is wrong, inaccurate or obsolete, leaving a README in its place. 127 files,
  373.6 GiB, listed with bytes, md5, reason and replacement in `99-superseded/DELETED_2026-11-29.tsv` (summary: `99-superseded/README.md`).
- `99-superseded/v1/` (83 files: release 1.2 coloc-ready tables, feature_min_p, ld_genotypes, variants, untested list) deleted; every v1 row is in the
  release 2.0 tables. `MANIFEST/undo_v2_moves.sh` deleted with it (it could no longer run correctly); release 2.0 is final.
- `03-twas-weights/predixcan/fetalBrain_geneWeights_predictDB.db` (public, sign-inverted) deleted; use the `.signfixed.db`. The original stays
  a GitHub release asset (md5 a47a347479e8d5de8d01175e609d3a86). `WARNING_predixcan_db_sign_inverted.txt` updated.
- `05-example-runs/archive_v1.0_scz_pgc3_2021/` (wen_coloc v1.0) and `archive_v1.1_scz_pgc3_2021/` (release 1.2 tables): data files deleted,
  README left in each (v1.1: headline numbers and the coloc.abf diagnostics kept). `scz_pgc3_2021/README.md` pointers updated.
- `tools/wen_coloc_v1.0/` code deleted (README left; code in devBrain_xQTL commit 4547fc0). `MANIFEST/*.bak_*` (16 backups) deleted;
  `MANIFEST/README.md` added. `FILES.tsv` / `MD5SUMS.txt` updated (84 rows removed, README/record rows added).
- Not deleted: `00-original/` (the paper's files; perm/eGene, conditional, SuSiE and TWAS results are still current) and the move records.

## 2026-11-29 (release 2.0, continued)
- `05-example-runs/scz_pgc3_2021/` re-run on the release 2.0 tables (wen_coloc v1.1, settings unchanged). The release 1.2 run moved to
  `05-example-runs/archive_v1.1_scz_pgc3_2021/`. Pairs 26,564 -> 29,002; review_required 6,502 -> 5,021; PP.H4 >= 0.8 credible-set pairs
  318 -> 356; proxy-based H4 pairs 63 -> 14; paper SCZ coloc features with PP.H4 >= 0.8 134 -> 162 (53 gained, 25 lost; reasons in
  `h4_changes_v1_v2.tsv`). Adds `coloc_v1_vs_v2.tsv`, `coloc_v1_vs_v2.png`, `review_required.tsv`, `loci_status.tsv`, `run_report.md`;
  `comparison_with_published_coloc.tsv` gains `outcome_release1.2`, `PP.H4_release1.2`; `coloc_validation.png` stays in the archive.
- `tools/wen_coloc/wen_coloc_submit_loci.sh`: memory tiers re-measured on the denser release 2.0 tables (4 of 221 SCZ loci ran out of
  memory at 6-12G). Now <= 3,000 GWAS SNPs 8G/12h, <= 4,000 10G/36h, <= 6,500 16G/48h, larger 24G/48h (was 6G/12G/24G, 24h).
  Measured peaks: 5.7, 7.0, 12.2 and 15.7G. Previous script: `MANIFEST/wen_coloc_submit_loci.sh.bak_release2.0`.

## 2026-11-28 (release 2.0: fill-in of the ALT-major coverage gap)
- `01-coloc-ready/`: the 22 tables now also hold the associations of every common SNV the 2022 pipeline dropped because its genome ALT
  allele is the major allele: 3,081,819,399 new rows (1.38-1.46 M SNVs per genotype set), mapped with the paper's samples, covariates and
  FastQTL settings. Same 21 columns; fill-in rows have `variant_id` = `chrN:pos:REF:ALT` and effect allele = genome ALT. v1 rows are
  byte-identical to release 1.2 (md5-checked), except that exact duplicate lines in the two sex-specific sQTL tables were removed
  (87,878,344 each). Total 19,836,799,996 rows.
- `01-coloc-ready/feature_min_p.*`: recomputed over v1 + fill-in; new columns `origin_of_min_p`, `min_p_v1`.
- `00_restricted/ld_genotypes/`: fill-in variants added (in-sample LD for `wen_coloc`); sample order unchanged.
- `02-annotation/variants_*.tsv.gz`: fill-in variants added; new column `origin`. `untested_common_variants.GRCh38.tsv.gz`: variants now
  tested removed (5,180,730 -> 3,333,311 rows).
- Release 1.2 versions of every replaced file are in `99-superseded/v1/` (moved, not copied); map in `MANIFEST/v2_moves.tsv`, undo with
  `bash MANIFEST/undo_v2_moves.sh`.
- Method, validation and run ledger: `docs/fillin_v2/`. Inputs restored for this from gandalNAS (10 phenotype beds, GTEx-fork FastQTL,
  ancestry keep lists): `globus/hoffman2_cindywen/isoform_twas/RESTORE_gandalNAS_2026-11-27_*`.
- Not changed: `00-original/`, TWAS weights, perm/conditional/SuSiE results (paper coverage).

## 2026-11-26 (release 1.2)
- `tools/wen_coloc` v1.1 (previous version kept as `tools/wen_coloc_v1.0/`). Automatic loci now span every P < 5e-8 GWAS variant +-500 kb
  (variants within 1 Mb of each other grouped; split at a >= 100 kb gap only above 6,000 SNPs), and features are selected by distance to
  any significant variant. v1.0 tested only lead +-500 kb while merging leads within 1 Mb, which left 33 SCZ signals (12 at P < 1e-10)
  0.5-0.9 Mb from a stronger lead in no window. `coloc_all.tsv` gains `hits_r2_ukb`; `n_cs_gwas`/`n_cs_qtl` are now filled (were always
  NA); the report job writes `coloc_hits_by_gene.tsv`; pair counts are per locus x pair.
- `05-example-runs/scz_pgc3_2021/` re-run with wen_coloc v1.1 (all 20 panels in one run); README, comparison with the paper and figure regenerated.
- `02-annotation/variants_{mixed,eur,amr,afr}.tsv.gz`: `strand_flip_hg19_to_hg38` recomputed from the liftover strand. It was inverted
  (True for the ~96% of variants mapped on the plus strand); now True only for the 508-605 minus-strand mappings per panel. All other columns
  are unchanged (verified row by row); alleles were always on the GRCh38 strand.
- UKB EUR 20k LD panel (`shared/biobank/UKBB/derived/app104375_ld_ref_eur20k_hg38/`): the hard links of release 1.1 were replaced by a real,
  md5-verified copy (its `MD5SUMS.txt`), so changes in the builder's working folder no longer reach the lab copy.
- README: Isilon ignores chmod write-bit removal; integrity rests on `MD5SUMS.txt` and the daily snapshots.

## 2026-11-26 (release 1.1)
- Added `03-twas-weights/predixcan/fetalBrain_geneWeights_predictDB.signfixed.db`: eff/ref alleles swapped (the public db labelled the
  non-counted allele) and the `extra` table MetaXcan requires added; verified against FUSION enet weights. The public db is kept unchanged.
- UKB EUR 20k LD panel now read from `shared/biobank/UKBB/derived/app104375_ld_ref_eur20k_hg38/` (hard links).

## 2026-11-26 (release 1.0)
- Added `01-coloc-ready/`: 22 GRCh38 tabix-indexed tables (all eQTL/isoQTL/sQTL panels; 398 GB) + per-feature minimum P, validated against
  the originals (`MANIFEST/table_validation.tsv`, 22/22 pass).
- Added `tools/wen_coloc`: one-command SuSiE-coloc of any EUR GWAS against all 20 coloc-ready panels (SLURM; UKB EUR 20k LD for the GWAS,
  in-sample LD for each QTL panel). Hub colocalization runner pinned at a66a3c3 with two opt-in patches (verified palindromes; GWAS-side
  r2 >= 0.8 proxy gate), see `tools/hub_colocalization/PATCHES.md`.
- Added `00_restricted/ukb_eur20k_hg38/` (allele frequencies of the UKB EUR 20k GRCh38 LD panel).
- Added `05-example-runs/scz_pgc3_2021/` (PGC3 SCZ x all panels, with comparison to the paper's coloc).
- `02-annotation/features_introns.tsv.gz`: GRCh38 start/end written as integers (were floats).
- Added `README.md`, `QUICKSTART_coloc.md`, `FILES.tsv`, `MD5SUMS.txt`; entry in `shared/README.txt`; pointer in
  `globus/hoffman2_shared/eQTL/FetalBrain/WenGandal2023/`.

## 2026-11-25
- Created the release. Moved the paper-final result files (254 files) from `globus/hoffman2_cindywen/isoform_twas/` into `00-original/`,
  `02-annotation/`, `03-twas-weights/` and `00_restricted/` (rename, inode kept), with symlinks left at every old path
  (`MANIFEST/moves.tsv`; undo: `MANIFEST/undo_moves.sh`). MD5 verified for all moved files.
- Built `02-annotation/` (panels, features, per-panel variant tables with GRCh38 positions and effect alleles, untested common variants),
  `00_restricted/` (panel sample lists, QTL genotypes as pgen), `04-supplementary/` (ST1-ST7, Data S1-S9 from the GitHub release).
