# CHANGELOG — shared/dev-brain-bulk/wen-science-2024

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
