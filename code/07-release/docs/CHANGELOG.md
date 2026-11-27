# CHANGELOG — shared/dev-brain-bulk/wen-science-2024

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
