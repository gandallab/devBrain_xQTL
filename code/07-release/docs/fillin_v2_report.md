# Release 2.0 fill-in: method and validation

Wen et al. 2024 fetal-brain xQTL release, `shared/dev-brain-bulk/wen-science-2024/`, 2026-11-28.

## What was done
The 2022 genotype pipeline (plink 1.9 without `--keep-allele-order`, then CrossMap hg38 -> hg19) removed every SNV whose genome ALT allele is the
major allele in the analysis group. Release 2.0 maps exactly those variants with the paper's QTL model and appends them to the coloc-ready tables.

1. **Variant sets.** From the cohort's TOPMed `merge.vcf.gz` (imputation R2 > 0.3; GT only; the 654 retained samples, renamed to the QTL IDs),
   the original QC was re-applied per genotype set (mixed 654, EUR 292, AMR 164, AFR 145): IDs cut to `chr:pos` and every duplicated position
   removed, then `--hwe 1e-6 --maf 0.01 --geno 0.05` (plink 1.9, `--keep-allele-order`). Fill-in = QC-pass SNVs with genome ALT frequency >= 0.5
   in the set, absent from the v1 panel, lifted to GRCh37 (pipeline chain) on the same chromosome and plus strand, with GRCh37 base = hg38 REF.
2. **Genotypes.** Per set and chromosome, GT-only VCFs in GRCh37 coordinates with genome REF/ALT (FastQTL reads DS if present, so DS/GP were removed).
3. **Association.** FastQTL nominal, `--window 1e6 --normal --seed 123`, one run per panel and chromosome, with the paper's binaries
   (FastQTL 2.184; GTEx fork for the trimester panels), phenotype beds, covariate files and sample lists (`fillin_recipe.tsv`).
4. **Tables.** Fill-in rows converted with the release 1.0 converter's formatting (beta and P = FastQTL strings; z = sign(beta) x Phi^-1(1 - P/2);
   se = |beta / z|; MAF in the panel's own samples), merge-sorted with the v1 rows by GRCh38 position, bgzip + tabix.
   Fill-in rows: `variant_id` = `chrN:pos:REF:ALT` (GRCh38), effect allele = genome ALT, `rsid` from the lab GRCh38 position map.

## Results
Fill-in variants and common-SNV coverage (MAF >= 1% in the set; `fillin_variant_counts.tsv`, `coverage_by_altaf_v1_v2.png`):

| genotype_set   |   fillin_sites_final |   common_coverage_v1_pct |   common_coverage_v2_pct |
|:---------------|---------------------:|-------------------------:|-------------------------:|
| mixed          |              1382058 |                     79.1 |                     93.6 |
| eur            |              1414442 |                     75.9 |                     94.6 |
| amr            |              1449523 |                     77.6 |                     94.8 |
| afr            |              1460873 |                     79.9 |                     94.8 |

New association rows: 3,081,819,399 across the 22 panels (`fillin_run_ledger.tsv`).

Brain-GWAS lead variants tested (395 SCZ/BIP/MDD/ADHD/ASD loci; `gwas_leads_coverage_v2.tsv`):

| trait          |   leads |   present_v1_mixed |   present_v2_mixed |   present_v1_eur |   present_v2_eur |
|:---------------|--------:|-------------------:|-------------------:|-----------------:|-----------------:|
| ADHD_Demontis  |      10 |                  7 |                  9 |                8 |                9 |
| ASD_iPSYCH-PGC |       2 |                  1 |                  2 |                1 |                2 |
| BIP_Mullins    |      65 |                 51 |                 60 |               50 |               61 |
| MDD_Howard     |      62 |                 44 |                 57 |               44 |               57 |
| SCZ_PGC3       |     256 |                174 |                235 |              167 |              241 |
| all            |     395 |                277 |                363 |              270 |              370 |

## Validation
- **Rebuilt QC vs v1.** Among ALT-minor SNVs the rebuilt QC passes every variant present in v1, in all four sets. Among sites whose hg38 and
  GRCh37 reference bases differ (`ref_mismatch`), it rejects 0-2 v1 variants per set (mixed 2, EUR 2, AMR 1, AFR 0). 0.47-0.66% of QC-pass
  ALT-minor SNVs are absent from v1. Two thirds of those map off the autosome in GRCh37, and that filter was applied to the fill-in too
  (`validation_genome.tsv`, `relift_filter.tsv`).
- **Genotypes.** At 355,862 v1 control sites on chr22, the rebuilt genotypes equal the v1 QTL VCFs in every sample. REF equals the GRCh37 FASTA
  at 5,706,896 / 5,706,896 fill-in sites (`genotype_build_checks.tsv`).
- **Reproduction gate (chr22, all 22 panels).** Run through the rebuilt pipeline, every compared v1 association is reproduced: identical pair
  sets, and identical slope and P strings (`reproduction_gate_chr22.tsv`, `.png`). All eQTL features were compared; for isoQTL and sQTL a
  sample of 1/5 and 1/10 of the chr22 features (column `compare_fraction`). The gate's `fillin_pairs` count fill-in sites before the final
  relift filter (`relift_filter.tsv`), so they are slightly above the final chr22 counts in `fillin_validation.tsv` (e.g. eqtl_afr 735,790 vs 735,690). For the sex-specific sQTL panels, whose v1 tables carry P only,
  the P strings are identical.
- **Completeness.** Observed fill-in pairs equal the expected count (fill-in sites x features within the cis window) on every chromosome of
  every panel (`fillin_validation.tsv`).
- **Orientation.** For strong fill-in associations, sign(z) agrees with sign(r) x sign(z) of the best-tagging v1 variant in the panel's own
  genotypes in 1,102 / 1,102 tests (median |r| 0.94).
- **External direction** (fetal P < 1e-5; `fillin_external_direction.tsv`):

| resource                  | panel      | set    |   n_pairs |   sign_concordance |
|:--------------------------|:-----------|:-------|----------:|-------------------:|
| Walker2019_fetal_FDR05    | eqtl_mixed | fillin |    100217 |              99.61 |
| MetaBrain_cortex_EUR_p1e5 | eqtl_mixed | fillin |    100465 |              92.11 |
| Walker2019_fetal_FDR05    | eqtl_mixed | v1     |    294839 |              99.62 |
| MetaBrain_cortex_EUR_p1e5 | eqtl_mixed | v1     |    287213 |              93.26 |
| Walker2019_fetal_FDR05    | eqtl_eur   | fillin |     53823 |              99.68 |
| MetaBrain_cortex_EUR_p1e5 | eqtl_eur   | fillin |     54690 |              93.75 |
| Walker2019_fetal_FDR05    | eqtl_eur   | v1     |    144858 |              99.61 |
| MetaBrain_cortex_EUR_p1e5 | eqtl_eur   | v1     |    145155 |              95.05 |

- **Calibration (genome-wide; release 2.1 check).** Over all chromosomes of eqtl_mixed, isoqtl_mixed, sqtl_mixed, eqtl_eur and eqtl_tri1,
  fill-in rows match v1 rows of the same MAF bin at MAF >= 0.05: lambda_GC within -0.010..+0.015, fraction P < 1e-5 0.56-1.06x v1. At MAF
  0.01-0.05 the fill-in rows carry more P < 1e-5 associations in 4 of 5 tables (eqtl_mixed 2.6x, isoqtl_mixed 1.8x, eqtl_tri1 1.5x,
  sqtl_mixed 1.4x; eqtl_eur 1.0x), with lambda_GC +0.04 in eqtl_mixed and <= +0.015 elsewhere (`../release_2.1/fillin_calibration_genome.tsv`).
  The original chr22 check is kept in `fillin_maf_stratified_signal.tsv` and `fillin_validation.png`.
- **Final tables.** v1 rows are byte-identical to release 1.2 (md5 per chromosome, all 22 tables). Fill-in counts equal the run ledger, and no
  position has both v1 and fill-in rows. In sampled fill-in rows the effect allele is the GRCh38 ALT and REF equals the hg38 FASTA (100%)
  (`table_validation_v2.tsv`). LD panels and variant tables: `ld_genotypes_v2_check.tsv`, `variants_v2_check.tsv`.

## Scope
Not changed: permutation / eGene, conditional, SuSiE and TWAS-weight files (paper coverage). The four identity-problem samples (README Known
issue 5) are retained so that the fill-in has the paper's exact samples. Scripts: `scripts.tar.gz`. Working copies of the intermediate files
are on Respublica scratch `/scr1/users/gandalm/wen_fillin/` (not backed up).
