# F1 — HDBR genotype forensics (Wen et al. 2024 fetal xQTL release)

**TL;DR**
- The HDBR genotypes carry systematic genotype-calling errors that are already present in the chip calls that went into imputation. 10.4% of typed common SNVs are affected in the chip input and 3.6% after imputation.
- The errors are in every HDBR sample and every chip batch. They are confined to two-colour (Infinium II) probes, and imputation spreads them into nearby imputed variants.
- Re-imputing the same chip VCF cannot fix this. Release 3.0 needs a re-call of HDBR from the raw IDATs (E-MTAB-4843, present on Respublica), then re-imputation. Release 2.1 ships a per-variant flag list.

**Terms**
- *Anomalous site*: a common SNV whose HDBR allele frequency (AF) differs by more than 0.2 from the same-ancestry AF of the other studies. Common means reference MAF ≥ 0.05. For EUR the comparison is 107 HDBR samples against 173 O'Brien + Werling + Walker samples.
- *Mirror flip*: HDBR AF ≈ 1 − reference AF.
- *Control comparison*: the same test with O'Brien against Werling + Walker. It measures the between-study noise floor.
- *Typed*: genotyped on the HDBR chip (the `Genotyped` flag in the TOPMed info file). *R²*: HDBR imputation R².
- *Infinium I / II*: the Illumina probe designs. A/T and C/G SNPs can only be assayed with one-colour Infinium I probes; all other SNVs use two-colour Infinium II probes.

![HDBR genotype forensics](hdbr_af_forensics.png)

## Evidence

| Test | HDBR | Control / comparison |
|---|---|---|
| Anomalous common EUR SNVs (of 5,617,244) | 127,564 (2.27%) | 1,067 (0.019%) |
| Mirror flips, EUR | 10,809 | 8 |
| Anomalous common AFR SNVs (of 7,422,768) | 222,356 (3.0%); 12,554 flips | — |
| By imputation R², EUR: 0.3–0.5 / 0.5–0.8 / 0.8–0.9 / 0.9–0.95 / >0.95 | 12.1% / 8.6% / 1.3% / 0.09% / ≤0.003% | 0.015–0.03% in every bin |
| Typed SNVs that are anomalous **in the chip input** (of 1,023,434 matched) | 106,445 (10.4%); 25,801 mirror flips | after imputation: 3.6% |
| Post-imputation anomalous typed SNVs already anomalous in the chip input | 96.4% (median \|chip AF − ref AF\| = 0.56) | — |
| Chip-level errors by probe design | Infinium II 10.9% | Infinium I (A/T, C/G) 0.12% |
| Chip-level errors by chip call rate | >0.99: 9.9%; 0.95–0.99: 16.6%; 0.90–0.95: 28.0% | — |
| Chip errors corrected by imputation (post-imputation \|ΔAF\| ≤ 0.1) | 38% (40,722) | — |
| Imputed anomalous sites within 10 kb of a chip-error SNV | 84% (median 2.2 kb) | matched imputed controls 53% (9.0 kb). Both sets lie within 10 kb of some typed SNV 94% of the time |
| Flip-site clustering: median nearest-neighbour distance | 1.37 kb (79% < 50 kb) | random sites 76.9 kb |
| Per-sample flip score (1 = carries the full flip pattern) | all 107 HDBR EUR samples 0.95–1.05 | other studies: median −0.02 |
| Per chip barcode series (9571 / 9611 / 9630) | median aligned deviation 0.28 / 0.27 / 0.27 | — |
| Dosage instead of hard calls | aligned \|ΔAF\| 0.27 (DS) vs 0.29 (GT) at anomalous sites | DS does not remove it |
| RNA check: non-self reads at own-homozygous sites (sample identity check) | HDBR BAMs median 5.5% | other studies 0.1–0.4% |

## Mechanism
- **Not strand alignment.** Strand-ambiguous palindromes are the *least* affected (0.12%). A strand flip at a non-palindromic SNP produces an allele mismatch, which imputation-server QC removes rather than turning into an AF shift.
- **Not imputation.** The errors are in the exact imputation input and in the raw merged chip VCF. Imputation removes 38% of them and spreads the remainder into nearby imputed variants, which is why the errors cluster and rise as R² falls.
- **Not individual samples.** All HDBR samples, in all chip series, carry the same errors.
- **What remains** is a systematic genotype-calling error at a subset of two-colour (Infinium II) probes in every sample. This points to the cluster-file/manifest step of the 2020 conversion. That conversion used gtc_to_vcf 1.2.1 against GRCh37 on a local machine, and the manifest and cluster file it used are not recorded. The array is the Illumina HumanOmni5-Quad (HumanOmni5-4v1_B; ArrayExpress design A-GEOD-14157).

## Consequence for the QTL release
- Affected variants carry noisy HDBR genotypes. 2.6% of fill-in and 1.8% of v1 common EUR SNVs are anomalous, and 8.9% of common SNVs absent from the QTL tables.
- Refits of eqtl_eur and eqtl_tri1 with the release covariates (400 associations at P < 1e-4 per set; `hdbr_qtl_impact.tsv`): at anomalous
  sites the HDBR-only slopes are 0.58x (EUR) and 0.84x (Tri1) the size of the other studies' slopes, against 1.06x and 1.26x at MAF-matched
  control associations; signs agree in 90% of anomalous-site associations. The HDBR errors attenuate associations; they do not create them.
- Genome-wide (MAF >= 0.05), anomalous sites have a lower lambda_GC than other sites in all 5 scanned tables, for v1 and fill-in rows alike.

## Remedy
- **Release 2.1:** publish the anomalous-site list as a per-variant HDBR-reliability flag, with a README caveat. Estimates are not changed.
- **Release 3.0:**
  1. Re-call HDBR from the raw IDATs (86 E-MTAB-4843 zip archives on Respublica) with the HumanOmni5-4v1_B manifest and a matching or re-trained cluster file.
  2. Gate on typed-site AF agreement with the other studies, aiming for the control level of about 0.02%.
  3. Conform alleles to GRCh38, re-impute, and rebuild the HDBR-containing panels.

## Files
- [hdbr_site_summary.tsv](hdbr_site_summary.tsv): anomaly rates by stratum (palindrome, origin, typed, R², MAF), EUR and AFR, with the control comparison.
- [hdbr_chip_error_summary.tsv](hdbr_chip_error_summary.tsv): chip-input vs post-imputation errors at typed SNVs, by probe design, call rate and MAF.
- [hdbr_sample_flip_scores.tsv](../../00_restricted/sample_qc/hdbr_sample_flip_scores.tsv): per-sample flip scores (restricted: sample IDs).
- [hdbr_genotype_flags.GRCh38.tsv.gz](../../02-annotation/hdbr_genotype_flags.GRCh38.tsv.gz): the 298,065 flagged variants (GRCh38 ID, origin, HDBR typed status and R², EUR/AFR anomaly and mirror-flip flags).
