# Release 3.0 (full GRCh38 rebuild) — go/no-go memo

> Historical proposal. The GRCh38 rebuild was completed on 16 December 2026. [Release 3.1](../release_3.1/README.md) supersedes it for new analyses.

Wen et al. 2024 fetal-brain xQTL release, `shared/dev-brain-bulk/wen-science-2024/`. Written 2026-12-01 after the release 2.1 review.
Nothing in this memo has been executed.

**TL;DR**
- **Recommendation: go, in two gated stages.** Stage 1 is a cheap feasibility check. Stage 2 is the rebuild.
- **Stage 1 (about 1 day):**
  - Re-call 10 HDBR samples from the raw IDATs with the HumanOmni5-4v1_B manifest and cluster file.
  - Pass if typed-site allele frequencies agree with the other studies at about the control level: |ΔAF| > 0.2 at no more than 0.05% of typed common SNVs, against 10.4% now.
- **Stage 2:**
  - Re-impute HDBR.
  - Map every layer natively on GRCh38 from the imputed VCFs, without the 2022 CrossMap/plink-1.9 steps.
  - Drop four samples.
  - Rebuild nominal, permutation, conditional, SuSiE and TWAS outputs.
  - Order of 3,000-8,000 CPU-hours, 2-4 weeks wall time under the defq user cap.
- **Decisions needed:**
  1. HDBR imputation route: TOPMed server upload, as in 2020, or a local Beagle 5 run.
  2. DS vs GT genotypes.
  3. Whether the five partially contaminated Werling samples are dropped.

**Terms**
- *DS / GT*: imputed dosage vs hard-called genotype.
- *HWE*: Hardy-Weinberg equilibrium filter.
- *IDAT*: raw Illumina array intensity file.
- *Manifest / cluster file*: the Illumina `.bpm` and `.egt` files that translate intensities into genotype calls.
- *Typed*: genotyped on the chip, not imputed.

## Why a rebuild
1. **HDBR genotypes are wrong at a few percent of common variants** (F1, `hdbr_genotype_forensics.md`).
   - In the imputation input, 10.4% of typed common SNVs are mis-called. Almost all are two-colour (Infinium II) probes, and every HDBR sample is affected.
   - The source is the 2020 IDAT-to-VCF conversion (gtc_to_vcf 1.2.1). Its manifest and cluster file are not recorded.
   - Imputation propagated the errors: 2.3% of common EUR SNVs and 3.0% of AFR SNVs are affected after imputation.
   - HDBR samples make up 6-68% of each panel (68% of Tri1).
   - At affected variants the HDBR samples add noise (slopes 0.58x the other studies in EUR), not false signal. They still cost power, and the current release can only flag them.
2. **Every non-nominal layer is still the paper's v1.** Permutation/eGene, conditional, SuSiE credible sets and the TWAS weights all lack the 15-30% ALT-major variants that release 2.0 added to the nominal tables only.
3. **Liftover artefacts.** These come from mapping on hg19 and lifting to GRCh38: inverted-allele indels (58-63k per panel), swapped SNVs (5.6-5.9k), about 0.46 M unliftable common SNVs, and sites whose reference base differs between builds. A native GRCh38 build removes all of them.
4. **Four RNA samples do not belong to their genotype** (F3D: HSB289, HSB615, 1781, 11449). They are kept in 2.x by design.

## Plan
| step | what | inputs | estimate |
|---|---|---|---|
| 0 | Stage-1 gate: re-call 10 HDBR samples (iaap-cli or GenomeStudio with HumanOmni5-4v1_B `.bpm` + `.egt`, then bcftools +gtc2vcf on GRCh38); compare typed-site AF with O'Brien/Werling/Walker | `globus/hoffman2_shared/GenomicDatasets/FetalBrain/HDBR/geno/E-MTAB-4843_raw_idat/` (86 zips) | < 10 CPU-h; 1 day |
| 1 | Re-call all HDBR arrays (about 209 samples); sample QC (call rate, sex, heterozygosity); typed-site AF gate | as above | about 10 CPU-h |
| 2 | Re-impute HDBR (same reference as the other studies, TOPMed r2), merge with the other studies' imputed VCFs, R2 > 0.3 | step 1 | server: 1-3 days; local Beagle: about 500 CPU-h |
| 3 | Genotype QC per ancestry set: HWE 1e-6 within each ancestry (not in the pooled set), MAF 0.01, call rate 0.95, keep REF/ALT (no ALT-major loss) | step 2 | < 50 CPU-h |
| 4 | Sample exclusions: HSB289, HSB615, 1781, 11449 (required); Werling HSB152, HSB568, HSB627, HSB425, HSB221 (decision: about 10-20% foreign RNA) | `00_restricted/sample_qc/release3_sample_exclusions.tsv` | - |
| 5 | FastQTL nominal + permutation for 22 panels on GRCh38 (same covariates and HCP numbers re-tuned or reused) | phenotype beds, covariates | nominal about 40 CPU-h (release 2.0 fill-in scaled); permutation 500-2,000 CPU-h |
| 6 | Conditional (QTLtools), SuSiE fine-mapping, FUSION/PrediXcan weights (isoTWAS optional) | step 5 | 2,000-5,000 CPU-h |
| 7 | Coloc-ready tables (same 21-column schema), annotation, LD panels, validation against release 2.1 (sign concordance, effect correlation at shared variants) | steps 5-6 | about 100 CPU-h |
| 8 | wen_coloc example re-run and docs | - | about 300 CPU-h |

## Decisions
1. **HDBR imputation route.**
   - TOPMed server: matches the other studies, but means uploading genotypes again (as in 2020).
   - Local Beagle 5.4 with 1000G/HGDP: no upload, but a different reference panel from the other studies.
2. **DS vs GT.**
   - Release 2.0 fill-in used GT (as v1). DS keeps more information at R2 0.3-0.9.
   - It does not repair the HDBR defect (DS deviated as much as GT at affected sites).
   - Recommendation: DS, with R2 > 0.3.
3. **Werling partial contamination.** The five samples above carry an estimated 10-20% foreign RNA. Recommendation: drop, at a cost of 5 of 116 Werling samples.
4. **Low-coverage O'Brien BAMs** (17111, 17486, 18153, 19031): identity cannot be checked from RNA at the 16,884 test sites. Keep; earlier IBD was consistent with self.

## Go criteria for Stage 2
- The Stage-1 typed-site AF gate passes.
- The manifest and cluster files are obtained (Illumina download for HumanOmni5-4v1_B).
- Decisions 1-3 are made.
- Compute is booked: CPU cap 146-183 on defq; Hoffman2 available for the TWAS layer.

## No-go fallback
If re-calling does not remove the error, drop HDBR genotypes at variants with HDBR imputation R2 < 0.9. That costs about 46% of common EUR SNVs for the HDBR samples only, and HDBR stays in the panels at the remaining variants. Alternatively, exclude HDBR from the panels, accepting the loss of 68% of Tri1 samples.
