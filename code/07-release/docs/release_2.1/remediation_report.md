# Release 2.1 remediation report (2026-12-01)

Wen et al. 2024 fetal-brain xQTL release, `shared/dev-brain-bulk/wen-science-2024/`. Each item of the external code review was checked
against the code and data; this report gives the finding, what release 2.1 changed and the verification numbers. One row per item with
paths and commits: `verification_table.tsv`.

**TL;DR**
- Release 2.1 is installed. `wen_coloc` v1.2 applies the same evidence gate to both sides (the lead, or a shared variant with r2 >= 0.8 to it), runner
  patch 3 applies the variant-overlap minimum to the GWAS side only, the variant flags and minus-strand intron coordinates are fixed, the LD panels
  carry GRCh38 positions, and an HDBR genotype flag list and a sample-identity check are added. No QTL association changed.
- SCZ example: PP.H4 changes little where both releases compute a posterior (10,239 features: median absolute change 3.2e-08; 8 change by
  more than 0.05; 1 moves across 0.8). What changed is which pairs reach inference: 11,993 complete pairs (release 2.0: 10,887), 426 credible-set pairs with PP.H4 >= 0.8 (356), and 195 of the paper's
  1,308 SCZ features with PP.H4 >= 0.8 (162). With the hub's default QTL gate instead, only 4,022 pairs would be complete.
- HDBR genotypes are wrong at 2.3% of common EUR SNVs (3.0% AFR), from the 2020 chip-calling step; HDBR samples are 6-68% of each panel. Release 2.1
  flags the variants; fixing them needs a re-call from the raw IDATs (release 3.0).
- Needs your decision: release 3.0 go/no-go and its three choices (`release3_memo.md`). The replaced release 2.0 files (`99-superseded/v2.0/`,
  3.7 GiB) were deleted on 2026-12-02 (`../../99-superseded/DELETED_2026-12-02.tsv`).

**Terms**
- *B1-B6, F1, F2, F3A-F3D*: item codes of the external review (B = code defects, F = forensic checks).
- *Pair*: one GWAS locus x QTL panel x QTL feature tested by `wen_coloc`. *complete*: a posterior was computed; *review_required*: an evidence gate stopped
  the pair before inference; *unresolved*: SuSiE found no credible set on one side; *failed*: input error or too little variant overlap.
- *Evidence gate*: the runner's check that each side's lead association variant (or a proxy in LD with it) is among the variants both sides share.
- *ABF mass*: the share of a trait's regional approximate-Bayes-factor weight carried by the shared variants (the hub runner's default gate needs >= 95%).
- *HDBR, O'Brien, Werling, Walker, LIBD*: the five fetal-brain cohorts of the release.

| item | finding | release 2.1 | verification |
|---|---|---|---|
| B1 | Confirmed. The QTL table was filtered to GWAS-and-UKB variants before the runner, so the QTL-side gate could not see a QTL lead elsewhere. The naive fix makes low-overlap ancestry panels fail on counts. | QTL table = every tested variant; evidence gate on both sides (lead or r2 >= 0.8 proxy; QTL r2 in the panel's own samples); overlap minimum on the GWAS side only (runner patch 3). | 9 test suites pass on the installed tools; SCZ: 10,239 features with a posterior in both releases, median abs. change in PP.H4 3.2e-08, 1 moved across 0.8; 6,427 pairs stopped at the QTL-side gate. |
| B2 | Confirmed, latent for SCZ (EAF column present). A MAF column could verify strand for palindromic SNPs; the boundary was loose. | Only effect-allele frequency verifies strand; opposite-strand reading must be >= 0.2 away. | test_prep.py; SCZ: 910,489 palindromes verified (release 2.0: 921,680). |
| B3 | Partly. QTL LD could be non-PSD with missing calls; no in-panel r2 between the two credible-set leads. | QTL LD = mean-imputed r (PSD); `hits_r2_qtl_panel`, `low_cs_lead_r2`. | test_ld.py; SCZ: 41 of 426 PP.H4 >= 0.8 pairs flagged `low_cs_lead_r2`. |
| B4 | Confirmed. `coloc_hits_by_gene.tsv` dropped hits without a gene symbol. | Kept. | SCZ: 0 hit rows without a gene symbol listed. |
| B5 | Confirmed (flags/annotation only). | `indel_alleles_inverted` for indels only; minus-strand intron coordinates ordered; palindromic swapped SNVs listed. | `release21_data_fixes.tsv`: 5,617-5,882 SNV flags cleared per set; 845 introns fixed; 1,321-1,430 SNVs listed, all `coloc_usable = FALSE`. |
| B6 | Confirmed. Branch not pushed; fill-in scripts only in a tarball; QUICKSTART tiers and one example line out of date. | Commits on both repositories, pushed to GitHub on 2026-12-02; docs regenerated from the runs; FILES.tsv / MD5SUMS.txt regenerated. | `md5sum -c`: 293 of 293 OK. Commits in `verification_table.tsv`. |
| F1 | Confirmed: HDBR genotype-calling errors at Infinium II probes, present in the imputation input. | Flag list `02-annotation/hdbr_genotype_flags.GRCh38.tsv.gz` (298,065 variants); README Known issue 8. | `hdbr_genotype_forensics.md`. Re-call in release 3.0. |
| F2 | Confirmed for v1 rows: `ld_genotypes/*.pvar` POS was hg19; IDs, alleles and genotypes were right. | POS = GRCh38; variants re-sorted. | GRCh38 order inversions 37-39 -> 0 per set; genotypes and LD r identical on test loci; `plink2 --validate` passes. |
| F3A | Not present: no row has P = 0 in any table. | Converter guard only. | 0 rows in all 22 v1 build logs and 22 release 2.0 `feature_min_p` files (smallest P 6.42e-237). |
| F3B | Explained: at L014, L083, L103, L124 fewer than half of the GWAS variants in the pair span are in the QTL tables. | No change (correct behaviour). | 613 failed pairs, all for this reason; 0 of them had a posterior in release 2.0. |
| F3C | Done genome-wide (5 tables, all chromosomes). | README note on low-MAF fill-in rows. | MAF >= 0.05: fill-in matches v1 (lambda_GC within 0.015). MAF 0.01-0.05: 1.4-2.6x the P < 1e-5 rate of v1 rows in 4 of 5 tables. |
| F3D | Done for all 654 BAMs. | `00_restricted/sample_qc/`; exclusions applied in release 3.0 only (2.x keeps the published samples). | 643 of 654 BAMs match their own genotype best; the other 11 are explained; 4 in-panel samples to exclude in 3.0. |

## B1: the QTL-side evidence gate
The hub runner judges whether each side's association signal survives into the shared variant set. In v1.1 the QTL trait table was cut to the
variants also present in the GWAS and the UKB EUR LD panel before the runner saw it, so a QTL lead on an indel or on a SNV the GWAS lacks was
invisible and the pair went to inference with the QTL signal partly missing. v1.2 passes every coloc-usable tested variant. With the hub's
default QTL gate (lead + >= 95% of the regional ABF mass shared), 82.5% of SCZ pairs stopped at that gate (28,344 of 34,345; 28,742 stopped in
total): two thirds kept the QTL lead but shared < 95% of its ABF mass, one third had a QTL lead absent from the GWAS or UKB set. The release therefore uses the same rule on both sides (decision
of 2026-12-01): the lead, or a shared variant with r2 >= 0.8 to it, must be shared; QTL r2 comes from the panel's own QTL samples. Counting the
overlap minimum on the QTL side would fail ancestry panels on counts that reflect panel content, so patch 3 applies it to the GWAS side only.

SCZ PGC3 example (221 loci, 20 panels):

| | release 2.0 (v1.1) | release 2.1 (v1.2) | release 2.1, hub-default QTL gate |
|---|---|---|---|
| pairs (locus x panel x feature) | 29,002 | 34,345 | 34,345 |
| pairs complete | 10,887 | 11,993 | 4,022 |
| pairs unresolved | 12,571 | 13,786 | 968 |
| pairs review_required | 5,021 | 7,953 | 28,742 |
| review_required: QTL gate | 3,597 | 6,254 | 27,528 |
| review_required: GWAS gate | 596 | 850 | 207 |
| review_required: both gates | 251 | 173 | 816 |
| pairs failed | 523 | 613 | 613 |
| credible-set pairs PP.H4 >= 0.8 | 356 | 426 | 102 |
| loci with PP.H4 >= 0.8 | 42 | 47 | 29 |
| genes with PP.H4 >= 0.8 | 77 | 92 | 42 |
| published SCZ features: H4>=0.8 | 162 | 195 | 42 |

## F1: HDBR genotypes
- The HDBR chip genotypes were mis-called at 10.4% of typed common SNVs in the imputation input (Infinium II probes 10.9%, Infinium I 0.12%), in every HDBR
  sample and chip series; imputation corrected 38% and spread the rest to nearby imputed variants. After imputation 2.27% of common EUR SNVs (3.0% AFR)
  are affected, against 0.019% in a control comparison of the other studies.
- Effect on the QTLs: in refits, HDBR-only slopes at affected associations are 0.58x (EUR) and 0.84x (Tri1) those of the other studies (1.06x and 1.26x at
  control associations), and affected sites have a lower lambda_GC than other sites in every scanned table: the errors attenuate associations.
- Cause: the 2020 IDAT-to-VCF conversion (gtc_to_vcf 1.2.1; manifest and cluster file not recorded). Details: `hdbr_genotype_forensics.md`.

## F3D: sample identity
- 643 of 654 RNA BAMs match their own genotype best (allele counts at 16,884 common SNVs scored against all 654 genotypes). The other 11: four Br/HSB
  duplicate donors (in no panel), the 1707 label shared by an HDBR and a Walker sample (each BAM matches its own genotype), two BAMs with too few reads, and
  four mismatches (HSB289, HSB615, 1781; Br1779, in no panel). 11449 is contaminated (estimated 44% foreign RNA).
- Release 3.0 excludes HSB289, HSB615, 1781 and 11449; dropping five partly contaminated Werling samples is a decision in `release3_memo.md`.

## Not changed in 2.1
- QTL associations (`01-coloc-ready/`), `feature_min_p`, TWAS weights and `00-original/`.
- Samples: release 2.x keeps all 654 so the published QTLs stay reproducible.
- Release 3.0 (native GRCh38 rebuild, HDBR re-call, sample exclusions) is described in `release3_memo.md` and not executed.
