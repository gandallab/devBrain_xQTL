# Wen et al. developmental brain molecular QTLs · Release 3.1

**Use Release 3.1 for new analyses on GRCh38.** Two donor labels were reversed during the preparation of the splicing matrix. This release corrects the pairing, retains the same donors and replaces all eight splicing panels. It carries forward the 14 gene and transcript panels, genotypes, variant and feature annotations, and gene prediction weights from Release 3.0.

Released 21 December 2026. The data are available to authorized lab members on Respublica. This repository provides the analysis code, documentation and aggregate checks. The original study is Wen et al., *Science* (2024), [Cross-ancestry atlas of gene, isoform, and splicing regulation in the developing human brain](https://doi.org/10.1126/science.adh0829).

Use the parent folder's 2.1 data for historical reproduction of the paper and the sibling 3.0 folder to reproduce the first GRCh38 rebuild. Both retain the two reversed labels in the historical splicing inputs. Record the release directory in analysis outputs because the dataset column uses the same names across versions.

**The changes reported here compare 3.1 with 3.0.** They do not quantify the effect on the paper's results or on each separately distributed study resource.

[Panel index](panels.tsv) · [Analysis code](../../release_3.1/README.md) · [Validation](validation/README.md)

## Start here

On Respublica, set `WEN_ROOT` to the shared `dev-brain-bulk/wen-science-2024` directory. Use the following command on a compute node with tabix installed. All file paths below are relative to the installed 3.1 directory.

```sh
cd "${WEN_ROOT:?Set WEN_ROOT to the dataset parent}/release-3.1-GRCh38"
# Indexed lookup on chromosome 20, using GRCh38 and the ALT dosage
tabix 01-coloc-ready/sqtl_mixed.GRCh38.tsv.gz 20:21326469-21326469
```

Use the corrected lead, effect, significance, conditional signals and fine-mapping results together. Revisit earlier splicing analyses that depend on these estimates, including colocalization. Of 8,589 panel–intron pairs significant in 3.0 that changed lead in 3.1, 2,858 switched to a variant with squared dosage correlation below 0.8. For 2,621 of those, the intron still met the significance threshold. A lead change alone cannot establish a causal variant.

**Access.** Keep individual data on Respublica. The release uses the lab group permissions. The `00_restricted/` directory contains genotypes, sample links, panel sample lists and covariates. Corrected intron phenotype matrices and intermediate files remain in the separate build workspace.

**Tool compatibility.** The parent directory's `wen_coloc` workflow targets Release 2.1. It does not supply the panel-specific sample selection and genotype paths for 3.1. For linkage disequilibrium, use the panel's exact samples and genotype set on the same genome build. The gene-level PredictDB weights have no accompanying S-PrediXcan covariance files.

## What changed

Two libraries from different studies shared a base identifier. The normalized splicing matrix followed the original library order. A later renaming step reversed two labels while leaving the values in place. We restored the library order before ComBat adjustment for study, refitted the splicing adjustment factors and reran association tests, permutations, conditional mapping and fine-mapping. Six panels contain one or both donors. The African ancestry and second trimester panels share the upstream study adjustment, so both were rebuilt too.

The [library records](validation/README.md#evidence-for-the-label-correction) provide the evidence for which labels belong to the two columns. The numerical checks test whether the rebuild used that order consistently. They cannot detect a misidentification shared by all the source records. This release did not realign reads, independently match each RNA sample to its DNA or revalidate gene and transcript associations.

The combined panel retained 631 samples. It gained 884 significant introns and lost 835, for a total of 32,482. The [comparison table](validation/summary.tsv) reports all panels. An intron may appear in several panels.

## Panels

A quantitative trait locus (QTL) associates a genetic variant with a measured trait. Here `eqtl` denotes gene expression, `isoqtl` transcript expression and `sqtl` intron usage. The suffix denotes the combined sample (`mixed`), European (`eur`), admixed American (`amr`) or African (`afr`) ancestry, trimester (`tri1`, `tri2`) or sex (`female`, `male`). The genotype set determines where the underlying genotypes reside. N is the number of samples in that panel.

| Panel | Genotypes | N | Tested | Significant | Grouped | Conditional signals | Credible sets |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| eqtl_mixed | mixed | 620 | 30,774 | 10,744 | — | 15,128 | 9,882 |
| eqtl_eur | eur | 276 | 30,773 | 5,634 | — | 6,511 | 4,966 |
| eqtl_amr | amr | 157 | 30,774 | 3,371 | — | 3,667 | 2,550 |
| eqtl_afr | afr | 135 | 30,784 | 1,945 | — | 2,073 | 1,887 |
| eqtl_tri1 | eur | 137 | 30,774 | 3,564 | — | 3,876 | 3,267 |
| eqtl_tri2 | eur | 137 | 30,773 | 1,763 | — | 1,850 | 1,556 |
| eqtl_female | mixed | 291 | 30,773 | 5,510 | — | 6,474 | 4,929 |
| eqtl_male | mixed | 329 | 30,774 | 6,063 | — | 7,302 | 5,327 |
| isoqtl_mixed | mixed | 617 | 126,455 | 24,321 | 12,244 | 30,427 | 21,914 |
| isoqtl_eur | eur | 273 | 126,454 | 12,702 | 7,541 | 13,905 | 12,520 |
| isoqtl_amr | amr | 157 | 126,455 | 5,806 | 4,268 | 6,134 | 5,164 |
| isoqtl_afr | afr | 135 | 126,474 | 3,807 | 2,789 | 3,956 | 3,675 |
| isoqtl_tri1 | eur | 136 | 126,455 | 9,291 | 6,011 | 9,790 | 9,307 |
| isoqtl_tri2 | eur | 135 | 126,454 | 3,558 | 2,588 | 3,655 | 3,446 |
| sqtl_mixed | mixed | 631 | 270,167 | 32,482 | 7,139 | 36,030 | 26,606 |
| sqtl_eur | eur | 284 | 270,167 | 17,830 | 5,379 | 18,664 | 15,236 |
| sqtl_amr | amr | 157 | 270,167 | 6,468 | 3,159 | 6,816 | 5,861 |
| sqtl_afr | afr | 137 | 270,218 | 4,657 | 2,307 | 4,748 | 4,420 |
| sqtl_tri1 | eur | 141 | 270,167 | 12,978 | 4,975 | 13,460 | 11,801 |
| sqtl_tri2 | eur | 139 | 270,167 | 4,924 | 2,043 | 4,984 | 4,620 |
| sqtl_female | mixed | 299 | 270,167 | 15,719 | 4,980 | 16,482 | 13,178 |
| sqtl_male | mixed | 332 | 270,167 | 15,582 | 4,664 | 16,395 | 13,949 |

Significant features have q < 0.05 within a panel. The grouped column counts significant genes from a separate test over their isoforms or introns. A dash indicates no grouped test. Conditional signals and 95% credible sets can each occur more than once per feature. The complete [panel index](panels.tsv) retains the 3.0 column names. Fields containing `r3` refer to the current build. The `2020` fields refer to the original analyses used in the paper.

## Association and result files

| Path | Contents |
| --- | --- |
| `01-coloc-ready/<panel>.GRCh38.tsv.gz` and `.tbi` | Compressed, position-sorted tests and the tabix genomic index. The sum of variant counts across all tested features and panels is 20,417,075,748. |
| `01-coloc-ready/feature_min_p.<panel>.tsv.gz` | Smallest nominal P per feature, chromosome, GRCh38 position and variant identifier. Ties or numerical precision can yield a different lead identifier from the permutation file. |
| `02-annotation/` | Panel metadata, feature annotations, variant dictionaries per genotype set and per-study imputation quality in `imputation_r2/`. |
| `03-twas-weights/` | Gene-level FUSION and PredictDB models from 3.0 for mixed, EUR, AMR and AFR. The FUSION position files use GRCh37 transcription start sites. Model alleles follow the GRCh38 strand. |
| `04-qtl-results/<panel>/<panel>.feature.cis_perm.tsv.gz` | One row per tested feature with its lead variant, nominal and permutation P values, beta approximation and q-value. |
| `04-qtl-results/<panel>/<panel>.group.cis_perm.tsv.gz` | One test per gene for isoform or splicing panels. The window is centered on the gene transcription start site. Introns without a gene are omitted. |
| `04-qtl-results/<panel>/<panel>.cis_independent_qtl.tsv.gz` | Independent signals after conditional analysis. Forward-selection ranks may have gaps after backward selection. |
| `04-qtl-results/<panel>/<panel>.susie_cs.tsv.gz` | SuSiE credible sets, posterior inclusion probabilities and within-set correlations. Use both `phenotype_id` and `cs_id` to identify a set. |
| `thresholds/<panel>.{feature,group}.cutoffs.tsv.gz` | Converted nominal P cutoffs for the eight splicing panels. Match by `phenotype_id` or `group_id`, respectively. |

### Significance and fine-mapping

Use **`qval < 0.05`** in the appropriate feature or grouped permutation table. The false discovery rate was estimated separately per panel and test type. The eight corrected panels used tensorQTL 1.0.10 with 10,000 permutations and seed 123.

**In all 22 panels, compare `pval_nominal_threshold` only with `pval_true_df`.** These fields use fitted degrees of freedom. Comparing ordinary `pval_nominal` directly with that threshold would change 44,530 gene or transcript feature calls and 57,519 intron calls across panels. The [threshold audit](validation/threshold_audit.tsv) also covers grouped tests.

For splicing, the converted `nominal_p_cutoff` files in `thresholds/` pair with ordinary `pval_nominal`. Match the panel, test type and identifier. Gene and transcript panels have no converted cutoff files. Use their stored `qval` for significance. For boundary cases, use the permutation results instead of rounded association rows.

SuSiE (Sum of Single Effects) used up to ten effects, 95% coverage and a minimum absolute correlation of 0.5 across all variants in each reported set. The corresponding lower bound on squared correlation is 0.25. Some significant features have no credible set. Low minor-allele counts and differences in trimester-panel coverage relative to the paper warrant care. The archived 3.0 guide on Respublica describes the retained genotypes, annotations, expression results and weights. Its recommendation to start new analyses with 3.0 is obsolete. Use 3.1.

### Reading the 21 association columns

| Columns | Interpretation |
| --- | --- |
| `chrom`, `pos`, `snp`, `variant_id` | GRCh38 autosome without a prefix, one-based position, `N:pos:REF:ALT` and `chrN:pos:REF:ALT`. |
| `effect_allele`, `other_allele` | ALT dosage is counted. The other allele is genomic REF. Harmonize both alleles before joining external data. |
| `feature_id`, `gene_symbol`, `ensg`, `modality` | Feature identifier, gene annotation and QTL type. Intron identifiers encode historical GRCh37 labels. Use the annotation tables for GRCh38 coordinates. Missing gene annotation is `NA`. |
| `beta`, `se`, `z`, `p_value` | Slope per ALT dosage for the rank-normalized phenotype, normal-equivalent standard error (absolute beta divided by absolute z), signed normal score and nominal P. The regression standard error in the permutation file may differ. |
| `maf`, `n`, `dataset` | Panel minor-allele frequency, sample size and dataset name. The minimum frequency was 1% within panel. |
| `rsid`, `pos_hg19` | Variant database name, blank when missing, and GRCh37 position or `NA`. Some names are position-based. Check alleles and use the full variant key. |
| `tss_dist` | Position minus the GRCh38 transcription start site for gene or transcript tests, or minus `start_hg38 + 1` for introns. The cis window extends 1 Mb in each direction. |
| `coloc_usable` | Filter for `TRUE` to require a finite, positive standard error. Logs and inherited audits report 147 unusable rows, including 108 in splicing. |

## Verify a lab copy

The installed release contains `FILES.tsv`, the file inventory, and two checksum lists. The SHA-256 digest of `MANIFEST/index.sha256` is `5752f52e841f3ad5f5ad8547f8e6f4c794aa6f9bb8ab6c693ef52d570bcfc659`. From the release directory, first compare the digest with this value, then verify the three inventory files.

```sh
sha256sum MANIFEST/index.sha256
sha256sum -c MANIFEST/index.sha256
```

A full check with `sha256sum -c --quiet SHA256SUMS` reads about 569 GB. Submit it as a batch job on a compute node. The [validation guide](validation/README.md) describes the scientific checks and the limits of the comparisons.
