# LD reference panels

## UK Biobank panels linked from SBayesRC

The lab uses UKBB LD resources obtained through the
[SBayesRC GitHub Resources section](https://github.com/zhilizheng/SBayesRC#resources).
It links EUR, EAS, and AFR panels, with imputed and HapMap3 variant sets.
Prefer the ancestry-matched imputed set for regional variant coverage. UKBB EUR
is an external reference for other European cohorts, not in-sample LD.

SBayesRC distributes per-block eigendecompositions (`ldm.info`, `snp.info`,
`block*.eigen.bin`), not a coloc-ready matrix. Do not pass binaries, eigenvectors,
LD scores, or r² directly to `runsusie`. A conversion must reconstruct signed
correlations using the format's eigenvalues/scaling and SNP order, document any
rank truncation, and establish the counted allele from panel metadata. Record
panel build, release/download URL, checksums, ancestry, extraction command, and
conversion version; then supply the runner's matrix and variant-table contract.
Never infer build or allele coding from the folder name.

This skill does not ship an SBayesRC binary converter. Verify converted matrices
against known correlations before analysis; concatenating blocks with zero
cross-block LD is an approximation, not measured regional LD.

Source: [SBayesRC README](https://github.com/zhilizheng/SBayesRC), inspected
2026-11-25; this check did not download or validate panel contents.

## Other sources and common checks

In-sample LD is preferred when accessible. An ancestry-matched 1000 Genomes panel
is another option; limited reference size and population differences can impair
fine-mapping even when broad ancestry labels agree. Different traits can use
different matched LD matrices. Mixed-ancestry meta-analysis needs methodological
assessment rather than silently assigning EUR LD.

With PLINK2, `--r-unphased square ref-based` signs correlation relative to REF;
the variant table must name REF as `counted_allele`, and ALT as `other_allele`.
For PLINK 1.9 use `--r square --keep-allele-order` and preserve its counted-allele
metadata. Allele coding is part of the matrix: orient both axes together as
`R_effect = D R_panel D`, with D=-1 for swapped counted/effect alleles.

Keep full regional summary statistics, intersect SNP sets transparently, and
check missing causal/lead variants. Run `susieR::estimate_s_rss` and
`susieR::kriging_rss` on each trait with its own N and aligned LD. Correct allele,
build, and panel errors before interpretation. `coloc.abf` avoids the LD input
but still assumes at most one causal variant per trait; switching to it does not
resolve allelic heterogeneity.

Methods: [SuSiE RSS diagnostics](https://stephenslab.github.io/susieR/articles/susierss_diagnostic.html),
[coloc SuSiE workflow](https://chr1swallace.github.io/coloc/articles/a06_SuSiE.html),
[coloc prior sensitivity](https://chr1swallace.github.io/coloc/articles/a04_sensitivity.html).
