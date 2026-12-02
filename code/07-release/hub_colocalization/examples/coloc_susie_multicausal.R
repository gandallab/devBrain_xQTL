# Reference: coloc 5.2.3+, susieR 0.12.35+ | Verify API if version differs
## Multi-causal coloc.susie pipeline with LD-z-score consistency diagnostics
##
## Demonstrates:
##   1. estimate_s_rss + kriging_rss diagnostics (LD must match z-scores and their alleles)
##   2. SuSiE per-trait credible sets with L = 10 max signals
##   3. coloc.susie per (CS1, CS2) pair
##   4. Reporting per-pair PP.H4 with credible-set lead SNPs

library(coloc)
library(susieR)
example_file <- if (sys.nframe() > 0L) sys.frame(1)$ofile else
    sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])
source(file.path(dirname(example_file), '..', 'scripts', 'coloc_checks.R'))

set.seed(42)
n_snps <- 500
positions <- sort(sample(30000000:31000000, n_snps))

## Two independent causal SNPs in GWAS; only one is shared with eQTL
causal1 <- which.min(abs(positions - 30300000))
causal2 <- which.min(abs(positions - 30700000))

## AR(1) LD proxy, r = 0.8^|i-j| (positive definite). In practice: signed r from an
## ancestry-matched reference (plink2 --r-unphased square ref-based, or plink 1.9
## --r square --keep-allele-order) with every beta aligned to the panel's counted allele.
ld_matrix <- 0.8^abs(outer(1:n_snps, 1:n_snps, '-'))

## z-scores consistent with the LD: z ~ N(R %*% ncp, R)
U <- chol(ld_matrix)
sim_z <- function(ncp) drop(ld_matrix %*% ncp + t(U) %*% rnorm(n_snps))

gwas_se <- rep(0.025, n_snps)
gwas_N <- 50000
ncp_gwas <- numeric(n_snps)
ncp_gwas[causal1] <- 8   # expected z at each causal SNP
ncp_gwas[causal2] <- 7
gwas_beta <- sim_z(ncp_gwas) * gwas_se

eqtl_se <- rep(0.04, n_snps)
eqtl_N <- 500
ncp_eqtl <- numeric(n_snps)
ncp_eqtl[causal1] <- 9   # only causal1 shared with eQTL
eqtl_beta <- sim_z(ncp_eqtl) * eqtl_se

snp_ids <- paste0('rs', 1:n_snps)

## coloc::runsusie matches the `snp` vector to dimnames(LD); unnamed LD errors out.
dimnames(ld_matrix) <- list(snp_ids, snp_ids)

## Critical diagnostics, per dataset:
##  estimate_s_rss: s ~ 0 when z and LD agree (this skill flags s > 0.05 for review)
##  kriging_rss: SNPs with logLR > 2 and |z| > 2 are possible allele switches (susieR rule)
check_z_ld <- function(z, n, label) {
    s <- susieR::estimate_s_rss(z=z, R=ld_matrix, n=n)
    cd <- susieR::kriging_rss(z=z, R=ld_matrix, n=n)$conditional_dist
    flagged <- snp_ids[which(cd$logLR > 2 & abs(cd$z) > 2)]
    cat(sprintf('%s estimate_s_rss s = %.4f; kriging_rss flags: %s\n', label, s,
                if (length(flagged)) paste(flagged, collapse=', ') else 'none'))
    list(s=s, flagged=flagged)
}

z_gwas <- gwas_beta / gwas_se
z_eqtl <- eqtl_beta / eqtl_se

## What an allele-coding mismatch looks like: flip the sign of one SNP next to the
## GWAS signal (as if its effect allele were the panel's other allele) and re-check.
z_bad <- z_gwas; z_bad[causal1 + 1] <- -z_bad[causal1 + 1]
bad <- check_z_ld(z_bad, gwas_N, 'GWAS with one flipped allele')
stopifnot(snp_ids[causal1 + 1] %in% bad$flagged)

chk_gwas <- check_z_ld(z_gwas, gwas_N, 'GWAS')
chk_eqtl <- check_z_ld(z_eqtl, eqtl_N, 'eQTL')
require_consistent_ld(list(chk_gwas, chk_eqtl))

gwas_data <- list(beta=gwas_beta, varbeta=gwas_se^2, snp=snp_ids, position=positions,
                   type='cc', s=0.3, N=gwas_N, LD=ld_matrix)
eqtl_data <- list(beta=eqtl_beta, varbeta=eqtl_se^2, snp=snp_ids, position=positions,
                   type='quant', sdY=1, N=eqtl_N, LD=ld_matrix)

## L = 10 = max number of credible sets to detect; SuSiE returns fewer when fewer are supported.
## Reference-panel LD: keep susie_rss's estimate_residual_variance = FALSE (default).
## In-sample LD (z and R from the same genotypes): add estimate_residual_variance = TRUE.
s_gwas <- runsusie(gwas_data, L=10)
s_eqtl <- runsusie(eqtl_data, L=10)

n_cs_gwas <- if (!is.null(summary(s_gwas)$cs)) nrow(summary(s_gwas)$cs) else 0
n_cs_eqtl <- if (!is.null(summary(s_eqtl)$cs)) nrow(summary(s_eqtl)$cs) else 0
cat(sprintf('\nGWAS credible sets: %d | eQTL credible sets: %d\n', n_cs_gwas, n_cs_eqtl))

## p12 = 5e-6: Wallace 2020 baseline and coloc.susie's default (coloc.abf's default is 1e-5)
res_susie <- coloc.susie(s_gwas, s_eqtl, p1=1e-4, p2=1e-4, p12=5e-6)

report_susie_coloc(res_susie)
