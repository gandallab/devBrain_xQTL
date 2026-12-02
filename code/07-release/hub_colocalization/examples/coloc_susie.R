# Reference: coloc 5.2.3+, susieR 0.12.35+ | Verify API if version differs
## SuSiE-coloc for multiple causal variants
##
## When a locus has multiple independent signals, standard coloc.abf
## can give misleading results. SuSiE-coloc tests each pair of
## credible sets between datasets.

library(coloc)
library(susieR)
example_file <- if (sys.nframe() > 0L) sys.frame(1)$ofile else
    sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])
source(file.path(dirname(example_file), '..', 'scripts', 'coloc_checks.R'))

# --- Simulate data with two causal variants ---
set.seed(42)
n_snps <- 500
positions <- sort(sample(30000000:31000000, n_snps))

# Two causal SNPs
causal1 <- which.min(abs(positions - 30300000))
causal2 <- which.min(abs(positions - 30700000))

# Simulated LD matrix: AR(1), r = 0.8^|i-j| (positive definite)
# In practice, compute signed r from an ancestry-matched reference panel
# (plink --r square --keep-allele-order, or plink2 --r-unphased square ref-based)
# with every beta aligned to the panel's counted allele.
ld_matrix <- 0.8^abs(outer(1:n_snps, 1:n_snps, '-'))

# z-scores must be consistent with the LD: z ~ N(R %*% ncp, R).
# (Independent per-SNP noise under a correlated R is what SuSiE rejects as LD mismatch.)
U <- chol(ld_matrix)
sim_z <- function(ncp) drop(ld_matrix %*% ncp + t(U) %*% rnorm(n_snps))

gwas_se <- rep(0.025, n_snps)
ncp_gwas <- numeric(n_snps)
ncp_gwas[causal1] <- 8   # expected z at each causal SNP
ncp_gwas[causal2] <- 7
gwas_beta <- sim_z(ncp_gwas) * gwas_se

eqtl_se <- rep(0.04, n_snps)
ncp_eqtl <- numeric(n_snps)
# Shared signal at causal1 only
ncp_eqtl[causal1] <- 9
eqtl_beta <- sim_z(ncp_eqtl) * eqtl_se

snp_ids <- paste0('rs', 1:n_snps)

# coloc::runsusie matches the `snp` vector to dimnames(LD); unnamed LD errors out.
dimnames(ld_matrix) <- list(snp_ids, snp_ids)

# --- Format for SuSiE ---
gwas_data <- list(
  beta = gwas_beta, varbeta = gwas_se^2,
  snp = snp_ids, position = positions,
  type = 'cc', s = 0.3, N = 50000, LD = ld_matrix
)

eqtl_data <- list(
  beta = eqtl_beta, varbeta = eqtl_se^2,
  snp = snp_ids, position = positions,
  type = 'quant', N = 500, sdY = 1, LD = ld_matrix
)

# --- Run SuSiE on each dataset ---
# L: Maximum number of causal variants to consider
# L = 10 is a reasonable default; increase if many signals expected
susie_gwas <- runsusie(gwas_data, L = 10)
susie_eqtl <- runsusie(eqtl_data, L = 10)

n_gwas_cs <- if (is.null(summary(susie_gwas)$cs)) 0 else nrow(summary(susie_gwas)$cs)
n_eqtl_cs <- if (is.null(summary(susie_eqtl)$cs)) 0 else nrow(summary(susie_eqtl)$cs)
cat('GWAS credible sets found:', n_gwas_cs, '\n')
cat('eQTL credible sets found:', n_eqtl_cs, '\n')

# --- Run SuSiE-coloc ---
# p12 = 5e-6 (Wallace 2020; also coloc.susie's default), passed explicitly for the record
result <- coloc.susie(susie_gwas, susie_eqtl, p12 = 5e-6)

report_susie_coloc(result)
# Each row is one credible-set pair: hit1/hit2 are lead SNPs, idx1/idx2 CS indices.
