# Correctly scaled synthetic RSS variation and observable example failure branches.
source("skills/pipelines/colocalization/scripts/run_coloc.R")
source("skills/pipelines/colocalization/scripts/coloc_checks.R")
scratch <- tempfile("coloc-sampling-"); dir.create(scratch)
m <- 160L; ids <- paste0("sampling", seq_len(m)); N <- 10000
R <- .5^abs(outer(seq_len(m), seq_len(m), "-")); U <- chol(R)
ncp <- numeric(m); ncp[40] <- 12
v <- data.frame(snp = ids, chr = "1", position = seq_len(m) + 1000,
                counted_allele = "A", other_allele = "C")
write_table(v, file.path(scratch, "v.tsv"))
write.table(R, file.path(scratch, "r.tsv"), row.names = FALSE, col.names = FALSE, quote = FALSE)
ld <- list(matrix = "r.tsv", variants = "v.tsv", build = "GRCh38", ancestry = "EUR",
           source = "synthetic exact AR1", measure = "signed_r")
trait <- list(file = "trait.tsv", type = "quant", N = N, sdY = 1, build = "GRCh38",
              ancestry = "EUR", source = "synthetic RSS model", ld = ld)
cfg <- list(method = "susie", build = "GRCh38", region = list(chr = "1", start = 1000, end = 2000),
            trait1 = trait, trait2 = trait, L = 4)
jsonlite::write_json(cfg, file.path(scratch, "config.json"), auto_unbox = TRUE, digits = NA)

# Do not select only draws that pass diagnostics or weaken the diagnostic threshold.
set.seed(761)
draws <- replicate(50, drop(R %*% ncp + t(U) %*% rnorm(m)), simplify = FALSE)
estimated_s <- numeric(50); outcomes <- character(50)
for (i in seq_len(50)) {
  z <- draws[[i]]
  estimated_s[i] <- susieR::estimate_s_rss(z, R, n = N)
  cd <- susieR::kriging_rss(z, R, n = N)$conditional_dist
  expected_review <- estimated_s[i] > .05 || any(cd$logLR > 2 & abs(cd$z) > 2)
  d <- data.frame(snp = ids, chr = "1", position = v$position, effect_allele = "A",
                  other_allele = "C", beta = z * .01, se = .01)
  write_table(d, file.path(scratch, "trait.tsv"))
  out <- file.path(scratch, paste0("out", i))
  result <- tryCatch(run_coloc(file.path(scratch, "config.json"), out), error = identity)
  record <- jsonlite::read_json(file.path(out, "run.json"), simplifyVector = TRUE)
  outcomes[i] <- record$status
  stopifnot(abs(record$qc$ld1$estimated_s - estimated_s[i]) < 1e-6)
  if (expected_review) {
    stopifnot(inherits(result, "error"), record$status == "review_required",
              !file.exists(file.path(out, "summary.tsv")), !file.exists(file.path(out, "coloc_result.rds")))
  } else {
    stopifnot(!inherits(result, "error"), record$status == "complete")
    posterior <- read.delim(file.path(out, "summary.tsv"))
    stopifnot(max(posterior$PP.H4.abf) > .9)
  }
}
stopifnot(any(outcomes == "complete"), any(outcomes == "review_required"))
cat("Matched-LD unit-variance RSS outcomes across 50 draws:\n"); print(table(outcomes))
cat("Estimated s distribution (review threshold remains 0.05):\n"); print(summary(estimated_s))

# The examples must stop on flagged diagnostics before any inference step is reached.
reached_inference <- FALSE
diagnostic_error <- tryCatch({
  require_consistent_ld(list(list(s = .06, flagged = character())))
  reached_inference <- TRUE
}, error = identity)
stopifnot(inherits(diagnostic_error, "coloc_review_required"), !reached_inference)
switch_error <- tryCatch(require_consistent_ld(list(list(s = .001, flagged = "sampling40"))), error = identity)
stopifnot(inherits(switch_error, "coloc_review_required"))
stopifnot(isTRUE(require_consistent_ld(list(list(s = .001, flagged = character())))))

# Obtain a real native no-credible-set result and check the example's returned interpretation.
dimnames(R) <- list(ids, ids)
weak <- list(beta = 1e-8 * sin(seq_len(m)), varbeta = rep(.0001, m),
             snp = ids, position = v$position, type = "quant", sdY = 1, N = N, LD = R)
f <- suppressWarnings(coloc::runsusie(weak, L = 4, estimate_residual_variance = FALSE))
empty_result <- coloc::coloc.susie(f, f, p12 = 5e-6)
empty_status <- report_susie_coloc(empty_result)
stopifnot(empty_status$status == "unresolved", is.null(empty_status$summary))
unlink(scratch, recursive = TRUE)
cat("PASS: RSS sampling/review outcomes and example diagnostic/unresolved branches\n")
