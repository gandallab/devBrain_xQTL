# Regression cases for the opt-in association_gate proxy key (2026-11-26). Synthetic data only.
source("skills/pipelines/colocalization/scripts/run_coloc.R")
scratch <- tempfile("coloc-gate-"); dir.create(scratch)
m <- 80L
make_trait <- function(z) data.frame(snp = paste0("synthetic", seq_len(m)), chr = "1",
  position = 1000 + seq_len(m), effect_allele = "A", other_allele = "C", beta = z * .01, se = .01)
spec <- function(file) list(file = file, type = "quant", N = 10000, sdY = 1,
                           build = "GRCh38", ancestry = "EUR", source = "synthetic gate regression")
cfg <- list(method = "abf", build = "GRCh38", region = list(chr = "1", start = 1000, end = 2000),
            trait1 = spec("x.tsv"), trait2 = spec("y.tsv"))
attempt <- 0L
run_case <- function(x, y, r2 = NULL, min_r2 = 0.8, expected = "complete", reason = NULL) {
  attempt <<- attempt + 1L; config <- cfg
  work <- file.path(scratch, paste0("case", attempt)); dir.create(work)
  write_table(x, file.path(work, "x.tsv")); write_table(y, file.path(work, "y.tsv"))
  if (!is.null(r2)) {
    write.table(data.frame(snp = x$snp, r2 = r2), file.path(work, "r2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    config$association_gate <- list(trait1 = list(proxy_r2_file = "r2.tsv", min_proxy_r2 = min_r2))
  }
  jsonlite::write_json(config, file.path(work, "config.json"), auto_unbox = TRUE, digits = NA)
  out <- file.path(work, "out")
  result <- tryCatch(run_coloc(file.path(work, "config.json"), out), error = identity)
  record <- jsonlite::read_json(file.path(out, "run.json"), simplifyVector = TRUE)
  stopifnot(record$status == expected)
  if (!is.null(reason)) stopifnot(grepl(reason, record$reason, ignore.case = TRUE))
  list(out = out, record = record)
}
# Shared signal carried by synthetic1 (lead) and its proxy synthetic2 in both traits.
z <- numeric(m); z[1:2] <- c(10, 9.5); x <- y <- make_trait(z)
r2 <- rep(0, m); r2[1] <- 1; r2[2] <- 0.9
# Default (no key): lost lead requires review, exactly as before.
run_case(x, y[-1, ], expected = "review_required", reason = "Association coverage")
# Proxy gate: retained proxy at r2 0.9 >= 0.8 lets inference proceed and records the proxy.
p <- run_case(x, y[-1, ], r2 = r2)
a1 <- p$record$qc$association$trait1
stopifnot(a1$gate == "lead_or_proxy", a1$best_retained_proxy == "synthetic2", abs(a1$best_retained_proxy_r2 - 0.9) < 1e-9,
          !a1$lead_retained, p$record$qc$association$trait2$gate == "lead_and_abf_mass")
# Proxy below threshold still requires review.
r2b <- r2; r2b[2] <- 0.5
run_case(x, y[-1, ], r2 = r2b, expected = "review_required", reason = "Association coverage")
# The QTL-side (trait2) gate is unchanged: losing trait2's lead still requires review.
z2 <- numeric(m); z2[3] <- 10; y2 <- make_trait(z2)
run_case(x[-3, ], y2, r2 = r2[-3], expected = "review_required", reason = "Association coverage")   # trait2 lead absent from trait1
# A proxy file not computed against the runner's own lead is rejected.
r2c <- r2; r2c[1] <- 0.7; r2c[5] <- 1
run_case(x, y[-1, ], r2 = r2c, expected = "failed", reason = "not computed against")
cat("PASS: association_gate default-off, proxy pass/review at threshold, trait2 gate unchanged, lead-mismatched r2 file rejected\n")
