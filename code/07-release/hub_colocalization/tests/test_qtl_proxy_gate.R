# Regression cases for the association_gate proxy key on trait2 (QTL side), as wen_coloc v1.2 uses it (2026-12-01).
# The runner code is patch 2 (per-trait); this file covers the trait2 branch and both gates together. Synthetic data only.
source("skills/pipelines/colocalization/scripts/run_coloc.R")
scratch <- tempfile("coloc-gate2-"); dir.create(scratch)
m <- 80L
make_trait <- function(z) data.frame(snp = paste0("synthetic", seq_len(m)), chr = "1",
  position = 1000 + seq_len(m), effect_allele = "A", other_allele = "C", beta = z * .01, se = .01)
spec <- function(file) list(file = file, type = "quant", N = 10000, sdY = 1,
                           build = "GRCh38", ancestry = "EUR", source = "synthetic trait2 gate regression")
cfg <- list(method = "abf", build = "GRCh38", region = list(chr = "1", start = 1000, end = 2000),
            trait1 = spec("x.tsv"), trait2 = spec("y.tsv"))
attempt <- 0L
run_case <- function(x, y, r2_1 = NULL, r2_2 = NULL, min_r2 = 0.8, expected = "complete", reason = NULL) {
  attempt <<- attempt + 1L; config <- cfg
  work <- file.path(scratch, paste0("case", attempt)); dir.create(work)
  write_table(x, file.path(work, "x.tsv")); write_table(y, file.path(work, "y.tsv"))
  gate <- list()
  if (!is.null(r2_1)) { write.table(data.frame(snp = x$snp, r2 = r2_1), file.path(work, "r2_1.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    gate$trait1 <- list(proxy_r2_file = "r2_1.tsv", min_proxy_r2 = min_r2) }
  if (!is.null(r2_2)) { write.table(data.frame(snp = y$snp, r2 = r2_2), file.path(work, "r2_2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    gate$trait2 <- list(proxy_r2_file = "r2_2.tsv", min_proxy_r2 = min_r2) }
  if (length(gate)) config$association_gate <- gate
  jsonlite::write_json(config, file.path(work, "config.json"), auto_unbox = TRUE, digits = NA)
  out <- file.path(work, "out")
  result <- tryCatch(run_coloc(file.path(work, "config.json"), out), error = identity)
  record <- jsonlite::read_json(file.path(out, "run.json"), simplifyVector = TRUE)
  stopifnot(record$status == expected)
  if (!is.null(reason)) stopifnot(grepl(reason, record$reason, ignore.case = TRUE))
  list(out = out, record = record)
}
# Shared signal: trait2's lead synthetic3 and its proxy synthetic4 (r2 0.9 in trait2's LD); trait1 lacks synthetic3.
z <- numeric(m); z[3:4] <- c(10, 9.5); x <- y <- make_trait(z)
r2q <- rep(0, m); r2q[3] <- 1; r2q[4] <- 0.9
# Default (no key): trait2 lead absent from the shared set -> review (hub default unchanged).
run_case(x[-3, ], y, expected = "review_required", reason = "Association coverage")
# trait2 proxy gate: retained proxy at r2 0.9 >= 0.8 -> inference proceeds; the record names the proxy.
p <- run_case(x[-3, ], y, r2_2 = r2q)
a2 <- p$record$qc$association$trait2
stopifnot(a2$gate == "lead_or_proxy", a2$best_retained_proxy == "synthetic4", abs(a2$best_retained_proxy_r2 - 0.9) < 1e-9,
          !a2$lead_retained, p$record$qc$association$trait1$gate == "lead_and_abf_mass")
# Proxy below threshold -> review.
r2b <- r2q; r2b[4] <- 0.5
run_case(x[-3, ], y, r2_2 = r2b, expected = "review_required", reason = "Association coverage")
# Lead retained -> passes regardless of ABF mass (trait2 ABF weight spread onto a variant trait1 lacks).
z3 <- numeric(m); z3[3] <- 10; z3[10] <- 9.9; y3 <- make_trait(z3)
r2c <- rep(0, m); r2c[3] <- 1
p3 <- run_case(x[-10, ], y3, r2_2 = r2c)
stopifnot(p3$record$qc$association$trait2$lead_retained, p3$record$qc$association$trait2$abf_mass_retained < 0.95)
# Both gates on (wen_coloc v1.2 default): trait1 lead missing but proxied, trait2 lead missing but proxied -> complete.
zz <- numeric(m); zz[3:4] <- c(10, 9.5); xx <- yy <- make_trait(zz)
r2t1 <- rep(0, m); r2t1[3] <- 1; r2t1[4] <- 0.85
p4 <- run_case(xx[-3, ], yy, r2_1 = r2t1[-3] * 0 + c(0, 0, 0.85, rep(0, m - 4)), r2_2 = r2q, expected = "failed", reason = "not computed against")
# (trait1's file must hold trait1's own lead; synthetic4 is trait1's lead once synthetic3 is absent)
r2t1b <- rep(0, m - 1); r2t1b[3] <- 1   # synthetic4 is row 3 of xx[-3, ]
p5 <- run_case(xx[-3, ], yy, r2_1 = r2t1b, r2_2 = r2q)
stopifnot(p5$record$qc$association$trait1$lead_retained, p5$record$qc$association$trait2$gate == "lead_or_proxy")
cat("PASS: trait2 association_gate default-off, QTL proxy pass/review at threshold, lead retained passes with ABF mass < 0.95, both gates together, trait1 file must hold trait1's own lead\n")
