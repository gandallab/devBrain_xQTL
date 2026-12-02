# Regression cases for the opt-in min_overlap_traits key (2026-11-30). Synthetic data only.
# trait2 carries its full regional table: 80 variants shared with trait1 plus 100 trait2-only variants (fraction 0.44).
source("skills/pipelines/colocalization/scripts/run_coloc.R")
scratch <- tempfile("coloc-overlap-"); dir.create(scratch)
make_trait <- function(pos, z) data.frame(snp = paste0("synthetic", pos), chr = "1", position = pos,
  effect_allele = "A", other_allele = "C", beta = z * .01, se = .01)
spec <- function(file) list(file = file, type = "quant", N = 10000, sdY = 1,
                           build = "GRCh38", ancestry = "EUR", source = "synthetic overlap regression")
base <- list(method = "abf", build = "GRCh38", region = list(chr = "1", start = 1000, end = 2000),
             min_overlap = 0.5, trait1 = spec("x.tsv"), trait2 = spec("y.tsv"))
attempt <- 0L
run_case <- function(x, y, traits = NULL, expected, reason = NULL) {
  attempt <<- attempt + 1L; config <- base
  if (!is.null(traits)) config$min_overlap_traits <- traits
  work <- file.path(scratch, paste0("case", attempt)); dir.create(work)
  write_table(x, file.path(work, "x.tsv")); write_table(y, file.path(work, "y.tsv"))
  jsonlite::write_json(config, file.path(work, "config.json"), auto_unbox = FALSE, digits = NA)
  out <- file.path(work, "out")
  tryCatch(run_coloc(file.path(work, "config.json"), out), error = identity)
  record <- jsonlite::read_json(file.path(out, "run.json"), simplifyVector = TRUE)
  stopifnot(record$status == expected)
  if (!is.null(reason)) stopifnot(grepl(reason, record$reason, ignore.case = TRUE))
  record
}
shared <- 1001:1080; extra <- 1101:1200
z1 <- numeric(length(shared)); z1[1] <- 10
x <- make_trait(shared, z1)
y <- rbind(make_trait(shared, z1), make_trait(extra, numeric(length(extra))))
# Default (both traits checked): trait2 overlap 80/180 < 0.5 fails, as before the patch.
run_case(x, y, expected = "failed", reason = "Insufficient regional variant overlap")
run_case(x, y, traits = c("trait1", "trait2"), expected = "failed", reason = "Insufficient regional variant overlap")
# Overlap checked on trait1 only: shared lead, inference proceeds; trait2 overlap is still recorded.
r <- run_case(x, y, traits = "trait1", expected = "complete")
stopifnot(abs(r$qc$fraction_trait2 - 80 / 180) < 1e-9, abs(r$qc$fraction_trait1 - 1) < 1e-9,
          identical(r$parameters$min_overlap_traits, "trait1"), isTRUE(r$qc$association$trait2$lead_retained))
# QTL lead absent from trait1 (e.g. an indel or non-EUR variant): the trait2 lead gate now sees it and stops the pair.
y2 <- y; y2$beta[y2$position == 1150] <- 0.12
r <- run_case(x, y2, traits = "trait1", expected = "review_required", reason = "Association coverage")
stopifnot(!isTRUE(r$qc$association$trait2$lead_retained), r$qc$association$trait2$lead_snps == "synthetic1150")
# The same pair with trait2 pre-filtered to the shared variants (the wen_coloc v1.1 behaviour) passes silently.
run_case(x, y2[y2$position %in% shared, ], traits = "trait1", expected = "complete")
# Invalid values are rejected.
run_case(x, y, traits = "trait3", expected = "failed", reason = "min_overlap_traits")
cat("PASS: min_overlap_traits default unchanged, trait1-only overlap with trait2 fraction recorded, absent trait2 lead -> review_required, invalid value rejected\n")
