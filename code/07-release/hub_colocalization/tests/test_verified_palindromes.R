# Regression cases for the opt-in verified_palindromes key (2026-11-25). Synthetic data only.
source("skills/pipelines/colocalization/scripts/run_coloc.R")
scratch <- tempfile("coloc-palindromes-"); dir.create(scratch)
m <- 80L
make_trait <- function(z) data.frame(snp = paste0("synthetic", seq_len(m)), chr = "1",
  position = 1000 + seq_len(m), effect_allele = "A", other_allele = "C", beta = z * .01, se = .01)
spec <- function(file) list(file = file, type = "quant", N = 10000, sdY = 1,
                           build = "GRCh38", ancestry = "EUR", source = "synthetic palindrome regression")
cfg <- list(method = "abf", build = "GRCh38", region = list(chr = "1", start = 1000, end = 2000),
            trait1 = spec("x.tsv"), trait2 = spec("y.tsv"))
attempt <- 0L
run_case <- function(x, y, config = cfg, expected = "complete", verified = NULL) {
  attempt <<- attempt + 1L
  work <- file.path(scratch, paste0("case", attempt)); dir.create(work)
  write_table(x, file.path(work, "x.tsv")); write_table(y, file.path(work, "y.tsv"))
  if (!is.null(verified)) { writeLines(verified, file.path(work, "verified.txt")); config$verified_palindromes <- "verified.txt" }
  jsonlite::write_json(config, file.path(work, "config.json"), auto_unbox = TRUE, digits = NA)
  out <- file.path(work, "out")
  result <- tryCatch(run_coloc(file.path(work, "config.json"), out), error = identity)
  record <- jsonlite::read_json(file.path(out, "run.json"), simplifyVector = TRUE)
  stopifnot(record$status == expected)
  list(out = out, record = record, harm = read.delim(file.path(out, "harmonization.tsv")))
}
# Shared causal SNP is palindromic (A/T) in both traits; trait2 reports the other allele as effect.
z <- numeric(m); z[1] <- 10; x <- y <- make_trait(z)
x$other_allele[1] <- "T"; y$other_allele[1] <- "T"
y$effect_allele[1] <- "T"; y$other_allele[1] <- "A"; y$beta[1] <- -y$beta[1]
# Default behaviour is unchanged: the palindrome is dropped and the lost lead requires review.
d <- run_case(x, y, expected = "review_required")
stopifnot(d$harm$action[d$harm$snp == "synthetic1"] == "drop_palindromic")
# An unrelated verified list does not rescue it.
u <- run_case(x, y, expected = "review_required", verified = c("synthetic5", "not_in_data"))
# Declaring the SNP verified keeps it, flips trait2 correctly and supports a shared signal.
v <- run_case(x, y, verified = "synthetic1")
stopifnot(v$harm$action[v$harm$snp == "synthetic1"] == "flip_trait2_verified_palindrome",
          v$record$qc$verified_palindromes_kept == 1,
          read.delim(file.path(v$out, "summary.tsv"))$PP.H4.abf > .99,
          !is.null(v$record$inputs$verified_palindromes$md5))
cat("PASS: verified_palindromes default-off, unrelated lists ignored, verified palindrome kept/flipped with audit and md5\n")
