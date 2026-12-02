# Regression cases from the 2026-11-25 adversarial review. Synthetic data only.
source("skills/pipelines/colocalization/scripts/run_coloc.R")
scratch <- tempfile("coloc-adversarial-"); dir.create(scratch)
m <- 80L
make_trait <- function(z) data.frame(snp = paste0("synthetic", seq_len(m)), chr = "1",
  position = 1000 + seq_len(m), effect_allele = "A", other_allele = "C", beta = z * .01, se = .01)
spec <- function(file) list(file = file, type = "quant", N = 10000, sdY = 1,
                           build = "GRCh38", ancestry = "EUR", source = "synthetic review regression")
cfg <- list(method = "abf", build = "GRCh38", region = list(chr = "1", start = 1000, end = 2000),
            trait1 = spec("x.tsv"), trait2 = spec("y.tsv"))
attempt <- 0L
run_case <- function(x, y, config = cfg, expected = "complete", reason = NULL, variants = NULL,
                     ld_matrix = NULL) {
  attempt <<- attempt + 1L
  work <- file.path(scratch, paste0("case", attempt)); dir.create(work)
  write_table(x, file.path(work, "x.tsv")); write_table(y, file.path(work, "y.tsv"))
  if (!is.null(variants)) write_table(variants, file.path(work, "v.tsv"))
  if (!is.null(ld_matrix)) write.table(ld_matrix, file.path(work, config$trait1$ld$matrix),
    row.names = FALSE, col.names = FALSE, quote = FALSE)
  jsonlite::write_json(config, file.path(work, "config.json"), auto_unbox = TRUE, digits = NA)
  out <- file.path(work, "out")
  result <- tryCatch(run_coloc(file.path(work, "config.json"), out), error = identity)
  record <- jsonlite::read_json(file.path(out, "run.json"), simplifyVector = TRUE)
  stopifnot(record$status == expected)
  if (expected %in% c("failed", "review_required")) {
    stopifnot(inherits(result, "error"), !file.exists(file.path(out, "summary.tsv")),
              !file.exists(file.path(out, "coloc_result.rds")))
  } else stopifnot(!inherits(result, "error"))
  if (!is.null(reason)) stopifnot(grepl(reason, record$reason, ignore.case = TRUE))
  invisible(list(out = out, record = record))
}
summary_of <- function(r) read.delim(file.path(r$out, "summary.tsv"))

# Full data distinguish the two signals; dropping a single lead must require review.
z1 <- z2 <- numeric(m); z1[1:2] <- c(14, 9.8); z2[1:2] <- c(9.8, 14)
x <- make_trait(z1); y <- make_trait(z2)
full <- run_case(x, y); stopifnot(summary_of(full)$PP.H3.abf > .99)
lost <- run_case(x, y[-1, ], expected = "review_required", reason = "Association coverage")
stopifnot(lost$record$qc$fraction_trait1 > .98,
          !lost$record$qc$association$trait1$lead_retained,
          lost$record$qc$association$trait1$abf_mass_retained < .01)

# Retaining the strongest SNP is insufficient when another signal carries substantial evidence.
z1[1:2] <- c(10, 9.99); x2 <- make_trait(z1)
mass <- run_case(x2, x2[-2, ], expected = "review_required", reason = "Association coverage")
stopifnot(mass$record$qc$association$trait1$lead_retained,
          mass$record$qc$association$trait1$abf_mass_retained < .95)

# Losing a lead through an allele exclusion (not just an absent ID) must also stop inference.
z <- numeric(m); z[1] <- 10; x <- y <- make_trait(z)
pal <- y; pal$other_allele[1] <- "G"
run_case(x, pal, expected = "review_required", reason = "Association coverage")

# Removing an uninformative background variant should still allow a valid analysis.
background <- run_case(x, y[-m, ]); stopifnot(summary_of(background)$PP.H4.abf > .99)

# Same normalized variant with a new ID, including swapped alleles, must be rejected.
alias <- x[1, ]; alias$snp <- "synthetic_alias"
run_case(rbind(x, alias), y, expected = "failed", reason = "duplicate normalized")
alias$effect_allele <- "C"; alias$other_allele <- "A"; alias$beta <- -alias$beta
run_case(rbind(x, alias), y, expected = "failed", reason = "duplicate normalized")
# Distinct allele pairs at one position are not aliases of the same variant.
different <- x[2, ]; different$snp <- "synthetic_other_alt"; different$other_allele <- "G"
run_case(rbind(x, different), rbind(y, different))

# Duplicate headers are rejected regardless of column order and field type.
for (field in c("beta", "se", "effect_allele")) {
  duplicate <- x; duplicate$extra <- x[[field]]; names(duplicate)[ncol(duplicate)] <- field
  run_case(duplicate, y, expected = "failed", reason = "Duplicate column")
  reordered <- duplicate[rev(seq_len(ncol(duplicate)))]; names(reordered) <- rev(names(duplicate))
  run_case(reordered, y, expected = "failed", reason = "Duplicate column")
}

# Allele-aligned exports contain only canonical values and recomputed z, never stale EAF or z.
swapped <- y; swapped$effect_allele[1] <- "C"; swapped$other_allele[1] <- "A"
swapped$beta[1] <- -swapped$beta[1]; swapped$z <- swapped$beta / swapped$se
swapped$eaf <- .2; swapped$source_label <- "original-effect-allele"
export <- run_case(x, swapped)
aligned <- read.delim(file.path(export$out, "trait2_aligned.tsv"))
stopifnot(all(aligned$z == aligned$beta / aligned$se), aligned$z[1] == 10,
          !any(c("eaf", "source_label") %in% names(aligned)),
          all(c("z", "eaf", "source_label") %in% export$record$qc$trait2$omitted_columns))

# Input identity checks also apply to LD variant metadata, before matrix loading.
ld <- list(matrix = "unused.tsv", variants = "v.tsv", build = "GRCh38", ancestry = "EUR",
           measure = "signed_r", source = "synthetic LD validation")
scfg <- cfg; scfg$method <- "susie"; scfg$trait1$ld <- scfg$trait2$ld <- ld
v <- x[c("snp", "chr", "position", "effect_allele", "other_allele")]
names(v)[4] <- "counted_allele"
alias_v <- v[1, ]; alias_v$snp <- "LD_alias"
run_case(x, y, scfg, expected = "failed", reason = "duplicate normalized", variants = rbind(v, alias_v))
duplicate_v <- v; duplicate_v$extra <- v$counted_allele; names(duplicate_v)[ncol(duplicate_v)] <- "counted_allele"
run_case(x, y, scfg, expected = "failed", reason = "Duplicate column", variants = duplicate_v)
ld_lost <- run_case(x, y, scfg, expected = "review_required", reason = "Association coverage",
  variants = v[-1, ], ld_matrix = .5^abs(outer(seq_len(m - 1), seq_len(m - 1), "-")))
stopifnot(!ld_lost$record$qc$association$trait1$lead_retained)

# The prior-sensitivity grid should expose a genuinely borderline shared signal.
z[1] <- 4.5; borderline <- run_case(make_trait(z), make_trait(z))
sensitivity <- read.delim(file.path(borderline$out, "sensitivity.tsv"))
stopifnot(any(sensitivity$h4_pass), any(!sensitivity$h4_pass))
unlink(scratch, recursive = TRUE)
cat("PASS: lost lead/evidence gates, variant aliases, duplicate headers, canonical exports, LD metadata and borderline sensitivity\n")
