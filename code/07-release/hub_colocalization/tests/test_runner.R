# Synthetic fixtures only. Run from the repository root with Rscript.
source("skills/pipelines/colocalization/scripts/run_coloc.R")
stopifnot(requireNamespace("jsonlite", quietly = TRUE), requireNamespace("susieR", quietly = TRUE))
scratch <- tempfile("coloc-tests-"); dir.create(scratch)
set.seed(42)
m <- 500L; ids <- paste0("synthetic", seq_len(m))
R <- 0.8^abs(outer(seq_len(m), seq_len(m), "-"))
sim <- function(causal, strength = 12) {
  ncp <- numeric(m); ncp[causal] <- strength
  # Correct RSS sampling variation: z ~ N(R*ncp, R).
  z <- drop(R %*% ncp + t(chol(R)) %*% rnorm(m))
  data.frame(snp = ids, chr = "1", position = seq_len(m) + 1000,
             effect_allele = "A", other_allele = "C", beta = z * 0.01, se = 0.01)
}
x <- sim(40); shared <- sim(40); distinct <- sim(120)
v <- data.frame(snp = ids, chr = "1", position = x$position, counted_allele = "A", other_allele = "C")
write_table(x, file.path(scratch, "x.tsv")); write_table(shared, file.path(scratch, "y.tsv"))
write_table(v, file.path(scratch, "v.tsv"))
write.table(R, file.path(scratch, "r.tsv"), row.names = FALSE, col.names = FALSE, quote = FALSE)
trait <- function(file) list(file = file, type = "quant", N = 10000, sdY = 1,
                            ancestry = "EUR", build = "GRCh38", source = "synthetic test only")
cfg <- list(method = "abf", build = "GRCh38", region = list(chr = "1", start = 1000, end = 2000),
            trait1 = trait("x.tsv"), trait2 = trait("y.tsv"))
attempt <- 0L
run <- function(config = cfg, bad = NULL) {
  attempt <<- attempt + 1L
  path <- file.path(scratch, paste0("cfg", attempt, ".json"))
  out <- file.path(scratch, paste0("out", attempt))
  jsonlite::write_json(config, path, auto_unbox = TRUE)
  result <- tryCatch(run_coloc(path, out), error = identity)
  status <- jsonlite::read_json(file.path(out, "run.json"), simplifyVector = TRUE)
  if (!is.null(bad)) {
    stopifnot(inherits(result, "error"), grepl(bad, status$reason, ignore.case = TRUE),
              status$status %in% c("failed", "review_required"), !file.exists(file.path(out, "summary.tsv")))
  } else if (inherits(result, "error")) {
    print(status$qc); stop(conditionMessage(result))
  }
  invisible(list(out = out, status = status))
}
get_pp <- function(r) read.delim(file.path(r$out, "summary.tsv"))

# Analytical parity and shared vs distinct causal signals.
a <- run(); stopifnot(get_pp(a)$PP.H4.abf > 0.95)
as_dataset <- function(d) list(snp = d$snp, position = d$position, beta = d$beta,
                              varbeta = d$se^2, type = "quant", N = 10000, sdY = 1)
direct <- coloc::coloc.abf(as_dataset(x), as_dataset(shared), p12 = 5e-6)
pp <- paste0("PP.H", 0:4, ".abf")
stopifnot(max(abs(unlist(get_pp(a)[pp]) - direct$summary[pp])) < 1e-8)
sens <- read.delim(file.path(a$out, "sensitivity.tsv"))
stopifnot(length(unique(sens$p12)) == 5L, all(diff(sens$PP.H4.abf) >= -1e-8))
# Exercise the actual command-line entrypoint as well as the sourced function.
cli_out <- file.path(scratch, "cli")
cli_code <- system2(file.path(R.home("bin"), "Rscript"), c(
  "skills/pipelines/colocalization/scripts/run_coloc.R", "--config",
  shQuote(file.path(scratch, "cfg1.json")), "--out", shQuote(cli_out)),
  stdout = file.path(scratch, "cli.log"), stderr = file.path(scratch, "cli.err"))
stopifnot(cli_code == 0L, file.exists(file.path(cli_out, "summary.tsv")))
# Mixed case-control GWAS and quantitative QTL uses the correct log-OR prior.
cc_cfg <- cfg; cc_cfg$trait1$type <- "cc"; cc_cfg$trait1$sdY <- NULL; cc_cfg$trait1$s <- 0.3
cc <- run(cc_cfg)
cc_d <- as_dataset(x); cc_d$type <- "cc"; cc_d$sdY <- NULL; cc_d$s <- 0.3
cc_direct <- coloc::coloc.abf(cc_d, as_dataset(shared), p12 = 5e-6)
stopifnot(max(abs(unlist(get_pp(cc)[pp]) - cc_direct$summary[pp])) < 1e-8)
write_table(distinct, file.path(scratch, "y.tsv")); b <- run()
stopifnot(get_pp(b)$PP.H3.abf > 0.95)

# Beta sign is irrelevant to standard ABF, even without swapping allele labels.
opposite <- shared; opposite$beta <- -opposite$beta
write_table(opposite, file.path(scratch, "y.tsv")); b <- run()
stopifnot(max(abs(unlist(get_pp(a)[pp]) - unlist(get_pp(b)[pp]))) < 1e-8)

# Rejected inputs, missingness, insufficient overlap and stale output protection.
dup <- rbind(shared, shared[1, ]); write_table(dup, file.path(scratch, "y.tsv")); run(bad = "duplicate")
bad <- shared; bad$se[1] <- 0; write_table(bad, file.path(scratch, "y.tsv")); run(bad = "finite SE")
bad <- shared; bad$position[1] <- 1900
write_table(bad, file.path(scratch, "y.tsv")); run(bad = "coordinates")
write_table(shared[1:30, ], file.path(scratch, "y.tsv")); run(bad = "overlap")
write_table(shared, file.path(scratch, "y.tsv"))
bad_cfg <- cfg; bad_cfg$trait2$build <- "GRCh37"; run(bad_cfg, "build")
bad_cfg <- cfg; bad_cfg$trait2$sdY <- NULL; run(bad_cfg, "sdY")
# Palindromic variants and missing variants have explicit audit entries.
pal_x <- x; pal_y <- shared
pal_x$other_allele[1] <- "T"; pal_y$other_allele[1] <- "T"
write_table(pal_x, file.path(scratch, "x.tsv")); write_table(pal_y[-2, ], file.path(scratch, "y.tsv"))
pal_result <- run(); audit <- read.delim(file.path(pal_result$out, "harmonization.tsv"))
stopifnot(pal_result$status$qc$retained == m - 2,
          all(c("drop_palindromic", "trait1_only") %in% audit$action))
write_table(x, file.path(scratch, "x.tsv")); write_table(shared, file.path(scratch, "y.tsv"))
original <- readLines(file.path(a$out, "run.json"))
stopifnot(inherits(tryCatch(run_coloc(file.path(scratch, "cfg1.json"), a$out), error = identity), "error"),
          identical(original, readLines(file.path(a$out, "run.json"))))

# LD representation, ancestry, allele orientation, and native multi-signal inference.
ld <- list(matrix = "r.tsv", variants = "v.tsv", build = "GRCh38", ancestry = "EUR",
           source = "synthetic AR1 signed-r", measure = "signed_r")
scfg <- cfg; scfg$method <- "susie"; scfg$L <- 4
scfg$trait1$ld <- ld; scfg$trait2$ld <- ld
base <- run(scfg); stopifnot(base$status$status == "complete", get_pp(base)$PP.H4.abf > 0.95)
# Swapping a subset of trait2 alleles/betas and permuting input rows must preserve results.
swapped <- shared; idx <- seq(1, m, by = 3)
swapped$effect_allele[idx] <- "C"; swapped$other_allele[idx] <- "A"
swapped$beta[idx] <- -swapped$beta[idx]
write_table(swapped[sample(m), ], file.path(scratch, "y.tsv"))
sw <- run(scfg); stopifnot(max(abs(unlist(get_pp(base)[pp]) - unlist(get_pp(sw)[pp]))) < 1e-6)
write_table(shared, file.path(scratch, "y.tsv"))
# Reverse counted alleles at some reference SNPs, transform R on both axes and reorder.
v2 <- v; v2$counted_allele[idx] <- "C"; v2$other_allele[idx] <- "A"
sign <- rep(1, m); sign[idx] <- -1
perm <- rev(seq_len(m)); r2 <- (R * outer(sign, sign))[perm, perm]
write_table(v2[perm, ], file.path(scratch, "v2.tsv"))
write.table(r2, file.path(scratch, "r2.tsv"), row.names = FALSE, col.names = FALSE, quote = FALSE)
lcfg <- scfg; lcfg$trait2$ld$matrix <- "r2.tsv"; lcfg$trait2$ld$variants <- "v2.tsv"
aligned <- run(lcfg)
stopifnot(max(abs(unlist(get_pp(base)[pp]) - unlist(get_pp(aligned)[pp]))) < 1e-6)
bad_cfg <- scfg; bad_cfg$trait1$ld$measure <- "r2"; run(bad_cfg, "signed_r")
bad_cfg <- scfg; bad_cfg$trait1$ld$ancestry <- "AFR"; run(bad_cfg, "ancestry")
broken <- R; broken[1, 2] <- 0.9
write.table(broken, file.path(scratch, "broken.tsv"), row.names = FALSE, col.names = FALSE)
bad_cfg <- scfg; bad_cfg$trait1$ld$matrix <- "broken.tsv"; run(bad_cfg, "symmetric")
# A stronger two-signal GWAS against a one-signal QTL must expose both H3 and H4 pairs.
multi <- sim(c(40, 120), c(14, 12)); write_table(multi, file.path(scratch, "x.tsv"))
multi_result <- run(scfg); multi_pp <- get_pp(multi_result)
stopifnot(nrow(multi_pp) >= 2, max(multi_pp$PP.H3.abf) > 0.9, max(multi_pp$PP.H4.abf) > 0.9)
# A strong, unlabelled allele reversal is caught by diagnostics rather than served as a posterior.
flipped <- shared; flipped$beta[40] <- -flipped$beta[40]
write_table(x, file.path(scratch, "x.tsv")); write_table(flipped, file.path(scratch, "y.tsv"))
flagged <- run(scfg, "inconsistency"); stopifnot(flagged$status$status == "review_required")
# With zero association neither trait has a credible set: unresolved, never distinct-causal.
weak <- shared; weak$beta <- 1e-8 * sin(seq_len(m))
write_table(weak, file.path(scratch, "x.tsv")); write_table(weak, file.path(scratch, "y.tsv"))
unresolved <- run(scfg)
stopifnot(unresolved$status$status == "unresolved", !file.exists(file.path(unresolved$out, "summary.tsv")))
unlink(scratch, recursive = TRUE)
cat("PASS: shared/distinct/multiple signals, native posterior parity, sensitivity, allele/LD invariance, invalid inputs, diagnostic review, unresolved and stale-output protection\n")
