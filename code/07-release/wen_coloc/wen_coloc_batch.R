#!/usr/bin/env Rscript
# wen_coloc_batch.R - run every pair of one locus through the pinned hub colocalization runner (see hub_colocalization/PATCHES.md).
# The runner is sourced into its own environment; read.table() and eigen() are memoised there so an LD matrix
# that several pairs share is read and checked once. Every runner gate still runs for every pair.
`%||%` <- function(a, b) if (is.null(a)) b else a
args <- commandArgs(trailingOnly = TRUE); runner <- args[1]; pairs <- read.delim(args[2], stringsAsFactors = FALSE); out <- args[3]
E <- new.env(); source(runner, local = E)
.rt <- list(); .eg <- list()   # LRU caches: 2 LD matrices (GWAS + current panel), 4 eigendecompositions
E$read.table <- function(file, ...) { fi <- file.info(file)
  key <- paste(normalizePath(file), fi$size, fi$mtime, paste(deparse(list(...)), collapse = ""))   # call arguments are part of the key
  if (!is.null(.rt[[key]])) { x <- .rt[[key]]; .rt[[key]] <<- NULL; .rt[[key]] <<- x; return(x) }
  x <- utils::read.table(file, ...); if (length(.rt) >= 2) .rt[[1]] <<- NULL; .rt[[key]] <<- x; x }
E$eigen <- function(x, ...) { for (e in .eg) if (identical(e$x, x)) return(e$v)
  v <- base::eigen(x, ...); if (length(.eg) >= 4) .eg <<- .eg[-1]; .eg[[length(.eg) + 1]] <<- list(x = x, v = v); v }
# credible_sets is written by the runner as an unnamed JSON array [trait1, trait2]
ncs <- function(rec, k) { x <- unlist(rec$qc$credible_sets); if (length(x) >= k) as.integer(x[[k]]) else NA_integer_ }
rows <- list()
for (i in seq_len(nrow(pairs))) {
  p <- pairs[i, ]; t0 <- Sys.time()
  res <- tryCatch(E$run_coloc(p$config, p$out), error = function(e) NULL)
  rec <- tryCatch(jsonlite::read_json(file.path(p$out, "run.json")), error = function(e) list(status = "failed", reason = "no run.json"))
  base <- data.frame(pair = p$pair, status = rec$status %||% "failed", reason = rec$reason %||% NA_character_,
                     retained = rec$qc$retained %||% NA,
                     fraction_gwas = rec$qc$fraction_trait1 %||% NA, fraction_qtl = rec$qc$fraction_trait2 %||% NA,
                     s_gwas = rec$qc$ld1$estimated_s %||% NA, s_qtl = rec$qc$ld2$estimated_s %||% NA,
                     n_cs_gwas = ncs(rec, 1), n_cs_qtl = ncs(rec, 2),
                     gwas_lead_retained = rec$qc$association$trait1$lead_retained %||% NA,
                     qtl_lead_retained = rec$qc$association$trait2$lead_retained %||% NA,
                     gwas_gate = rec$qc$association$trait1$gate %||% NA,
                     gwas_best_proxy = rec$qc$association$trait1$best_retained_proxy %||% NA,
                     gwas_best_proxy_r2 = rec$qc$association$trait1$best_retained_proxy_r2 %||% NA,
                     gwas_abf_mass_retained = rec$qc$association$trait1$abf_mass_retained %||% NA,
                     qtl_abf_mass_retained = rec$qc$association$trait2$abf_mass_retained %||% NA,
                     qtl_gate = rec$qc$association$trait2$gate %||% NA,
                     qtl_best_proxy = rec$qc$association$trait2$best_retained_proxy %||% NA,
                     qtl_best_proxy_r2 = rec$qc$association$trait2$best_retained_proxy_r2 %||% NA,
                     verified_palindromes_kept = rec$qc$verified_palindromes_kept %||% NA,
                     seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), stringsAsFactors = FALSE)
  sf <- file.path(p$out, "summary.tsv")
  if (file.exists(sf)) {
    s <- read.delim(sf, stringsAsFactors = FALSE); keep <- intersect(c("nsnps","hit1","hit2","idx1","idx2",paste0("PP.H",0:4,".abf")), names(s))
    s <- s[keep]; sens <- read.delim(file.path(p$out, "sensitivity.tsv"), stringsAsFactors = FALSE)
    # same credible-set pair (idx1, idx2 when present; hit SNPs otherwise), passing at the run's own h4_threshold (runner's h4_pass)
    same_pair <- function(k) { m <- sens$hit1 == s$hit1[k] & sens$hit2 == s$hit2[k]
      if (all(c("idx1", "idx2") %in% names(s)) && all(c("idx1", "idx2") %in% names(sens))) m <- m & sens$idx1 == s$idx1[k] & sens$idx2 == s$idx2[k]
      m }
    s$p12_pass_range <- vapply(seq_len(nrow(s)), function(k) {
      ss <- sens[same_pair(k) & as.logical(sens$h4_pass), ]
      if (nrow(ss)) paste(signif(range(ss$p12), 2), collapse = "-") else "none" }, character(1))
    rows[[i]] <- cbind(base[rep(1, nrow(s)), ], s, row.names = NULL)
  } else rows[[i]] <- base
  cat(sprintf("[%d/%d] %s %s %.1fs\n", i, nrow(pairs), p$pair, base$status, base$seconds))
  h4max <- if (file.exists(sf)) max(c(0, s$PP.H4.abf), na.rm = TRUE) else 0
  if (h4max < 0.5) unlink(file.path(p$out, c("susie_fits.rds", "coloc_result.rds")))   # keep native objects only for supported pairs
}
all <- do.call(rbind, lapply(rows, function(x) { for (n in setdiff(unique(unlist(lapply(rows, names))), names(x))) x[[n]] <- NA; x }))
write.table(all, out, sep = "\t", row.names = FALSE, quote = FALSE)
