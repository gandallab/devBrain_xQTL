#!/usr/bin/env Rscript
# Hub-authored MIT. Two-trait, one-region coloc; no download or package installation.
# Usage: Rscript run_coloc.R --config config.json --out new_run_directory
runner_file <- if (sys.nframe() > 0L) sys.frame(1)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])

`%or%` <- function(x, y) if (is.null(x)) y else x
need <- function(ok, message) if (!isTRUE(ok)) stop(message, call. = FALSE)
number <- function(x, name, low = 0, high = Inf) {
  need(is.numeric(x) && length(x) == 1L && is.finite(x) && x > low && x <= high,
       paste("Invalid", name)); x
}
required <- function(x, fields, label) {
  need(all(fields %in% names(x)), paste(label, "requires", paste(fields, collapse = ", ")))
}
read_table <- function(path) {
  d <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character", na.strings = c("NA", ""))
  need(!anyDuplicated(names(d)), "Duplicate column names are ambiguous")
  d
}
write_table <- function(x, path) write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
scalar_text <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
valid_alleles <- function(a, b) {
  all(!is.na(a) & !is.na(b) & grepl("^[ACGT]+$", a) & grepl("^[ACGT]+$", b) & a != b)
}
palindrome <- function(a, b) paste0(a, b) %in% c("AT", "TA", "CG", "GC")
check_variant_keys <- function(d, a1, a2, label) {
  # IDs may be aliases; sorted alleles also catch effect/other swaps.
  key <- paste(d$chr, d$position, pmin(d[[a1]], d[[a2]]), pmax(d[[a1]], d[[a2]]), sep = ":")
  need(!anyDuplicated(key), paste(label, "has duplicate normalized variants under different IDs"))
}

run_coloc <- function(config_path, out) {
  need(requireNamespace("jsonlite", quietly = TRUE), "Install jsonlite before running")
  need(requireNamespace("coloc", quietly = TRUE), "Install coloc before running")
  need(!dir.exists(out) || length(list.files(out, all.files = TRUE, no.. = TRUE)) == 0L,
       "Output directory must be new or empty; use a new run directory")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  record <- list(status = "failed", started_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
                 implementation = list(path = normalizePath(runner_file, mustWork = TRUE),
                                       md5 = unname(tools::md5sum(runner_file))),
                 inputs = list(), warnings = character(), packages = list(
                   coloc = as.character(utils::packageVersion("coloc")),
                   R = R.version.string))
  save_record <- function() jsonlite::write_json(record, file.path(out, "run.json"),
                                                 auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA)
  tryCatch(withCallingHandlers({
    config_path <- normalizePath(config_path, mustWork = TRUE)
    record$inputs$config <- list(path = config_path, md5 = unname(tools::md5sum(config_path)))
    cfg <- jsonlite::read_json(config_path, simplifyVector = TRUE)
    required(cfg, c("method", "build", "region", "trait1", "trait2"), "Config")
    need(cfg$method %in% c("abf", "susie"), "method must be abf or susie")
    need(cfg$build %in% c("GRCh37", "GRCh38"), "Declare build GRCh37 or GRCh38")
    required(cfg$region, c("chr", "start", "end"), "region")
    number(cfg$region$start, "region start"); number(cfg$region$end, "region end")
    need(cfg$region$start <= cfg$region$end && scalar_text(cfg$region$chr), "Invalid region")
    p1 <- number(cfg$p1 %or% 1e-4, "p1", high = 1)
    p2 <- number(cfg$p2 %or% 1e-4, "p2", high = 1)
    p12 <- number(cfg$p12 %or% 5e-6, "p12", high = min(p1, p2))
    threshold <- number(cfg$h4_threshold %or% 0.8, "h4_threshold", high = 1)
    grid <- sort(unique(c(cfg$p12_grid %or% c(1e-7, 5e-7, 1e-6, 5e-6, 1e-5), p12)))
    need(is.numeric(grid) && all(is.finite(grid) & grid > 0 & grid <= min(p1, p2)), "Invalid p12_grid")
    min_snps <- number(cfg$min_snps %or% 20, "min_snps", low = 1)
    min_overlap <- number(cfg$min_overlap %or% 0.8, "min_overlap", high = 1)
    min_association_coverage <- number(cfg$min_association_coverage %or% 0.95,
                                       "min_association_coverage", high = 1)
    # Opt-in: apply the variant-overlap minimum only to the listed traits (default both). A caller that passes a
    # trait's full regional table (e.g. every tested QTL variant, including ones absent from the other trait) can
    # exempt that trait from the count-based overlap check; its lead + ABF-mass gate still decides coverage.
    overlap_traits <- cfg$min_overlap_traits %or% c("trait1", "trait2")
    need(is.character(overlap_traits) && length(overlap_traits) >= 1L && !anyDuplicated(overlap_traits) &&
           all(overlap_traits %in% c("trait1", "trait2")), "min_overlap_traits must name trait1 and/or trait2")
    record$config <- cfg
    record$parameters <- list(p1 = p1, p2 = p2, p12 = p12, p12_grid = grid,
                              h4_threshold = threshold, min_snps = min_snps, min_overlap = min_overlap,
                              min_overlap_traits = overlap_traits,
                              min_association_coverage = min_association_coverage)
    input_path <- function(path, label) {
      need(scalar_text(path), paste("Missing input path:", label))
      if (!grepl("^(/|[A-Za-z]:)", path)) path <- file.path(dirname(config_path), path)
      path <- normalizePath(path, mustWork = TRUE)
      record$inputs[[label]] <<- list(path = path, md5 = unname(tools::md5sum(path)))
      path
    }
    load_trait <- function(spec, label) {
      required(spec, c("file", "type", "build", "ancestry", "N", "source"), label)
      need(identical(spec$build, cfg$build), paste(label, "genome build mismatch"))
      need(scalar_text(spec$ancestry) && scalar_text(spec$source), paste(label, "needs ancestry and source"))
      need(spec$type %in% c("cc", "quant"), "trait type must be cc or quant")
      number(spec$N, paste(label, "N"), low = 1)
      if (spec$type == "quant" && !is.null(spec$sdY)) number(spec$sdY, "sdY")
      if (spec$type == "cc" && !is.null(spec$s)) number(spec$s, "case fraction", high = 1 - 1e-12)
      d <- read_table(input_path(spec$file, label))
      required(d, c("snp", "chr", "position", "effect_allele", "other_allele", "beta", "se"), label)
      need(nrow(d) > 0 && all(!is.na(d$snp) & nzchar(d$snp)) && !anyDuplicated(d$snp),
           paste(label, "has empty or duplicate SNP IDs"))
      for (col in c("position", "beta", "se")) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
      need(all(is.finite(d$position) & d$position > 0 & d$position == floor(d$position)), "Invalid positions")
      d$chr <- sub("^chr", "", d$chr)
      region <- !is.na(d$chr) & d$chr == sub("^chr", "", cfg$region$chr) &
        d$position >= cfg$region$start & d$position <= cfg$region$end
      n_input <- nrow(d); d <- d[region, , drop = FALSE]
      need(nrow(d) > 0, paste(label, "has no variants in requested region"))
      d$effect_allele <- toupper(d$effect_allele); d$other_allele <- toupper(d$other_allele)
      need(valid_alleles(d$effect_allele, d$other_allele), paste(label, "invalid alleles; normalize variants first"))
      check_variant_keys(d, "effect_allele", "other_allele", label)
      need(all(is.finite(d$beta) & is.finite(d$se) & d$se > 0 &
               is.finite(d$se^2) & d$se^2 > 0 & is.finite((d$beta / d$se)^2)),
           paste(label, "requires finite beta and positive finite SE"))
      if ("maf" %in% names(d)) {
        d$maf <- suppressWarnings(as.numeric(d$maf))
        need(all(is.finite(d$maf) & d$maf > 0 & d$maf <= 0.5), "MAF must be in (0,0.5]")
      }
      need(spec$type != "quant" || !is.null(spec$sdY) || "maf" %in% names(d),
           "Quantitative traits require measured sdY (1 only if standardized), or MAF to estimate it")
      canonical <- c("snp", "chr", "position", "effect_allele", "other_allele", "beta", "se", "maf")
      omitted <- setdiff(names(d), canonical)
      d <- d[intersect(canonical, names(d))]
      list(data = d, input = n_input, region = nrow(d), omitted_columns = omitted)
    }
    a <- load_trait(cfg$trait1, "trait1"); b <- load_trait(cfg$trait2, "trait2")
    common <- intersect(a$data$snp, b$data$snp)
    x <- a$data[match(common, a$data$snp), , drop = FALSE]
    y <- b$data[match(common, b$data$snp), , drop = FALSE]
    need(all(x$chr == y$chr & x$position == y$position), "Same SNP ID has conflicting coordinates")
    same <- x$effect_allele == y$effect_allele & x$other_allele == y$other_allele
    swap <- x$effect_allele == y$other_allele & x$other_allele == y$effect_allele
    ambiguous <- palindrome(x$effect_allele, x$other_allele)
    # Opt-in: palindromic SNPs whose strand the caller has verified on BOTH traits (e.g. reference-FASTA
    # alleles plus an allele-frequency check against the LD panel) may be kept. Default: drop all.
    verified <- rep(FALSE, length(common))
    if (!is.null(cfg$verified_palindromes)) {
      vp_path <- input_path(cfg$verified_palindromes, "verified_palindromes")
      record$inputs$verified_palindromes <- list(path = vp_path, md5 = unname(tools::md5sum(vp_path)))
      verified <- ambiguous & common %in% readLines(vp_path)
      ambiguous <- ambiguous & !verified
    }
    keep <- (same | swap) & !ambiguous
    audit <- data.frame(snp = common, action = ifelse(ambiguous, "drop_palindromic",
      ifelse(same, ifelse(verified, "keep_verified_palindrome", "keep"),
      ifelse(swap, ifelse(verified, "flip_trait2_verified_palindrome", "flip_trait2"), "drop_allele_mismatch"))))
    for (id in setdiff(a$data$snp, common)) audit <- rbind(audit, data.frame(snp = id, action = "trait1_only"))
    for (id in setdiff(b$data$snp, common)) audit <- rbind(audit, data.frame(snp = id, action = "trait2_only"))
    y$beta[swap] <- -y$beta[swap]
    y$effect_allele <- x$effect_allele; y$other_allele <- x$other_allele
    x <- x[keep, , drop = FALSE]; y <- y[keep, , drop = FALSE]
    write_table(audit, file.path(out, "harmonization.tsv"))
    record$qc <- list(trait1 = a[c("input", "region", "omitted_columns")],
                      trait2 = b[c("input", "region", "omitted_columns")],
                      shared_before_alleles = length(common), retained = nrow(x),
                      verified_palindromes_kept = sum(verified & (same | swap)))
    dataset <- function(d, spec) {
      ans <- list(snp = d$snp, position = d$position, beta = d$beta, varbeta = d$se^2,
                  type = spec$type, N = spec$N)
      if (spec$type == "quant" && !is.null(spec$sdY)) ans$sdY <- spec$sdY
      if (spec$type == "cc" && !is.null(spec$s)) ans$s <- spec$s
      if ("maf" %in% names(d)) ans$MAF <- d$maf
      ans
    }
    association_profile <- function(d, spec) {
      # Relative ABFs conditional on association, not evidence that association exists.
      fm <- coloc::finemap.abf(dataset(d, spec), p1 = min(1e-4, 0.5 / nrow(d)))
      labf_col <- grep("^lABF", names(fm), value = TRUE)
      need(length(labf_col) == 1L, "Unrecognized finemap.abf output")
      labf <- fm[[labf_col]][match(d$snp, fm$snp)]
      need(all(is.finite(labf)), "Invalid association coverage evidence")
      weight <- exp(labf - max(labf)); weight <- weight / sum(weight)
      z <- abs(d$beta / d$se)
      data.frame(snp = d$snp, weight = weight, lead = z >= max(z) - 1e-10)
    }
    profiles <- list(trait1 = association_profile(a$data, cfg$trait1),
                     trait2 = association_profile(b$data, cfg$trait2))
    # Opt-in per-trait proxy gate (association_gate$<trait>): pass if the lead is retained OR a retained SNP has
    # r2 >= min_proxy_r2 with it. r2 to the lead comes from a caller file (snp, r2) computed from that trait's LD panel;
    # the file must contain the runner's own lead with r2 = 1. Traits without the key keep the lead + ABF-mass gate.
    proxy_r2 <- list()
    for (label in intersect(names(cfg$association_gate %or% list()), names(profiles))) {
      g <- cfg$association_gate[[label]]
      required(g, c("proxy_r2_file", "min_proxy_r2"), paste0("association_gate$", label))
      number(g$min_proxy_r2, "min_proxy_r2", high = 1)
      pf <- input_path(g$proxy_r2_file, paste0(label, "_proxy_r2"))
      record$inputs[[paste0(label, "_proxy_r2")]] <- list(path = pf, md5 = unname(tools::md5sum(pf)))
      pr <- read.delim(pf, colClasses = c(snp = "character", r2 = "numeric"))
      need(all(c("snp", "r2") %in% names(pr)) && !anyDuplicated(pr$snp) && all(is.finite(pr$r2) & pr$r2 >= 0 & pr$r2 <= 1 + 1e-6),
           paste("Invalid proxy r2 file for", label))
      p <- profiles[[label]]
      need(any(pr$r2[match(p$snp[p$lead], pr$snp)] >= 0.999, na.rm = TRUE),
           paste("Proxy r2 file for", label, "is not computed against this trait's lead variant"))
      proxy_r2[[label]] <- pr
    }
    check_overlap <- function() {
      record$qc$retained <<- nrow(x)
      record$qc$fraction_trait1 <<- nrow(x) / a$region
      record$qc$fraction_trait2 <<- nrow(x) / b$region
      need(nrow(x) >= min_snps, "Too few shared variants after QC")
      overlap <- c(trait1 = record$qc$fraction_trait1, trait2 = record$qc$fraction_trait2)[overlap_traits]
      need(min(overlap) >= min_overlap,
           "Insufficient regional variant overlap; inspect missing variants before changing min_overlap")
      need(nrow(x) * max(p1, p2) < 1, "Region too large for configured per-SNP priors")
      coverage <- lapply(names(profiles), function(label) {
        p <- profiles[[label]]
        cv <- list(lead_snps = p$snp[p$lead], lead_retained = any(p$lead & p$snp %in% x$snp),
                   abf_mass_retained = sum(p$weight[p$snp %in% x$snp]), gate = "lead_and_abf_mass")
        if (!is.null(proxy_r2[[label]])) {
          r2 <- proxy_r2[[label]]$r2[match(x$snp, proxy_r2[[label]]$snp)]
          need(!anyNA(r2), paste("Proxy r2 file for", label, "lacks retained variants"))
          k <- which.max(r2)
          cv$gate <- "lead_or_proxy"; cv$best_retained_proxy <- x$snp[k]; cv$best_retained_proxy_r2 <- r2[k]
          cv$pass <- cv$lead_retained || r2[k] >= cfg$association_gate[[label]]$min_proxy_r2
        } else cv$pass <- cv$lead_retained && cv$abf_mass_retained + 1e-12 >= min_association_coverage
        cv
      })
      names(coverage) <- names(profiles)
      record$qc$association <<- coverage
      coverage_table <- do.call(rbind, lapply(names(profiles), function(label) {
        p <- profiles[[label]]; p$trait <- label; p$retained <- p$snp %in% x$snp; p
      }))
      write_table(coverage_table, file.path(out, "association_coverage.tsv"))
      if (!all(vapply(coverage, function(cv) isTRUE(cv$pass), logical(1)))) {
        record$status <<- "review_required"
        stop("Association coverage requires review: lost lead variant or regional ABF evidence; no colocalization posterior computed",
             call. = FALSE)
      }
    }
    check_overlap()
    fits <- NULL
    if (cfg$method == "susie") {
      need(requireNamespace("susieR", quietly = TRUE), "Install susieR before running")
      record$packages$susieR <- as.character(utils::packageVersion("susieR"))
      load_ld <- function(spec, trait, label) {
        required(spec, c("matrix", "variants", "build", "ancestry", "source", "measure"), label)
        need(identical(spec$measure, "signed_r"), "LD measure must be signed_r, never r2")
        need(identical(spec$build, cfg$build), "LD genome build mismatch")
        need(identical(spec$ancestry, trait$ancestry), "LD ancestry mismatch")
        need(scalar_text(spec$source), "LD source is required")
        v <- read_table(input_path(spec$variants, paste0(label, "_variants")))
        required(v, c("snp", "chr", "position", "counted_allele", "other_allele"), label)
        need(nrow(v) > 0 && all(!is.na(v$snp) & nzchar(v$snp)) && !anyDuplicated(v$snp), "Invalid LD SNP IDs")
        v$counted_allele <- toupper(v$counted_allele); v$other_allele <- toupper(v$other_allele)
        need(valid_alleles(v$counted_allele, v$other_allele), "Invalid LD alleles")
        v$position <- suppressWarnings(as.numeric(v$position)); v$chr <- sub("^chr", "", v$chr)
        need(all(!is.na(v$chr) & nzchar(v$chr) & is.finite(v$position) &
                   v$position > 0 & v$position == floor(v$position)), "Invalid LD coordinates")
        check_variant_keys(v, "counted_allele", "other_allele", label)
        need(nrow(v) <= 10000L, "LD input exceeds the runner's 10000-variant regional limit")
        r <- as.matrix(read.table(input_path(spec$matrix, paste0(label, "_matrix")), header = FALSE))
        need(is.numeric(r) && identical(dim(r), c(nrow(v), nrow(v))) && all(is.finite(r)), "Invalid LD matrix dimensions or values")
        need(max(abs(r - t(r))) < 1e-6 && max(abs(diag(r) - 1)) < 1e-6 && max(abs(r)) <= 1 + 1e-6,
             "LD must be symmetric correlation r with unit diagonal")
        need(min(eigen(r, symmetric = TRUE, only.values = TRUE)$values) >= -1e-6, "LD is not positive semidefinite")
        list(r = (r + t(r)) / 2, v = v)
      }
      ld1 <- load_ld(cfg$trait1$ld, cfg$trait1, "ld1")
      ld2 <- load_ld(cfg$trait2$ld, cfg$trait2, "ld2")
      in_ld <- x$snp %in% ld1$v$snp & x$snp %in% ld2$v$snp
      audit <- rbind(audit, data.frame(snp = x$snp[!in_ld], action = rep("drop_missing_LD", sum(!in_ld))))
      write_table(audit, file.path(out, "harmonization.tsv"))
      x <- x[in_ld, , drop = FALSE]; y <- y[in_ld, , drop = FALSE]
      check_overlap()
      orient <- function(ld) {
        idx <- match(x$snp, ld$v$snp); v <- ld$v[idx, , drop = FALSE]
        need(all(!is.na(v$position) & !is.na(v$chr) & v$chr == x$chr & v$position == x$position), "LD coordinates mismatch")
        same <- v$counted_allele == x$effect_allele & v$other_allele == x$other_allele
        swap <- v$counted_allele == x$other_allele & v$other_allele == x$effect_allele
        need(all(same | swap), "LD allele mismatch; normalize to the panel first")
        sign <- ifelse(same, 1, -1)
        r <- ld$r[idx, idx, drop = FALSE] * outer(sign, sign)
        dimnames(r) <- list(x$snp, x$snp); r
      }
      d1 <- dataset(x, cfg$trait1); d2 <- dataset(y, cfg$trait2)
      d1$LD <- orient(ld1); d2$LD <- orient(ld2)
      diagnostic <- function(d) {
        z <- d$beta / sqrt(d$varbeta)
        s <- susieR::estimate_s_rss(z, d$LD, n = d$N)
        kr <- susieR::kriging_rss(z, d$LD, n = d$N)$conditional_dist
        required(kr, c("logLR", "z"), "kriging output")
        list(estimated_s = s, suspect_snps = d$snp[which(kr$logLR > 2 & abs(kr$z) > 2)])
      }
      record$qc$ld1 <- diagnostic(d1); record$qc$ld2 <- diagnostic(d2)
      limit <- number(cfg$max_s %or% 0.05, "max_s", high = 1)
      record$parameters$max_s <- limit
      for (diag in record$qc[c("ld1", "ld2")]) {
        need(length(diag$estimated_s) == 1 && is.finite(diag$estimated_s), "LD diagnostic failed")
        if (diag$estimated_s > limit || length(diag$suspect_snps)) {
          record$status <- "review_required"
          stop("LD/z inconsistency requires review; no colocalization posterior computed", call. = FALSE)
        }
      }
      L <- number(cfg$L %or% 10, "L"); need(L == floor(L), "L must be integer")
      record$parameters$L <- L
      record$parameters$estimate_residual_variance <- FALSE
      fit <- function(d) coloc::runsusie(d, L = L, maxit = 1000, repeat_until_convergence = FALSE,
                                         estimate_residual_variance = FALSE)
      fits <- list(trait1 = fit(d1), trait2 = fit(d2))
      need(all(vapply(fits, function(f) isTRUE(f$converged), logical(1))), "SuSiE did not converge")
      saveRDS(fits, file.path(out, "susie_fits.rds"))
      record$qc$credible_sets <- vapply(fits, function(f) length(f$sets$cs), integer(1))
      compute <- function(p) coloc::coloc.susie(fits$trait1, fits$trait2, p1 = p1, p2 = p2, p12 = p)
    } else {
      d1 <- dataset(x, cfg$trait1); d2 <- dataset(y, cfg$trait2)
      compute <- function(p) coloc::coloc.abf(d1, d2, p1 = p1, p2 = p2, p12 = p)
    }
    write_table(audit, file.path(out, "harmonization.tsv"))
    export_aligned <- function(d, name) {
      d$z <- d$beta / d$se
      write_table(d, file.path(out, name))
    }
    export_aligned(x, "trait1_aligned.tsv"); export_aligned(y, "trait2_aligned.tsv")
    result <- compute(p12)
    saveRDS(result, file.path(out, "coloc_result.rds"))
    get_summary <- function(res) {
      if (is.null(res$summary)) return(data.frame())
      if (is.null(dim(res$summary))) as.data.frame(as.list(res$summary)) else as.data.frame(res$summary)
    }
    summ <- get_summary(result)
    ppcols <- paste0("PP.H", 0:4, ".abf")
    if (!nrow(summ) || !all(ppcols %in% names(summ))) {
      record$status <- "unresolved"
      record$reason <- "No comparable credible-set pairs; this is not evidence for distinct causal variants"
    } else {
      need(all(is.finite(as.matrix(summ[ppcols]))) && max(abs(rowSums(summ[ppcols]) - 1)) < 1e-6,
           "Invalid posterior output")
      summ$h4_pass <- summ$PP.H4.abf >= threshold
      summ$interpretation <- ifelse(summ$h4_pass, "supports_shared_signal",
        ifelse(summ$PP.H3.abf >= threshold, "supports_distinct_signals", "inconclusive"))
      write_table(summ, file.path(out, "summary.tsv"))
      sensitivity <- do.call(rbind, lapply(grid, function(p) {
        s <- get_summary(compute(p)); s$p12 <- p; s$h4_pass <- s$PP.H4.abf >= threshold; s
      }))
      write_table(sensitivity, file.path(out, "sensitivity.tsv"))
      record$status <- "complete"
      record$reason <- "Computationally complete; scientific interpretation requires assumptions and QC review"
    }
    record$qc$retained <- nrow(x)
    record$finished_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
    save_record()
    invisible(record)
  }, warning = function(w) {
    record$warnings <<- unique(c(record$warnings, conditionMessage(w)))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    record$reason <<- conditionMessage(e)
    record$finished_utc <<- format(Sys.time(), tz = "UTC", usetz = TRUE)
    save_record(); stop(e)
  })
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  need(length(args) == 4L && identical(args[c(1, 3)], c("--config", "--out")),
       "Usage: Rscript run_coloc.R --config config.json --out NEW_DIRECTORY")
  run_coloc(args[2], args[4])
}
