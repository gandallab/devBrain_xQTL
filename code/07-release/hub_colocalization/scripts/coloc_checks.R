# Shared reporting/checks for the instructional SuSiE examples (MIT).
require_consistent_ld <- function(diagnostics, max_s = 0.05) {
  valid <- vapply(diagnostics, function(d) length(d$s) == 1L && is.finite(d$s), logical(1))
  if (!all(valid)) stop("LD diagnostic failed; analysis unresolved", call. = FALSE)
  review <- vapply(diagnostics, function(d) d$s > max_s || length(d$flagged) > 0L, logical(1))
  if (any(review)) {
    stop(structure(list(message = paste(
      "LD/z consistency requires review. Check alleles and the LD panel before inference.",
      "If unresolved, stop this analysis; ABF requires a separately justified single-causal model."),
      call = NULL), class = c("coloc_review_required", "error", "condition")))
  }
  invisible(TRUE)
}

report_susie_coloc <- function(result) {
  summary <- result$summary
  pp <- paste0("PP.H", 0:4, ".abf")
  if (is.null(summary) || !nrow(summary) || !all(pp %in% names(summary)) ||
      !all(is.finite(as.matrix(as.data.frame(summary)[pp])))) {
    cat("Unresolved: no comparable credible-set posterior; inspect power, coverage and fine-mapping.\n")
    return(invisible(list(status = "unresolved", summary = NULL)))
  }
  cat("Per-credible-set-pair colocalization posteriors:\n")
  print(summary)
  invisible(list(status = "complete", summary = summary))
}
