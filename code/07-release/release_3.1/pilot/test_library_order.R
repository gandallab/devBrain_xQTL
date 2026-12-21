# Run from the pilot directory with base R. All labels are artificial.
source("library_order.R")
keys <- c("library", paste0("control_", seq_len(652L)), "library.1")
studies <- c("hdbr", rep("control", 652L), "walker")
old <- keys
old[c(1, 654)] <- rev(keys[c(1, 654)])
stopifnot(identical(swapped_libraries(keys, old, rev(keys), rev(studies)),
                    c("library", "library.1")))
reject <- function(k = keys, o = old, s = studies) {
    inherits(try(swapped_libraries(k, o, k, s), silent = TRUE), "try-error")
}
stopifnot(reject(o = keys), reject(o = rev(keys)), reject(s = rep("hdbr", 654)),
          reject(o = replace(old, 2, old[1])),
          reject(k = replace(keys, 1, "other"), o = replace(old, 654, "other")))
cat("Synthetic library order checks passed.\n")
