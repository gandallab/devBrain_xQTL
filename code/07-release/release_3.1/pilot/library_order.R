# Only the two columns independently traced to the original library order
# may differ. Never infer an arbitrary permutation from a repeated base name.
swapped_libraries <- function(keys, old, subjects, studies) {
    stopifnot(length(keys) == 654L, length(old) == length(keys),
              length(subjects) == length(keys), length(studies) == length(keys),
              !anyNA(keys), !anyNA(old), !anyNA(subjects), !anyNA(studies),
              !anyDuplicated(keys), !anyDuplicated(old), !anyDuplicated(subjects),
              setequal(keys, subjects))
    changed <- which(keys != old)
    pair <- keys[changed]
    stopifnot(length(changed) == 2L, identical(old[changed], rev(pair)),
              length(unique(sub("[.]1$", "", pair))) == 1L,
              setequal(studies[match(pair, subjects)], c("hdbr", "walker")))
    pair
}
