# Export the reviewed, fully adjusted matrix once with the pilot's numeric format.
library(data.table)
setDTthreads(1)
f <- file.path(Sys.getenv("X"),"corrected.rds")
y <- readRDS(f)$phenotype
stopifnot(identical(dim(y),c(273167L,654L)),all(is.finite(y)),
          !anyDuplicated(rownames(y)),!anyDuplicated(colnames(y)))
check <- fread(file.path(Sys.getenv("D"),"00_restricted/sqtl_mixed/corrected.training_factors.tsv"),nrows=0,header=TRUE)
stopifnot(setequal(colnames(y),names(check)[-1]))
stopifnot(!file.exists("materials/corrected.tsv"))
fwrite(data.table(id=rownames(y),as.data.table(y)),"materials/corrected.tsv",sep="\t")
cat("Corrected matrix dimensions",dim(y),"\n")
