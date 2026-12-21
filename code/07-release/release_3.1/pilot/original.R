library(data.table)
setDTthreads(1)
x <- Sys.getenv("X")
replay <- fread(file.path(x, "replay.tsv"))
stopifnot(nrow(replay)==1, replay$features==273167, replay$subjects==654,
          replay$max_combat < 1e-10, replay$max_hcp < 1e-7)
base <- file.path(Sys.getenv("W"),"sqtl_new/cluster/leafcutter_perind.counts.nochr.gz.qqnorm_all")
f <- paste0(base,"_fixSubj_combat.tsv")
a <- fread(f, skip=1, header=FALSE, sep="\t")
ids <- a[[1]]
a[[1]] <- NULL
y <- as.matrix(a)
rm(a)
colnames(y) <- strsplit(readLines(f,1),"\t")[[1]]
rownames(y) <- ids
stopifnot(identical(dim(y),c(273167L,654L)), !anyDuplicated(ids),all(is.finite(y)))
g <- gzfile(paste0(base, ".gz"))
key <- sub("[.]STAR.*","",strsplit(readLines(g,1),"\t")[[1]][-(1:4)])
close(g)
pair <- key[key!=colnames(y)]
stopifnot(length(pair)==2,identical(rev(pair),colnames(y)[key!=colnames(y)]))
saveRDS(y, "historical.rds", compress=FALSE)
for (mode in c("corrected","excluded")) {
    z <- readRDS(file.path(x,paste0(mode,".rds")))
    expected <- if (mode=="corrected") key else setdiff(key,pair)
    stopifnot(identical(colnames(z$phenotype), expected), identical(rownames(z$phenotype),ids),
              identical(rownames(z$hcp), expected), ncol(z$hcp)==40,
              all(is.finite(z$phenotype)), all(is.finite(z$hcp)))
    cat(mode,"validated",nrow(z$phenotype),ncol(z$phenotype),"\n")
    rm(z)
    gc()
}
saveRDS(pair,"pair.rds")
