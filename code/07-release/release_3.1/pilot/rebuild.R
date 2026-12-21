# Restored unsuffixed/suffixed identities come from the original LeafCutter order.
library(data.table)
setDTthreads(1)
library(sva)
Sys.umask("0077")
w <- Sys.getenv("W")
stopifnot(nzchar(w), !any(file.exists(c("replay.tsv", "corrected.rds", "excluded.rds"))))
p <- file.path(w, "sqtl_new/cluster/leafcutter_perind.counts.nochr.gz.qqnorm_all")
meta <- fread(file.path(w,"eqtl_new/metadata_654.tsv"))
keys <- sub("[.]STARAligned.*$", "", strsplit(readLines(gzfile(paste0(p,".gz")),1),"\t")[[1]][-(1:4)])
f <- paste0(p,"_fixSubj.tsv")
old <- strsplit(readLines(f,1),"\t")[[1]]
# The public copy infers the two labels from the controlled headers.
source("library_order.R")
pair <- swapped_libraries(keys, old, meta$Subject, meta$study)
# Require exact identity of ALL data rows (including IDs) to the original normalized matrix.
same <- system("bash check_rows.sh")
stopifnot(same==0)
read_matrix <- function(path) {
    a <- fread(path,skip=1,header=FALSE,sep="\t")
    ids <- a[[1]]
    a[[1]] <- NULL
    x <- as.matrix(a)
    stopifnot(!anyDuplicated(ids), ncol(x)==654, all(is.finite(x)))
    rownames(x) <- ids
    x
}
x <- read_matrix(f)
cat("features",nrow(x),"\n")
pic <- read.table(file.path(w,"picard/picard_QC_compiled.tsv"),header=TRUE)
rownames(pic) <- sub(" .*","",rownames(pic))
for (id in pair) {
    study <- meta$study[match(id, meta$Subject)]
    old_key <- paste0(sub("[.]1$", "", id), ".", study)
    stopifnot(sum(rownames(pic) == old_key) == 1L)
    rownames(pic)[rownames(pic) == old_key] <- id
}
stopifnot(!anyDuplicated(rownames(pic)), all(keys %in% rownames(pic)))
# HCP alternating ridge updates as in cov.R. After initialization B=D Y.
# Evaluate the same objective via K=Y Y' to avoid storing all feature loadings.
hcp <- function(X,k=40) {
    F <- pic[colnames(X),]
    F <- scale(Filter(var,F))
    Y <- scale(t(X))
    stopifnot(all(is.finite(F)),all(is.finite(Y)))
    set.seed(123)
    B <- matrix(runif(k*ncol(Y)), k)
    K <- tcrossprod(Y)
    YB <- tcrossprod(Y,B)
    BB <- tcrossprod(B)
    rm(B,Y)
    zz <- matrix(0,ncol(X),k)
    u <- matrix(0,ncol(F),k)
    prev <- Inf
    for (i in 1:100) {
        obj <- sum(diag(K))-2*sum(zz*YB)+sum(crossprod(zz)*BB)+
          5*sum((zz-F%*%u)^2)+sum(diag(BB))+sum(u^2)
        zz <- (YB+5*F%*%u)%*%solve(BB+5*diag(k))
        D <- solve(crossprod(zz)+diag(k),t(zz))
        YB <- tcrossprod(K,D)
        BB <- D%*%YB
        u <- solve(5*crossprod(F)+diag(ncol(F)),5*crossprod(F,zz))
        if(abs(obj-prev)/obj<1e-6) break
        prev <- obj
    }
    cat("HCP iterations",i,"objective",obj,"\n")
    rownames(zz) <- colnames(X)
    colnames(zz) <- paste0("HCP",1:k)
    zz
}
run <- function(mode,labels,keep) {
    z <- x[,keep]
    colnames(z) <- labels[keep]
    batch <- meta$study[match(colnames(z),meta$Subject)]
    stopifnot(!anyNA(batch))
    adj <- ComBat(z,batch=batch,mod=NULL,par.prior=TRUE,prior.plots=FALSE)
    cat(mode,dim(adj),"\n")
    h <- hcp(adj)
    if(mode=="replay"){
        original <- read_matrix(paste0(p,"_fixSubj_combat.tsv"))
        stopifnot(identical(rownames(original),rownames(adj)))
        err <- abs(original-adj)
        ref <- read.table(file.path(w,"sqtl_new/data/40hcp_cov.txt"),header=TRUE,
                         row.names=1, check.names=FALSE)
        target <- t(as.matrix(ref[colnames(h),rownames(h)]))
        storage.mode(target) <- "double"
        cat("max ComBat error",max(err),"max HCP error",max(abs(target-h)),"\n")
        fwrite(data.frame(features=nrow(adj),subjects=ncol(adj),max_combat=max(err),
                          max_hcp=max(abs(target-h)),min_correlation=min(diag(cor(target,h)))),
               "replay.tsv",sep="\t")
    } else {
        saveRDS(list(phenotype=adj,hcp=h),paste0(mode,".rds"),compress=FALSE)
    }

}
run("replay",old,rep(TRUE,654))
run("corrected",keys,rep(TRUE,654))
run("excluded",keys,!keys %in% pair)
