# Reconstruct the study-adjusted splicing phenotype and hidden covariates.
# The archived matrices precede subset selection. Fit factors on the historical
# training cohort of each panel and then apply its exact R3 analysis sample list.
library(data.table)
setDTthreads(1)
j <- Sys.getenv("J")
w <- Sys.getenv("W")
r <- Sys.getenv("R")
s <- Sys.getenv("S")
x <- Sys.getenv("X")
panel <- Sys.getenv("PANEL")
cfg <- fread(file.path(s,"src2020/fillin_recipe.tsv"))
rec <- cfg[paste(qtl,panel,sep="_")==Sys.getenv("PANEL")]
stopifnot(nrow(rec)==1)
k <- as.integer(rec$n_hcp)
pair <- readRDS(file.path(j,"preflight/pair.rds"))
meta <- fread(file.path(w,"eqtl_new/metadata_654.tsv"))
pic <- read.table(file.path(w,"picard/picard_QC_compiled.tsv"),header=TRUE)
nm <- sub(" .*","",rownames(pic))
for (id in pair) {
    study <- meta$study[match(id,meta$Subject)]
    prev <- paste0(sub("[.]1$","",id),".",study)
    stopifnot(sum(nm==prev)==1)
    nm[nm==prev] <- id
}
rownames(pic) <- nm
legacy <- read.table(rec$covariates,header=TRUE,row.names=1,check.names=FALSE,sep="\t")
training <- colnames(legacy)
cohort <- file.path(r,"00_restricted/panel_inputs",panel)
analysis <- readLines(file.path(cohort,"samples.txt"))
cv <- read.table(file.path(cohort,"covariates.tsv"),header=TRUE,row.names=1,check.names=FALSE,sep="\t")
hcpnames <- paste0("HCP",seq_len(k))
asnum <- function(z) {
    mat <- as.matrix(z)
    storage.mode(mat) <- "double"
    stopifnot(all(is.finite(mat)))
    mat
}
target <- t(asnum(legacy[hcpnames,,drop=FALSE]))
stopifnot(!anyDuplicated(training), !anyDuplicated(analysis), all(analysis %in% training),
          identical(colnames(cv),analysis), all(training %in% rownames(pic)),
          max(abs(target[analysis,]-t(asnum(cv[hcpnames,]))))<1e-6)
# The historical HCP objective uses a k-by-feature loading matrix.
# With the updates B = D Y, compute later iterations using K = Y Y'.
fit <- function(mat) {
    f <- scale(Filter(var,pic[colnames(mat),,drop=FALSE]))
    y <- scale(t(mat))
    stopifnot(all(is.finite(f)), all(is.finite(y)))
    set.seed(123)
    b <- matrix(runif(k*ncol(y)), k)
    gram <- tcrossprod(y)
    yb <- tcrossprod(y,b)
    bb <- tcrossprod(b)
    rm(b,y)
    z <- matrix(0,ncol(mat),k)
    u <- matrix(0,ncol(f),k)
    prev <- Inf
    for (it in 1:100) {
        obj <- sum(diag(gram))-2*sum(z*yb)+sum(crossprod(z)*bb)+
            5*sum((z-f%*%u)^2)+sum(diag(bb))+sum(u^2)
        z <- (yb+5*f%*%u)%*%solve(bb+5*diag(k))
        d <- solve(crossprod(z)+diag(k),t(z))
        yb <- tcrossprod(gram,d)
        bb <- d%*%yb
        u <- solve(5*crossprod(f)+diag(ncol(f)),5*crossprod(f,z))
        if (abs(obj-prev)/obj<1e-6) break
        prev <- obj
    }
    dimnames(z) <- list(colnames(mat),hcpnames)
    z
}
bed <- fread("staged.bed",select=1:4)
ids <- bed[[4]]
stopifnot(!anyDuplicated(ids),all(bed[[1]]=="chr22"))
out <- list()
for (mode in c("original","corrected","excluded")) {
    train <- if (mode=="excluded") setdiff(training,pair) else training
    keep <- if (mode=="excluded") setdiff(analysis,pair) else analysis
    if (mode=="original") {
        allmat <- readRDS(file.path(j,"preflight/historical.rds"))
    } else {
        fixed <- readRDS(file.path(x,paste0(mode,".rds")))
        allmat <- fixed$phenotype
        if (panel=="sqtl_mixed") {
            # HCP initialization depends on feature order but not sample order.
            check <- fixed$hcp
        }
        rm(fixed)
    }
    mat <- allmat[,train,drop=FALSE]
    rm(allmat)
    gc()
    z <- fit(mat)
    err <- NA_real_
    if (mode=="original") {
        err <- max(abs(target-z))
        cat("historical HCP",panel,"N",length(train),"k",k,"max error",err,
            "minimum correlation",min(diag(cor(target,z))),"\n")
        stopifnot(err < 1e-5)
    } else if (panel=="sqtl_mixed") {
        err <- max(abs(check[train,]-z))
        cat(mode,"mixed HCP versus Dec 14 rebuild",err,"\n")
        stopifnot(err < 1e-5)
    }
    outcv <- asnum(cv[,keep,drop=FALSE])
    if (mode!="original") outcv[hcpnames,] <- t(z[keep,])
    stopifnot(qr(cbind(1,t(outcv)))$rank==nrow(outcv)+1)
    # Preserve the precision of the release's text inputs and downstream covariates.
    sub <- mat[ids,keep,drop=FALSE]
    stopifnot(all(is.finite(sub)), identical(rownames(sub),ids))
    fwrite(data.table(id=ids,as.data.table(sub)),paste0(mode,".pre_rank.tsv"),sep="\t")
    fwrite(data.table(term=rownames(outcv),as.data.table(outcv)),paste0(mode,".cov.tsv"),sep="\t")
    fwrite(data.table(term=hcpnames,as.data.table(t(z))),paste0(mode,".training_factors.tsv"),sep="\t")
    out[[mode]] <- data.table(panel=panel,arm=mode,training=length(train),samples=length(keep),
               n_hcp=k,max_replay_error=err,chr22=length(ids))
    cat(mode,"completed",length(keep),"samples",length(ids),"chromosome 22 introns\n")
    rm(mat,sub,z)
    gc()
}
fwrite(rbindlist(out),"factor_summary.tsv",sep="\t")
