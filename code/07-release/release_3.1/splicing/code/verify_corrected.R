# Read-only check of the frozen Dec 17 pilot on a Respublica compute node.
# Confirm the numerical assignment of the two columns and every panel copy.
# The original library identities are established separately in check_splice_order.py.
library(data.table)
setDTthreads(1)
options(warn=2)
audit <- function() {
    stopifnot(all(nzchar(Sys.getenv(c("D", "W", "X", "R")))))
    d <- file.path(Sys.getenv("D"), "00_restricted")
    w <- Sys.getenv("W")
    x <- Sys.getenv("X")
    release <- Sys.getenv("R")
    root <- file.path(w,"sqtl_new/cluster")
    tab <- fread(file.path(w,"eqtl_new/metadata_654.tsv"))
    bylib <- sub("[.]STAR.*","",basename(readLines(file.path(root,"leafcutter_sortedlibs"))))
    names.study <- setNames(tab$study,tab$Subject)
    stopifnot(length(bylib)==654, !anyDuplicated(bylib), setequal(names(names.study), bylib))
    p <- file.path(root,"leafcutter_perind.counts.nochr.gz.qqnorm_all")
    stream <- gzfile(paste0(p,".gz"))
    norm <- sub("[.]STAR.*","",strsplit(readLines(stream,1),"\t")[[1]][-(1:4)])
    close(stream)
    old <- strsplit(readLines(paste0(p,"_fixSubj.tsv"),1),"\t")[[1]]
    stopifnot(identical(bylib,norm))
    pair <- bylib[bylib!=old]
    stopifnot(length(pair)==2, identical(old[bylib!=old],rev(pair)),
              setequal(unname(names.study[pair]),c("walker","hdbr")))
    getmatrix <- function(f) {
        t <- fread(f,header=TRUE,sep="\t",check.names=FALSE)
        r <- t[[1]]; t[[1]] <- NULL
        m <- as.matrix(t); rownames(m) <- r
        stopifnot(!anyDuplicated(r),!anyDuplicated(colnames(m)),all(is.finite(m)))
        m
    }
    introns <- fread(file.path(d,"sqtl_mixed/corrected.pre_rank.tsv"),select=1)[[1]]
    stopifnot(length(introns)==6547, !anyDuplicated(introns))
    # Read original normalized values in library order, bypassing the rename.
    cmd <- paste0("gzip -dc ",shQuote(paste0(p,".gz")),
                  " | LC_ALL=C awk -F '\\t' '$1==22 || $1==\"chr22\"' | cut -f4-")
    raw <- fread(cmd=cmd, header=FALSE, sep="\t")
    stopifnot(ncol(raw)==655, !anyDuplicated(raw[[1]]),all(introns %in% raw[[1]]))
    raw <- raw[match(introns,raw[[1]])]; raw[[1]] <- NULL
    raw <- as.matrix(raw)
    colnames(raw) <- bylib; rownames(raw) <- introns
    stopifnot(all(is.finite(raw)))
    # Infer the study-specific intercept and scale from other columns only.
    for (a in c("corrected","excluded")) {
        expected <- if (a=="corrected") bylib else setdiff(bylib,pair)
        record <- readRDS(file.path(x,paste0(a,".rds")))
        stopifnot(identical(colnames(record$phenotype),expected))
        y <- record$phenotype[introns,expected]
        rm(record); gc()
        held <- 0L
        for (s in unique(names.study)) {
            others <- setdiff(intersect(expected, names(names.study)[names.study==s]),pair)
            x0 <- raw[,others,drop=FALSE]
            y0 <- y[,others,drop=FALSE]
            xbar <- rowMeans(x0); ybar <- rowMeans(y0)
            x0 <- x0 - xbar; y0 <- y0 - ybar
            den <- rowSums(x0^2)
            valid <- den>1e-12
            b <- rowSums(x0*y0)[valid]/den[valid]
            err <- max(abs(y0[valid,,drop=FALSE]-b*x0[valid,,drop=FALSE]))
            stopifnot(all(b>0),err<1e-7)
            if (a=="corrected" && s %in% names.study[pair]) {
                stopifnot(all(valid))
                held <- held+1L
                target <- pair[names.study[pair]==s]
                alt <- setdiff(pair,target)
                actual <- y[valid,target]
                predict <- function(id) ybar[valid]+b*(raw[valid,id]-xbar[valid])
                correct <- abs(predict(target)-actual)
                other <- abs(predict(alt)-actual)
                cat("Held-out column check, informative introns, max error, errors >1e-7 under reversed assignment:",sum(valid),max(correct),sum(other>1e-7),"\n")
                stopifnot(max(correct)<1e-7, all(other>1e-7))
            }
        }
        stopifnot(held==if (a=="corrected") 2L else 0L)
        panels <- paste0("sqtl_",c("mixed","eur","amr","afr","tri1","tri2","female","male"))
        pe <- ce <- c()
        for (panel in panels) {
            folder <- file.path(d,panel)
            pre <- getmatrix(file.path(folder,paste0(a,".pre_rank.tsv")))
            covar <- getmatrix(file.path(folder,paste0(a,".cov.tsv")))
            train <- getmatrix(file.path(folder,paste0(a,".training_factors.tsv")))
            samples <- readLines(file.path(release,"00_restricted/panel_inputs",panel,"samples.txt"))
            original <- colnames(fread(file.path(folder,"original.training_factors.tsv"),
                                      nrows=0,check.names=FALSE))[-1]
            if (a=="excluded") {
                samples <- setdiff(samples,pair)
                original <- setdiff(original,pair)
            }
            stopifnot(identical(colnames(pre),samples), identical(colnames(covar),samples),
                      identical(colnames(train),original), setequal(rownames(pre),introns),
                      identical(rownames(train),grep("^HCP[0-9]+$",rownames(covar),value=TRUE)))
            pe <- c(pe,max(abs(pre-y[rownames(pre),colnames(pre)])))
            ce <- c(ce,max(abs(covar[rownames(train),]-train[,colnames(covar)])))
        }
        cat(a,"panels checked",length(pe),"maximum phenotype / factor copy errors",max(pe),max(ce),"\n")
        stopifnot(max(pe)<1e-10,max(ce)<1e-10)
    }
}
tryCatch(audit(),error=function(e) {
    # Never print an identifier from an exception to the terminal.
    message("Corrected-input check failed. Inspect the source files on Respublica.")
    quit(status=2)
})
