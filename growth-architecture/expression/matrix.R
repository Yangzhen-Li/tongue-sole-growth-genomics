#!/usr/bin/env Rscript
# Assemble one single-library featureCounts file per library, aligned by gene identifier.
args <- commandArgs(TRUE)
if (length(args)!=3) stop("Usage: Rscript matrix.R libraries.tsv COUNT_DIR counts.tsv")
meta <- read.delim(args[1],colClasses="character",check.names=FALSE,fill=FALSE,quote="")
stopifnot("Library" %in% names(meta),!anyDuplicated(names(meta)),nrow(meta)>0,!anyNA(meta$Library),!anyDuplicated(meta$Library),
          all(grepl("^[A-Za-z0-9_-]+$",meta$Library)),!"gene_id" %in% meta$Library,!file.exists(args[3]))
genes <- NULL
counts <- list()
for (lib in meta$Library) {
    d <- read.delim(file.path(args[2],lib,"counts.txt"),comment.char="#",fill=FALSE,quote="",colClasses=c(Geneid="character"))
    stopifnot(ncol(d)==7,nrow(d)>0,names(d)[1]=="Geneid",!anyDuplicated(d$Geneid),!anyNA(d$Geneid),
              all(nzchar(trimws(d$Geneid))),is.numeric(d[[7]]),sum(d[[7]])>0,
              all(is.finite(d[[7]]) & d[[7]]>=0 & d[[7]]==floor(d[[7]])))
    if (is.null(genes)) genes <- d$Geneid
    if (!setequal(genes,d$Geneid)) stop("Different annotation in ",lib)
    counts[[lib]] <- d[[7]][match(genes,d$Geneid)]
}
write.table(data.frame(gene_id=genes,counts,check.names=FALSE),file=args[3],quote=FALSE,row.names=FALSE,sep="\t")
