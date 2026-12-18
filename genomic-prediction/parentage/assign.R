#!/usr/bin/env Rscript
# Assign diploid offspring using a reviewed panel of parents and offspring.
suppressPackageStartupMessages(library(APIS))
args <- commandArgs(TRUE)
if(length(args)!=3) stop("Usage: Rscript assign.R panel.raw roles.tsv OUT")
if (file.exists(args[3])) stop("Choose a new output directory")
threads <- Sys.getenv("THREADS","1")
if (!grepl("^[1-9][0-9]*$",threads) || is.na(as.integer(threads))) stop("THREADS must be a positive integer")
d <- read.table(args[1],header=TRUE,check.names=FALSE,colClasses=c(FID="character", IID="character"))
roles <- read.delim(args[2],colClasses="character")
stopifnot(all(c("IID","Role") %in% names(roles)),!anyNA(roles),
          all(c("FID","IID","PAT","MAT","SEX","PHENOTYPE")==names(d)[1:6]),
          ncol(d)>6,!anyNA(d$IID),all(nzchar(d$IID)),!any(d$IID=="0"),
          !anyDuplicated(d$IID),!anyDuplicated(roles$IID),
          setequal(roles$IID,d$IID),setequal(roles$Role,c("offspring","sire","dam")))
g <- as.matrix(d[,-(1:6)])
stopifnot(all(is.na(g) | g %in% 0:2), !anyDuplicated(colnames(g)))
z <- matrix(c("A/A","A/B","B/B")[g+1L],nrow(g),ncol(g),dimnames=list(d$IID,colnames(g)))
z[is.na(z)] <- "NA/NA"
get_group <- function(k) z[roles$IID[roles$Role==k],,drop=FALSE]
# APIS opens a graphics device internally. Discard its diagnostics in batch runs.
options(device=function(...) grDevices::pdf(NULL))
set.seed(42)
fit <- APIS_2n(offspring_genotype=get_group("offspring"),sire_genotype=get_group("sire"),
               dam_genotype=get_group("dam"),method="mendel",error=.05,
               number_cores=as.integer(threads))
assigned <- fit$pedigree
stopifnot(!is.null(assigned),all(c("offspring","sire","dam") %in% names(assigned)),
          !anyDuplicated(assigned$offspring),setequal(assigned$offspring,roles$IID[roles$Role=="offspring"]))
for (parent in c("sire","dam")) {
  observed <- assigned[[parent]]
  stopifnot(all(is.na(observed) | observed %in% roles$IID[roles$Role==parent]))
}
if(!dir.create(args[3],recursive=TRUE,showWarnings=FALSE)) stop("Specify a new output directory")
saveRDS(fit,file.path(args[3],"assignment.rds"))
write.table(fit$pedigree,file.path(args[3],"pedigree.tsv"),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
