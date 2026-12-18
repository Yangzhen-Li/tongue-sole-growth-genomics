#!/usr/bin/env Rscript
# Synthetic liver libraries with an expression shift in a subset of genes.
a <- commandArgs(TRUE)
if (length(a)!=1) stop("Usage from repository root: Rscript tests/demo_expression.R demo_rna")
out <- a[1]
stopifnot(dir.create(out,recursive=TRUE))
put <- function(d,f) write.table(d,file.path(out,f),sep="\t",quote=FALSE,row.names=FALSE)
set.seed(872)
id <- sprintf("%04d",1:20)
lib <- paste0("L",id)
gene <- sprintf("gene%d",1:1400)
sex <- ifelse(1:20 %in% c(1,8,9,10,11,12),2,1)
put(data.frame(IID=id,GEBV=20:1),"scores.tsv")
put(data.frame(IID=id,Library=lib,Tissue="liver",Sex=sex)[sample(20),],"libraries.tsv")
mu <- exp(runif(1400,4,7))
x <- sapply(seq_along(lib),function(i) {
    m <- mu
    if(i<=4) m[1:50] <- m[1:50]*6
    if(i>=18) m[51:100] <- m[51:100]*6
    rnbinom(length(m),mu=m,size=18)
})
colnames(x) <- lib
put(data.frame(gene_id=gene,x),"counts.tsv")
writeLines(c(gene[1],gene[80],"absent"),file.path(out,"candidates.txt"))
put(data.frame(gene_id=gene,GO=paste0("term",ceiling(seq_along(gene)/50))),"go.tsv")
put(data.frame(gene_id=gene,KO=paste0("K",ceiling(seq_along(gene)/2))),"ko.tsv")
put(data.frame(pathway=paste0("path",ceiling((1:700)/25)),KO=paste0("K",1:700)),"pathways.tsv")
run <- function(s, files) {
    status <- system2("Rscript",shQuote(c(file.path("growth-architecture/expression",s),file.path(out,files))))
    if(status!=0) stop(s)
}
run("differential.R",c("scores.tsv","libraries.tsv","counts.tsv","de","candidates.txt"))
summary <- read.delim(file.path(out,"de/summary.tsv"))
stopifnot(nrow(summary)==4,identical(summary$n,c(6L,12L,6L,6L)),summary$DEG[1]>=60)
run("enrichment.R",c("de/liver.primary.tsv","go.tsv","ko.tsv","pathways.tsv","ora"))
for(set in c("GO","KEGG")) for(dir in c("up","down")) {
    z <- read.delim(file.path(out,"ora",paste(set,dir,"tsv",sep=".")))
    stopifnot(min(z$p.adjust)<.05,all(z$Count>0))
}
print(summary)
