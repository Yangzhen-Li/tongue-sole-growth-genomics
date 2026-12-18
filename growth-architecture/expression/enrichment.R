#!/usr/bin/env Rscript
# Directional enrichment with versioned local maps for genes, KOs and pathways.
suppressPackageStartupMessages(library(clusterProfiler))
args <- commandArgs(TRUE)
if(length(args)!=5) stop("Usage: Rscript enrichment.R DE.tsv go.tsv ko.tsv pathways.tsv OUT")
read_map <- function(path, cols) {
    d <- read.delim(path,colClasses="character",check.names=FALSE,quote="",fill=FALSE)
    if (anyDuplicated(names(d)) || !all(cols %in% colnames(d))) stop("Check mapping columns in ",path)
    d <- unique(d[,cols])
    if(nrow(d)==0 || anyNA(d) || any(trimws(as.matrix(d)) %in% c("","-"))) stop("Incomplete map in ",path)
    d
}
de <- read.delim(args[1],colClasses=c(gene_id="character"),check.names=FALSE,quote="",fill=FALSE)
stopifnot(all(c("gene_id","padj","log2FoldChange") %in% names(de)), !anyDuplicated(names(de)),
          !anyNA(de$gene_id), all(nzchar(trimws(de$gene_id))), !anyDuplicated(de$gene_id),
          is.numeric(de$padj), is.numeric(de$log2FoldChange),
          !any(is.nan(de$padj) | is.infinite(de$padj)))
go <- read_map(args[2],c("GO","gene_id"))
ko <- read_map(args[3],c("gene_id","KO"))
path <- read_map(args[4],c("pathway","KO"))
out <- args[5]
if(!dir.create(out,showWarnings=FALSE,recursive=TRUE)) stop("Provide a new output directory")
save_tsv <- function(d,name) write.table(d,file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE)
de <- de[is.finite(de$padj),]
stopifnot(nrow(de)>0,all(de$padj>=0 & de$padj<=1),all(is.finite(de$log2FoldChange)))
bg <- de$gene_id
map_ko <- function(genes) unique(ko$KO[ko$gene_id %in% genes])
run_set <- function(label, direction, input, universe, mapping, max_size) {
    units <- unique(mapping[[2]])
    query <- intersect(input,units)
    background <- intersect(universe,units)
    if(!length(background)) stop("No matching background for ",label)
    sizes <- table(mapping[[1]][mapping[[2]] %in% background])
    eligible <- names(sizes)[sizes>=3 & sizes<=max_size]
    hit_terms <- intersect(eligible,mapping[[1]][mapping[[2]] %in% query])
    # The denominator includes all mapped query units, including hits outside the size limits.
    if (length(hit_terms)) {
        fit <- enricher(gene=query,universe=background,TERM2GENE=mapping,
            pvalueCutoff=1,qvalueCutoff=1,pAdjustMethod="BH",minGSSize=3,maxGSSize=max_size)
        ans <- as.data.frame(fit)
        stopifnot(setequal(ans$ID,hit_terms), nrow(ans)==length(hit_terms))
        check <- phyper(ans$Count-1L,unname(sizes[ans$ID]),length(background)-unname(sizes[ans$ID]),
                        length(query),lower.tail=FALSE)
        stopifnot(max(abs(ans$pvalue-check))<1e-10,
                  max(abs(ans$p.adjust-p.adjust(ans$pvalue,"BH")))<1e-10)
        if(label=="GO") ans$BH_all_eligible <- p.adjust(ans$pvalue,"BH",n=length(eligible))
        union_hits <- length(unique(unlist(strsplit(ans$geneID,"/",fixed=TRUE))))
    } else {
        ans <- data.frame(ID=character(),GeneRatio=character(),BgRatio=character(),
                          Count=integer(),pvalue=numeric(),p.adjust=numeric(),geneID=character())
        if (label=="GO") ans$BH_all_eligible <- numeric()
        union_hits <- 0L
    }
    save_tsv(ans,paste(label,direction,"tsv",sep="."))
    data.frame(test=label,direction,input=length(input),mapped=length(query),
               background=length(background),returned_units=union_hits,eligible=length(eligible),
               tested=nrow(ans),significant=sum(ans$p.adjust<.05))
}
stats <- list()
for(direction in c("up","down")) {
    sign_fc <- if(direction=="up") 1 else -1
    genes <- bg[de$padj<.05 & de$log2FoldChange*sign_fc>0]
    stats[[paste("GO",direction)]] <- run_set("GO",direction,genes,bg,go,1000L)
    stats[[paste("KEGG",direction)]] <- run_set("KEGG",direction,map_ko(genes),map_ko(bg),path,500L)
}
save_tsv(do.call(rbind,stats),"summary.tsv")
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
