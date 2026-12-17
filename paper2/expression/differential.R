#!/usr/bin/env Rscript
# Compare high and low BW breeding values separately within each tissue.
args <- commandArgs(TRUE)
archive <- length(args)>0L && args[1] %in% c("--archive","--check-archive")
check_only <- archive && args[1]=="--check-archive"
read_meta <- function(path) {
    d <- read.delim(path, check.names=FALSE, colClasses="character", quote="", fill=FALSE)
    if (anyDuplicated(names(d)) || !nrow(d)) stop("Empty table or duplicate columns in ",path)
    d
}
save_tab <- function(d, file) write.table(d, file.path(out, file), sep="\t", quote=FALSE, row.names=FALSE)
if (archive) {
    if (!length(args) %in% 3:4) stop("Usage: Rscript differential.R --archive RNA_DIR OUT [candidate_ids.txt]")
    lib <- read_meta(file.path(args[2],"sample_metadata.tsv"))
    required <- c("IID","Library","Tissue","Sex","GEBV","Genetic_sex","BW_GEBV_rank",
                  "Male_3v3","Male_6v6","Mixed_3v3")
    if (!all(required %in% names(lib))) stop("Incomplete archive metadata")
    scores <- unique(lib[c("IID","GEBV")])
    count_file <- file.path(args[2],"raw_gene_counts.tsv.gz")
    out <- args[3]
    candidates <- if(length(args)==4) readLines(args[4]) else character()
} else {
    if (!length(args) %in% 4:5) stop("Usage: Rscript differential.R scores.tsv libraries.tsv counts.tsv OUT [candidate_ids.txt]")
    scores <- read_meta(args[1])
    lib <- read_meta(args[2])
    count_file <- args[3]
    out <- args[4]
    candidates <- if(length(args)==5) readLines(args[5]) else character()
}
if (file.exists(out)) stop("Use a new output directory")
if (anyDuplicated(candidates) || any(!nzchar(trimws(candidates)))) stop("Require unique nonempty candidate IDs")
counts <- read.delim(count_file,check.names=FALSE,colClasses=c(gene_id="character"),quote="",fill=FALSE)
stopifnot(all(c("IID","GEBV") %in% names(scores)),all(c("IID","Library","Tissue","Sex") %in% names(lib)),
          !anyNA(scores[c("IID","GEBV")]), !anyNA(lib[c("IID","Library","Tissue","Sex")]),
          !anyDuplicated(lib$Library),
          all(nzchar(trimws(scores$IID))), all(nzchar(trimws(lib$Library))),
          nrow(counts)>0L, all(nzchar(trimws(counts$gene_id))),
          !anyDuplicated(lib[c("IID","Tissue")]),setequal(lib$IID,scores$IID),
          names(counts)[1]=="gene_id",!anyDuplicated(counts$gene_id),!anyNA(counts$gene_id),
          !anyDuplicated(names(counts)),setequal(names(counts)[-1],lib$Library),
          all(grepl("^[A-Za-z0-9_-]+$",lib$Tissue)),all(lib$Sex %in% c("1","2")))
scores <- scores[c("IID","GEBV")]
sex <- unique(lib[c("IID","Sex")])
if (anyDuplicated(sex$IID)) stop("Inconsistent sex across tissues")
if (anyDuplicated(scores$IID)) stop("Expected one GEBV per animal")
scores$Sex <- sex$Sex[match(scores$IID,sex$IID)]
scores$GEBV <- as.numeric(scores$GEBV)
stopifnot(all(is.finite(scores$GEBV)))
scores <- scores[order(-scores$GEBV,scores$IID),]
scores$Rank <- seq_len(nrow(scores))
rownames(counts) <- counts$gene_id
counts <- as.matrix(counts[,-1,drop=FALSE])
stopifnot(is.numeric(counts),all(is.finite(counts)),all(counts>=0),all(counts==floor(counts)))
storage.mode(counts) <- "integer"
if(anyNA(counts)) stop("Counts outside integer range")
# Archive mode uses the published sample splits, independent of shell defaults.
parameter <- function(name, default) if(archive) default else Sys.getenv(name,default)
size <- function(name, default) {
    s <- parameter(name,default)
    if (!grepl("^[1-9][0-9]*$",s)) stop("Expected a positive integer for ",name)
    as.integer(s)
}
k <- size("GROUP_SIZE","3")
wide <- size("WIDE_SIZE","6")
stratum <- parameter("FOCAL_SEX","1")
models <- strsplit(parameter("MODELS","primary,wide,mixed,adjusted"),",",fixed=TRUE)[[1]]
stopifnot(k>=2,!"wide" %in% models || wide>k,stratum %in% c("1","2"),length(models)>0,
          !anyDuplicated(models),all(models %in% c("primary","wide","mixed","adjusted")))
groups <- lapply(models,function(label){
    a <- if(label %in% c("primary","wide")) scores[scores$Sex==stratum,] else scores
    n <- if(label=="wide") wide else k
    if (nrow(a)<2*n) stop("Insufficient animals for ",label)
    if (nrow(a)>2*n && (a$GEBV[n]==a$GEBV[n+1] || a$GEBV[nrow(a)-n]==a$GEBV[nrow(a)-n+1]))
        stop("GEBV tie at a selection boundary for ",label)
    if(a$GEBV[n]==a$GEBV[nrow(a)-n+1]) stop("Indistinguishable GEBV groups")
    a <- rbind(tail(a,n),head(a,n))
    a$group <- factor(rep(c("low","high"),each=n),levels=c("low","high"))
    a$sex <- factor(a$Sex)
    a$model <- label
    rownames(a) <- a$IID
    a
})
names(groups) <- models
designs <- lapply(groups,function(a) {
    label <- a$model[1]
    design <- if (label=="adjusted") ~sex+group else ~group
    if (label=="adjusted" && nlevels(a$sex)<2) stop("Only one sex in mixed subset. Omit adjusted from MODELS.")
    mm <- model.matrix(design,a)
    if (qr(mm)$rank!=ncol(mm)) stop("Rank deficient design for ",label)
    design
})
if (archive) {
    expected <- paste0(toupper(substr(lib$Tissue,1,1)),substring(lib$Tissue,2),"_",lib$IID)
    if (!identical(lib$Library,expected)) stop("Archive library labels do not match tissue and fish IDs")
    stopifnot(nrow(lib)==60,nrow(scores)==20,nrow(counts)==22998, !anyNA(lib),
              sum(scores$Sex=="1")==14,setequal(lib$Tissue,c("gill","heart","liver")),
              all(lib$Genetic_sex==ifelse(lib$Sex=="1","ZZ","ZW")),
              all(lib$BW_GEBV_rank==match(lib$IID,scores$IID)))
    keys <- c(primary="Male_3v3",wide="Male_6v6",mixed="Mixed_3v3",adjusted="Mixed_3v3")
    for (label in models) {
        a <- groups[[label]]
        calls <- as.character(a$group[match(lib$IID,a$IID)])
        calls[is.na(calls)] <- "unused"
        if (!all(calls==lib[[keys[[label]]]])) stop("Archive groups disagree with GEBVs in ",label)
    }
}
# Check all tissues and model subsets before creating any result directory.
tissues <- unique(lib$Tissue)
ids <- keep <- list()
inventory <- list()
for (tissue in tissues) {
    m <- lib[lib$Tissue==tissue,]
    if (!setequal(m$IID,scores$IID)) stop("Incomplete tissue panel for ",tissue)
    ids[[tissue]] <- setNames(m$Library,m$IID)
    if (any(colSums(counts[,m$Library,drop=FALSE])==0)) stop("Empty library in ",tissue)
    keep[[tissue]] <- list()
    for (label in models) {
        a <- groups[[label]]
        tag <- paste(tissue,label,sep=".")
        y <- counts[,ids[[tissue]][a$IID],drop=FALSE]
        selected <- rowSums(y>=10)>=nrow(a)/2
        if (!any(selected)) stop("No genes retained for ",tag)
        keep[[tissue]][[label]] <- selected
        inventory[[tag]] <- data.frame(tissue,model=label,n=nrow(a),retained=sum(selected))
    }
}
if (!check_only) suppressPackageStartupMessages(library(DESeq2))
if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Use a new output directory")
save_tab(scores,"ranks.tsv")
save_tab(do.call(rbind,groups),"groups.tsv")
save_tab(do.call(rbind,inventory),"input_summary.tsv")
if (check_only) {
    message("Inputs and group assignments verified. No models were fitted.")
    quit(save="no",status=0)
}
summaries <- hits <- list()
for (tissue in tissues) {
    x <- counts[,ids[[tissue]][scores$IID],drop=FALSE]
    colnames(x) <- scores$IID
    qc <- x[rowSums(x>=10)>=k,,drop=FALSE]
    if (!nrow(qc)) stop("No genes retained for sample QC in ",tissue)
    d <- DESeqDataSetFromMatrix(qc,data.frame(row.names=colnames(qc)),~1)
    v <- if(sum(rowMeans(DESeq2::counts(estimateSizeFactors(d),normalized=TRUE))>5)>=1000)
        vst(d,blind=TRUE) else varianceStabilizingTransformation(d,blind=TRUE)
    mat <- assay(v)
    pcs <- prcomp(t(mat))
    save_tab(data.frame(IID=rownames(pcs$x),pcs$x),paste0(tissue,".pcs.tsv"))
    save_tab(data.frame(PC=seq_along(pcs$sdev),fraction=pcs$sdev^2/sum(pcs$sdev^2)),paste0(tissue,".variance.tsv"))
    save_tab(data.frame(IID=colnames(mat),cor(mat),check.names=FALSE),paste0(tissue,".correlation.tsv"))
    for (label in models) {
        a <- groups[[label]]
        y <- x[keep[[tissue]][[label]],a$IID,drop=FALSE]
        dds <- DESeqDataSetFromMatrix(y,a,designs[[label]])
        fit <- DESeq(dds,quiet=TRUE)
        res <- as.data.frame(results(fit,contrast=c("group","high","low")))
        res <- data.frame(gene_id=rownames(res),res)
        tag <- paste(tissue,label,sep=".")
        save_tab(res,paste0(tag,".tsv"))
        sig <- !is.na(res$padj) & res$padj<0.05
        summaries[[tag]] <- data.frame(tissue,model=label,n=nrow(a),retained=nrow(res),
            with_p=sum(!is.na(res$pvalue)),with_padj=sum(!is.na(res$padj)),DEG=sum(sig),
            up=sum(sig & res$log2FoldChange>0),down=sum(sig & res$log2FoldChange<0))
        if (length(candidates)) {
            z <- res[match(candidates,res$gene_id),]
            z$retained <- !is.na(z$gene_id)
            z$gene_id <- candidates
            hits[[tag]] <- data.frame(tissue,model=label,z)
        }
    }
}
save_tab(do.call(rbind,summaries),"summary.tsv")
if(length(hits)) save_tab(do.call(rbind,hits),"candidates.tsv")
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
