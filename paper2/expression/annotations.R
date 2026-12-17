#!/usr/bin/env Rscript
# Convert protein-level eggNOG-mapper assignments to unique gene-level pairs.
suppressPackageStartupMessages({library(data.table); library(GO.db)})
a <- commandArgs(TRUE)
if(length(a)!=2) stop("Usage: Rscript annotations.R genome.emapper.annotations OUT")
# The command recorded by eggNOG can also contain the word "query".
header <- grep("^#?query\t",readLines(a[1],n=200L,warn=FALSE))
if (!length(header)) stop("Expected a tab-delimited eggNOG query header")
d <- fread(a[1],skip=header[1]-1L,header=TRUE,sep="\t",quote="",colClasses="character",
           na.strings="-",nThread=1L,fill=TRUE)
setnames(d,1L,"query")
stopifnot(!anyDuplicated(names(d)),all(c("query","GOs","KEGG_ko") %in% names(d)))
d <- d[!is.na(query) & !startsWith(query,"#") & nzchar(query)]
if (!nrow(d)) stop("No protein identifiers")
# The source annotation uses a trailing numeric transcript suffix. Retain the first record per gene.
d[,gene_id := sub("\\.[0-9]+$","",query)]
if (any(!nzchar(d$gene_id))) stop("Empty gene identifier after suffix removal")
d <- unique(d,by="gene_id")
go <- unique(d[!is.na(GOs),.(GO=unlist(strsplit(GOs,",",fixed=TRUE))),by=gene_id])
ko <- unique(d[!is.na(KEGG_ko),.(KO=sub("^ko:","",unlist(strsplit(KEGG_ko,",",fixed=TRUE)))),by=gene_id])
valid <- union(AnnotationDbi::keys(GO.db,keytype="GOID"),mappedkeys(GOOBSOLETE))
# This term is present in the study annotation but absent from some GO.db releases.
valid <- union(valid, "GO:0017144")  # drug metabolic process
go <- go[GO %in% valid]
if (any(!grepl("^K[0-9]{5}$",ko$KO))) stop("Unexpected KEGG orthologue identifier")
stopifnot(nrow(go)>0,nrow(ko)>0)
if(!dir.create(a[2],recursive=TRUE,showWarnings=FALSE)) stop("Use a new directory")
fwrite(go,file.path(a[2],"go.tsv"),sep="\t")
fwrite(ko,file.path(a[2],"ko.tsv"),sep="\t")
