#!/usr/bin/env Rscript
# Assess individual concordance against recorded sib counts, relationships and assay quality.
args <- commandArgs(TRUE)
if (length(args)!=5) stop("Usage: Rscript relatedness.R samples.tsv quality.tsv reference.ids GRM_PREFIX OUT")
read_tab <- function(f) {
    z <- read.delim(f, colClasses="character", check.names=FALSE, quote="", na.strings=c("", "NA"))
    if (!nrow(z) || anyDuplicated(names(z)) || !"IID" %in% names(z) ||
        anyNA(z$IID) || any(grepl("[[:space:]]",z$IID))) stop("Check the input table: ",f)
    z
}
s <- read_tab(args[1])
d <- read_tab(args[2])
ref <- readLines(args[3])
stopifnot(all(c("concordance","matches","pairs") %in% names(s)),
          identical(intersect(names(d),names(s)),"IID"),
          !any(grepl("^$|[[:space:]]",ref)))
id <- read.table(paste0(args[4], ".grm.id"), colClasses="character")[[2]]
stopifnot(!anyDuplicated(id), !anyDuplicated(ref), !anyDuplicated(d$IID), !anyDuplicated(s$IID),
          length(ref)>0, !any(ref %in% s$IID), all(c(ref,s$IID) %in% id),
          all(c(ref,s$IID) %in% d$IID), all(c("IID","Family","miss_panel","het_panel") %in% names(d)))
s <- cbind(s, d[match(s$IID,d$IID),setdiff(names(d), "IID"), drop=FALSE])
known <- d$Family[d$IID %in% ref & !is.na(d$Family) & !d$Family %in% c("","0","-9",".")]
s$sibs <- vapply(s$Family, function(x) if(is.na(x) || x %in% c("","0","-9",".")) NA_integer_ else sum(known==x), integer(1))
zz <- gzfile(paste0(args[4], ".grm.gz"), "rt")
g <- read.table(zz)
close(zz)
stopifnot(ncol(g)==4, nrow(g)==length(id)*(length(id)+1)/2,
          all(is.finite(g[[3]]) & g[[3]]>0), all(g[[1]]>=g[[2]]),
          !anyDuplicated(g[1:2]), all(is.finite(g[[4]])), all(g[[1]] %in% seq_along(id)),all(g[[2]] %in% seq_along(id)))
A <- matrix(NA_real_,nrow(s),length(ref))
for (i in 1:2) {
    ix <- cbind(match(id[g[[i]]],s$IID), match(id[g[[3-i]]],ref))
    ix <- ix[complete.cases(ix),,drop=FALSE]
    stopifnot(!anyDuplicated(ix),all(is.na(A[ix])))
    sel <- id[g[[i]]] %in% s$IID & id[g[[3-i]]] %in% ref
    A[ix] <- g[[4]][sel]
}
stopifnot(all(is.finite(A)))
s$max_rel <- apply(A,1,max)
for (v in c(.1,.2,.3)) s[[paste0("n_ge_",v)]] <- rowSums(A >= v)
fields <- c("miss_panel","het_panel","miss_wgs","het_wgs")
for (v in intersect(c(fields,"concordance","matches","pairs"), names(s))) {
    raw <- s[[v]]
    s[[v]] <- as.numeric(raw)
    if (any(!is.na(raw) & !is.finite(s[[v]]))) stop("Invalid numeric field: ",v)
}
stopifnot(all(is.finite(s$pairs)), all(s$pairs>=0), all(s$pairs==floor(s$pairs)),
          all(s$matches>=0 & s$matches<=s$pairs), all(s$matches==floor(s$matches)),
          all(is.na(s$concordance)==(s$pairs==0)))
ok <- s$pairs>0
if (!any(ok) || any(abs(s$concordance[ok]-s$matches[ok]/s$pairs[ok])>1e-6))
    stop("Concordance must agree with the counts in samples.tsv")
for (v in intersect(fields,names(s))) stopifnot(all(is.na(s[[v]]) | (s[[v]]>=0 & s[[v]]<=1)))
mods <- list(unadjusted=character(),panel=fields[1:2])
if (all(c(fields,"Block") %in% names(s))) mods$full <- c(fields,"Block")
corr <- function(d, x, covars, rank_based) {
    d <- d[complete.cases(d[,c("concordance",x,covars)]),,drop=FALSE]
    na <- c(n=nrow(d),df=NA,r=NA,p=NA)
    if(nrow(d)<3) return(na)
    if("Block" %in% covars && length(unique(d$Block))==1) covars <- setdiff(covars,"Block")
    fit <- qr(model.matrix(if(length(covars)) reformulate(covars) else ~1, data=d))
    df <- nrow(d)-fit$rank-1
    a <- qr.resid(fit,d[[x]])
    b <- qr.resid(fit,d$concordance)
    if(df<=0 || sd(a)<1e-12 || sd(b)<1e-12) return(na)
    if(rank_based) {
        ct <- cor.test(d[[x]],d$concordance,method="spearman",exact=FALSE)
        return(c(n=nrow(d),df=NA,r=unname(ct$estimate),p=ct$p.value))
    }
    r <- max(-1,min(1,cor(a,b)))
    c(n=nrow(d),df=df,r=r,p=2*pt(-abs(r)*sqrt(df/(1-r^2)),df))
}
if(!dir.create(args[5],recursive=TRUE,showWarnings=FALSE)) stop("Use a new output directory")
save_tab <- function(x,n) write.table(x,file.path(args[5],n),sep="\t",quote=FALSE,row.names=FALSE)
save_tab(s,"individual.tsv")
sets <- list(all=s,quality=s[!is.na(s$miss_panel) & s$miss_panel<=.01,,drop=FALSE])
res <- list()
for (label in names(sets)) {
    d <- sets[[label]]
    for (x in c("sibs","max_rel","n_ge_0.1","n_ge_0.2","n_ge_0.3","miss_panel","het_panel")) {
        for (adj in c("spearman",names(mods))) {
            if(x %in% mods[[adj]]) next
            vals <- corr(d,x,mods[[adj]],adj=="spearman")
            res[[length(res)+1]] <- data.frame(subset=label,variable=x,model=adj,
                pooled=if(sum(d$pairs)>0) sum(d$matches)/sum(d$pairs) else NA, t(vals))
        }
    }
}
save_tab(do.call(rbind,res),"correlations.tsv")
