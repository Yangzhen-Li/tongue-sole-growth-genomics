# PLINK and GCTA data preparation and result summaries
source("common.R")
args <- commandArgs(trailingOnly = TRUE)
stage <- args[1]
panel <- args[2]
out <- args[3]
path <- function(...) file.path(out, paste0(...))
size <- function() length(readLines(path("keep.txt")))
read_scan <- function(t) {
    d <- fread(file = path(t, ".loco.mlma"), colClasses = list(character = c("SNP","A1","A2")))
    stopifnot(identical(names(d), c("Chr","SNP","bp","A1","A2","Freq","b","se","p")),
              nrow(d) > 0, !anyDuplicated(d$SNP), all(is.finite(d$p)), all(d$p >= 0 & d$p <= 1),
              all(is.finite(d$b)), all(is.finite(d$se) & d$se > 0), all(d$Freq >= 0 & d$Freq <= 1))
    d
}
if (stage == "prepare") {
    columns <- c("FID","IID","Sex","Platform","BW","BL")
    cohort <- read_ids(args[4], header = TRUE)
    meta <- cohort[, ..columns]
    fam <- read_ids(paste0(panel, ".fam"), c("FID","IID","Sire","Dam","Sex","Y"))
    stopifnot(all(meta$Sex %in% 1:2), all(meta$Platform %in% 1:2), uniqueN(meta$Sex) == 2,
              all(is.finite(meta$BW)), all(is.finite(meta$BL)), all(meta$BW != -9), all(meta$BL != -9))
    # Check the complete input before selecting either stratum.
    invisible(align(meta, fam))
    if (args[5] != "all") meta <- meta[Sex == as.integer(args[5])]
    stopifnot(nrow(meta) > 9, sd(meta$BW) > 0, sd(meta$BL) > 0)
    meta <- meta[order(align(meta, fam))]
    cov <- c("FID","IID", if (uniqueN(meta$Sex) > 1) "Sex", if (uniqueN(meta$Platform) > 1) "Platform")
    if (identical(args[7], "cohort")) {
        fields <- if (args[5] == "all") pcs else paste0("within_sex_", pcs)
        if (!all(fields %in% names(cohort))) stop("Required PC fields: ", paste(fields, collapse = ", "))
        supplied <- cohort[align(meta, cohort), c("FID", "IID", fields), with = FALSE]
        write_tab(supplied, path("pc.eigenvec"), FALSE)
    }
    write_tab(meta, path("cohort.tsv"))
    write_tab(meta[, .(FID,IID)], path("keep.txt"), FALSE)
    if (length(cov) > 2) write_tab(meta[, ..cov], path("covar.txt"), FALSE)
    for (t in traits) write_tab(meta[, .(FID, IID, phenotype = get(t))], path(t, ".pheno"), FALSE)
    bim <- fread(file = paste0(panel, ".bim"), header = FALSE, colClasses = list(character = c(2,5,6)))
    stopifnot(file.size(paste0(panel, ".bed")) == 3 + ceiling(nrow(fam)/4) * nrow(bim),
              identical(readBin(paste0(panel, ".bed"), what = "raw", n = 3L), as.raw(c(108,27,1))),
              is.numeric(bim$V4), all(bim$V4 == floor(bim$V4)), all(bim$V5 != bim$V6),
              !any(bim$V5 %in% c("0",".")), !any(bim$V6 %in% c("0",".")))
    stopifnot(ncol(bim) == 6, !anyDuplicated(bim$V2), !anyNA(bim), !any(bim$V2 == "."),
              uniqueN(bim$V1) > 1, all(bim$V1 %in% seq_len(as.integer(args[6]))),
              !is.unsorted(bim$V1), all(bim$V4 > 0), !any(bim[, .(unsorted = is.unsorted(V4)), by = V1]$unsorted))
    writeLines(as.character(unique(bim$V1)), path("chromosomes.txt"))
    writeLines(sprintf("%.17g", 1/nrow(bim)), path("cutoff.txt"))
    writeLines(as.character(nrow(bim)), path("markers.txt"))
} else if (stage == "design") {
    invisible(model_data(out))
} else if (stage == "summary") {
    M <- as.numeric(readLines(path("markers.txt")))
    bim <- fread(file = paste0(panel, ".bim"), header = FALSE,
                 colClasses = list(character = c(2,5,6)))
    stopifnot(nrow(bim) == M, !anyDuplicated(bim$V2))
    d <- lapply(traits, function(t) {
        a <- read_scan(t)
        ix <- match(a$SNP, bim$V2)
        stopifnot(nrow(a) == M, !anyNA(ix), all(a$Chr == bim$V1[ix]), all(a$bp == bim$V4[ix]),
                  all(a$A1 == bim$V5[ix]), all(a$A2 == bim$V6[ix]))
        z <- reml(path(t, ".hsq"), size())
        if (args[4] == "all") {
            n_samples <- size()
            write_tab(a[, .(SNP,A1,A2,freq = Freq,b,se,p,N = n_samples)], path(t, ".ma"))
        }
        write_tab(a[p < 1/M][order(p)], path(t, ".hits.tsv"))
        list(stats = data.table(Trait = t, Suggestive = sum(a$p < 1/M), Strict = sum(a$p < 0.05/M),
                                Panel = M, Tested = nrow(a), Samples = size(), Vg = z["V(G)"], Ve = z["V(e)"],
                                h2 = z["V(G)"]/z["Vp"], Lead = a$SNP[which.min(a$p)], P = min(a$p),
                                Lambda = median(qchisq(a$p, 1, lower.tail = FALSE))/qchisq(0.5, 1)),
             markers = a[, .(SNP,Chr,bp,A1,A2,p)])
    })
    write_tab(rbindlist(lapply(d, "[[", "stats")), path("hit_counts.tsv"))
    a <- d[[1]]$markers
    b <- d[[2]]$markers
    hits <- union(a[p < 1/M, SNP], b[p < 1/M, SNP])
    x <- a[match(hits, a$SNP)]
    y <- b[match(hits, b$SNP)]
    stopifnot(!anyNA(x), !anyNA(y), all(x$A1 == y$A1 & x$A2 == y$A2), all(x$bp == y$bp & x$Chr == y$Chr))
    discovery <- x[, .(SNP, Chr, bp, A1, A2, P_BW = p, P_BL = y$p,
                       Lead_BW = as.integer(SNP == a$SNP[which.min(a$p)]),
                       Lead_BL = as.integer(SNP == b$SNP[which.min(b$p)]))]
    write_tab(discovery[order(Chr,bp)], path("discovery.tsv"))
} else if (stage == "thresholds") {
    counts <- rbindlist(lapply(readLines(path("chromosomes.txt")), function(chr) {
        fread(file = path("meff/chr", chr, ".tsv"))
    }))
    M <- as.numeric(readLines(path("markers.txt")))
    summary <- counts[, .(Variants = sum(Variants), Polymorphic = sum(Polymorphic),
                          Meff = sum(Meff)), by = Window]
    stopifnot(all(summary$Variants == M), all(summary$Meff > 0), all(counts$N == size()),
              setequal(summary$Window, c(50,100,200)), !anyDuplicated(counts, by = c("Chr","Window")),
              nrow(counts) == 3L * length(readLines(path("chromosomes.txt"))))
    summary[, Cutoff := 0.05/Meff]
    for (t in traits) {
        a <- read_scan(t)
        stopifnot(nrow(a) == M)
        summary[[t]] <- vapply(summary$Cutoff, function(q) sum(a$p < q), integer(1))
        write_tab(a[p < max(summary$Cutoff)][order(p)], path("meff/", t, ".candidates.tsv"))
    }
    write_tab(summary, path("meff/thresholds.tsv"))
} else if (stage == "pve") {
    t <- args[4]
    z <- reml(path(t, ".hsq"), size())
    a <- fread(file = path("cojo/", t, ".jma.cojo"), colClasses = c(SNP = "character"))
    scan <- read_scan(t)
    ix <- match(a$SNP, scan$SNP)
    stopifnot(nrow(a) > 0, !anyDuplicated(a$SNP), !anyNA(ix),
              all(c("refA","freq","bJ","bJ_se","pJ") %in% names(a)),
              all(a$refA == scan$A1[ix]), all(abs(a$freq - scan$Freq[ix]) <= 1e-6),
              all(is.finite(a$bJ)), all(is.finite(a$bJ_se) & a$bJ_se > 0),
              all(a$pJ >= 0 & a$pJ <= 1), all(a$freq >= 0 & a$freq <= 1))
    a[, PVE_percent := 100 * 2 * freq * (1 - freq) * bJ^2 / z["Vp"]]
    write_tab(a, path("cojo/", t, ".pve.tsv"))
} else if (stage == "annotations") {
    genes <- fread(file = args[4], header = FALSE, colClasses = list(character = 4))
    stopifnot(ncol(genes) == 4, !anyNA(genes), !anyDuplicated(genes$V4),
              !any(grepl("[[:space:]]|^$", genes$V4)),
              is.numeric(genes$V2), is.numeric(genes$V3),
              all(genes$V2 == floor(genes$V2)), all(genes$V3 == floor(genes$V3)),
              all(genes$V1 %in% readLines(path("chromosomes.txt"))),
              all(genes$V2 >= 1 & genes$V3 >= genes$V2))
} else if (stage == "rank") {
    t <- args[4]
    g <- fread(file = path("genes/", t, ".gene.fastbat"), colClasses = c(Gene = "character"))
    genes <- fread(file = args[5], header = FALSE, select = 4L, colClasses = "character")[[1]]
    stopifnot(all(c("Gene","Pvalue") %in% names(g)), !anyDuplicated(g$Gene),
              all(g$Gene %chin% genes), is.numeric(g$Pvalue))
    g <- g[is.finite(Pvalue)]
    stopifnot(nrow(g) > 0, all(g$Pvalue >= 0 & g$Pvalue <= 1))
    g[, Bonferroni := p.adjust(Pvalue, method = "bonferroni")]
    write_tab(g[order(Pvalue)], path("genes/", t, ".ranked.tsv"))
} else stop("Unknown survey stage")
