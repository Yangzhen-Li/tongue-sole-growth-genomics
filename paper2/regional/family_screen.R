#!/usr/bin/env Rscript
# Genome-wide family fixed effects, using ordinary standard errors.
a <- commandArgs(TRUE)
if (length(a) != 3L) stop("Usage: Rscript family_screen.R BFILE cohort.tsv OUT")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "common.R"))
suppressPackageStartupMessages(library(data.table))
threads <- as.integer(Sys.getenv("THREADS", "1"))
autosomes <- as.integer(Sys.getenv("AUTOSOMES", "20"))
stopifnot(threads >= 1L, autosomes >= 1L)
setDTthreads(threads)
d <- informative(cohort(a[2]))
fam <- read_table(paste0(a[1], ".fam"), FALSE, "")
names(fam)[1:2] <- c("FID", "IID")
stopifnot(all(keys(d) %in% keys(fam)))
x <- model.matrix(~ Sex + Platform + Family, d)
stopifnot(qr(x)$rank == ncol(x), nrow(x) > ncol(x) + 1)
x <- x[, -1, drop = FALSE]
colnames(x) <- paste0("cov", seq_len(ncol(x)))
if (!dir.create(a[3])) stop("Choose a new output directory")
out <- function(f) file.path(a[3], f)
save_table(d[c("FID", "IID", "BW", "BL")], out("pheno.tsv"))
save_table(cbind(d[c("FID", "IID")], x), out("fixed.tsv"))
write.table(d[c("FID", "IID")], out("keep.txt"), sep = "\t", row.names = FALSE,
            col.names = FALSE, quote = FALSE)
cmd <- c("--bfile", a[1], "--chr-set", autosomes, "--keep", out("keep.txt"),
         "--pheno", out("pheno.tsv"), "--pheno-name", "BW", "BL", "--covar", out("fixed.tsv"),
         "--vif", "1000000", "--max-corr", "0.999999", "--glm", "hide-covar", "omit-ref",
         "no-x-sex", "--threads", threads, "--out", out("screen"))
if (system2("plink2", shQuote(cmd)) != 0L) stop("PLINK 2 failed")
summarize <- function(trait) {
  q <- fread(file = out(paste0("screen.", trait, ".glm.linear")), select = c("TEST", "P"))
  p <- q$P[q$TEST == "ADD"]
  M <- length(p)
  v <- p[is.finite(p) & p >= 0 & p <= 1]
  if (!any(v > 0)) stop("No finite, positive P values")
  data.frame(trait, N = nrow(d), families = nlevels(d$Family), markers = M, tested = length(v),
             lambda_GC = median(qchisq(v[v > 0], 1, lower.tail = FALSE)) / qchisq(0.5, 1),
             suggestive = sum(v < 1 / M), bonferroni = sum(v < 0.05 / M))
}
save_table(do.call(rbind, lapply(c("BW", "BL"), summarize)), out("summary.tsv"))
