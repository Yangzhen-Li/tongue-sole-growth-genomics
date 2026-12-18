#!/usr/bin/env Rscript
# Small example with 42 full-sib families in 21 maternal half-sib groups.
source("common.R")
args <- commandArgs(TRUE)
if (length(args) != 1L) stop("Usage: Rscript simulate.R new_directory")
dest <- new_dir(args[1])
set.seed(73011)
n_family <- 42L
markers <- 640L
family <- rep(seq_len(n_family), each = 10L)
n <- length(family)
dam <- ceiling(family / 2)
parent <- matrix(rbinom(n_family * 2 * markers, 2, .32), n_family * 2, markers)
paternal <- rbinom(n * markers, 1, parent[family, ] / 2)
maternal <- rbinom(n * markers, 1, parent[n_family + dam, ] / 2)
G <- matrix(paternal + maternal, n, markers)

# Two correlated traits with partly shared additive effects across sexes.
breeding_value <- function() drop(scale(G %*% rnorm(markers)))
bw <- breeding_value()
bl <- breeding_value()
u <- breeding_value()
v <- breeding_value()
sex <- rep(1:2, n / 2)
z <- ifelse(sex == 1, bw, .55 * bw + .835 * u)
x <- ifelse(sex == 1, bl, .55 * bl + .835 * v)
e <- rnorm(n)
id <- sprintf("fish%04d", seq_len(n))
ph <- data.table(ID = id, Sex = sex, BW = 120 + 25 * (sex - 1) + 10 * (z + e),
                 BL = 26 + 3 * (sex - 1) + .8 * (.45 * z + .89 * x + .35 * e + rnorm(n)),
                 Sire = paste0("P", family), Dam = paste0("Q", dam))
write_tsv(ph, file.path(dest, "traits.tsv"))

vcf <- file.path(dest, "example.vcf")
header <- c("##fileformat=VCFv4.2", "##contig=<ID=1,length=1000000>",
            "##contig=<ID=2,length=1000000>",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", id),
                  collapse = "\t"))
rows <- vapply(seq_len(markers), function(j) {
  genotypes <- c("0/0", "0/1", "1/1")[G[, j] + 1L]
  paste(c(if (j <= markers / 2) 1 else 2, j * 1000L, paste0("s", j),
          "A", "C", ".", "PASS", ".", "GT", genotypes), collapse = "\t")
}, character(1))
writeLines(c(header, rows), vcf)

# The toy scaffold is a simple subset of the simulated dense genotypes.
full <- file.path(dest, "full")
scaffold <- file.path(dest, "scaffold")
run_external("plink2", c("--vcf", vcf, "--double-id", "--make-bed", "--threads", threads,
                         "--out", full), paste0(full, ".runlog"))
snps <- file.path(dest, "direct.snps")
writeLines(paste0("s", seq(1L, markers, by = 2L)), snps)
run_external("plink2", c("--bfile", full, "--extract", snps, "--make-bed", "--threads", threads,
                         "--out", scaffold), paste0(scaffold, ".runlog"))
