#!/usr/bin/env Rscript
# Joint models of ALT count by genetic sex, sharing a polygenic covariance.
a <- commandArgs(TRUE)
if (!length(a) %in% 6:7 || (length(a) == 7L && a[7] != "--check"))
  stop("Usage: Rscript interaction.R cohort.tsv discovery.tsv selected.traw pc.eigenvec GRM_PREFIX output.tsv [--check]")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "common.R"))
check_only <- length(a) == 7L
stopifnot(!file.exists(a[6]))
d <- cohort(a[1])
m <- read_markers(a[2], a[3], d)
info <- m$variants
need(info, c("Lead_BW", "Lead_BL"))
for (field in c("Lead_BW", "Lead_BL"))
  stopifnot(all(info[[field]] %in% 0:1), sum(info[[field]] == "1") == 1)
if (length(unique(info$Chr)) != 1) stop("Supply markers from a single excluded chromosome")
lead <- info$Lead_BW == "1" | info$Lead_BL == "1"

pc <- read_table(a[4], FALSE, "")
stopifnot(ncol(pc) == 7L)
names(pc) <- c("FID", "IID", paste0("PC", 1:5))
ix <- match(keys(d), keys(pc))
stopifnot(!anyNA(ix))
for (v in paste0("PC", 1:5)) {
  d[[v]] <- as.numeric(pc[[v]][ix])
  stopifnot(all(is.finite(d[[v]])))
}
d$platform <- factor(d$Platform)
d$sex <- factor(d$Sex, levels = 1:2, labels = c("ZZ", "ZW"))
d$ID <- factor(rownames(d))

# GCTA text GRM, stored as a lower triangle using one-based indices.
load_grm <- function(prefix) {
  ids <- read_table(paste0(prefix, ".grm.id"), FALSE, "")
  stopifnot(ncol(ids) == 2L)
  names(ids) <- c("FID", "IID")
  labels <- keys(ids)
  n <- nrow(ids)
  con <- gzfile(paste0(prefix, ".grm.gz"), "rt")
  on.exit(close(con))
  g <- read.table(con, colClasses = c("integer", "integer", "numeric", "numeric"))
  stopifnot(ncol(g) == 4L, nrow(g) == n * (n + 1) / 2, !anyNA(g),
            all(g$V2 >= 1 & g$V2 <= g$V1 & g$V1 <= n), all(is.finite(g$V3) & g$V3 > 0),
            all(is.finite(g$V4)), !anyDuplicated((g$V1 - 1) * n + g$V2))
  K <- matrix(0, n, n, dimnames = list(labels, labels))
  K[cbind(g$V1, g$V2)] <- g$V4
  K[cbind(g$V2, g$V1)] <- g$V4
  stopifnot(all(diag(K) > 0))
  K
}
G <- load_grm(a[5])
stopifnot(all(levels(d$ID) %in% rownames(G)))
G <- G[levels(d$ID), levels(d$ID)]
# Centering or pairwise missingness can leave a null or negative eigenvalue.
# Adding J/n changes no REML error contrast or genotype slope. Accept this
# representation only if a Cholesky decomposition then succeeds.
singular <- function(K) inherits(try(chol(K), silent = TRUE), "try-error")
intercept_shift <- 0
if (singular(G)) {
  intercept_shift <- 1 / nrow(G)
  G <- G + intercept_shift
  if (singular(G)) stop("Invalid GRM after accounting for the intercept. Check duplicates and marker coverage.")
  message("Non-positive-definite GRM. Added J/n in the fixed-intercept direction.")
}

# Estimate scale parameters once on the whole cohort before marker-wise deletion.
traits <- list()
for (t in c("BW", "BL")) {
  y <- d[[t]]
  if (any(y <= 0)) stop("Log10 sensitivity analysis requires positive phenotypes")
  z <- ave(y, d$sex, FUN = function(v) (v - mean(v)) / sd(v))
  stopifnot(all(is.finite(z)))
  traits[[t]] <- list(raw = y, log10 = log10(y), z = z)
}

if (!check_only) {
  suppressPackageStartupMessages(library(asreml))
  asreml.options(Cfixed = TRUE)
}

fit <- function(data, residual_type) {
  data <- data[order(data$sex), ]
  lv <- levels(data$ID)
  K <- G[lv, lv]
  attr(K, "inverse") <- FALSE
  attr(K, "rowNames") <- attr(K, "colNames") <- lv
  f <- asreml(fixed = y ~ platform + PC1 + PC2 + PC3 + PC4 + PC5 + g + sex + g:sex,
              random = ~ vm(ID, K),
              residual = if (residual_type == "het") ~ dsum(~ units | sex) else ~ units,
              data = data, maxit = 50)
  if (!isTRUE(f$converge)) stop("REML did not converge for this model")
  s <- summary(f, coef = TRUE)
  b <- s$coef.fixed
  V <- as.matrix(f$Cfixed)
  lab <- c("g", "g:sex_ZW")
  coef <- unname(b[lab, "solution"])
  se <- unname(b[lab, "std error"])
  stopifnot(all(is.finite(coef)), all(is.finite(se)), all(se > 0))
  # Recover the covariance in coefficient units even under residual scaling.
  rho <- V[lab[1], lab[2]] / sqrt(prod(diag(V[lab, lab])))
  se_zw <- sqrt(sum(se^2) + 2 * rho * prod(se))
  stopifnot(is.finite(se_zw), se_zw > 0)
  p <- function(x, e) 2 * pnorm(-abs(x / e))
  vc <- s$varcomp
  value <- function(pattern) {
    ix <- grep(pattern, rownames(vc))
    if (length(ix) != 1L || !is.finite(vc$component[ix])) stop("Check variance component: ", pattern)
    unname(vc$component[ix])
  }
  het <- residual_type == "het"
  data.frame(beta_ZZ = coef[1], se_ZZ = se[1], p_ZZ = p(coef[1], se[1]),
             beta_ZW = sum(coef), se_ZW = se_zw, p_ZW = p(sum(coef), se_zw),
             beta_int = coef[2], se_int = se[2], p_int = p(coef[2], se[2]),
             low95 = coef[2] - qnorm(.975) * se[2], high95 = coef[2] + qnorm(.975) * se[2],
             Vg = value("^vm\\(ID"), Ve_ZZ = if (het) value("ZZ!R") else NA_real_,
             Ve_ZW = if (het) value("ZW!R") else NA_real_,
             Ve_common = if (!het) value("^units!R$|^units$") else NA_real_,
             boundary = paste(rownames(vc)[grepl("B", vc$bound)], collapse = ";"),
             loglik = unname(f$loglik))
}

# Every planned test must succeed before a family of P values is adjusted.
rows <- list()
for (j in seq_len(nrow(info))) {
  obs <- m$dosage[, j]
  keep <- !is.na(obs)
  counts <- table(d$sex[keep])
  miss <- table(d$sex[!keep])
  mac <- tapply(obs[keep], d$sex[keep], function(x) min(sum(x), 2 * length(x) - sum(x)))
  if (any(counts < 2L) || any(mac < 1L)) stop("Insufficient observed genotypes: ", info$SNP[j])
  scales <- if (lead[j]) c("raw", "log10", "z") else "raw"
  for (method in c("complete", "rounded_mean")) {
    use <- if (method == "complete") keep else rep(TRUE, nrow(d))
    data <- droplevels(d[use, ])
    data$g <- obs[use]
    if (method == "rounded_mean") data$g[is.na(data$g)] <- round(mean(obs[keep]))
    X <- model.matrix(~ platform + PC1 + PC2 + PC3 + PC4 + PC5 + g + sex + g:sex, data)
    if (qr(X)$rank != ncol(X) || nrow(X) <= ncol(X)) stop("Non-estimable design: ", info$SNP[j])
    for (trait in names(traits)) for (scale in scales) for (res in c("het", "hom")) {
      data$y <- traits[[trait]][[scale]][use]
      family <- if (scale != "raw") "scale" else if (lead[j]) "primary" else "exploratory"
      r <- data.frame(SNP = info$SNP[j], ALT = info$ALT[j], trait, scale, method, res, family,
                      N_fit = sum(use), GRM_intercept_shift = intercept_shift,
                      N_called_ZZ = as.integer(counts[1]),
                      N_called_ZW = as.integer(counts[2]), missing_ZZ = as.integer(miss[1]),
                      missing_ZW = as.integer(miss[2]), MAC_ZZ = as.numeric(mac[1]),
                      MAC_ZW = as.numeric(mac[2]))
      if (!check_only) {
        message(paste(info$SNP[j], trait, scale, method, res))
        r <- cbind(r, fit(data, res))
      }
      rows[[length(rows) + 1L]] <- r
    }
  }
}
out <- do.call(rbind, rows)
stopifnot(nrow(out) == 8L * (nrow(info) + 2L * sum(lead)))
if (!check_only) {
  stopifnot(all(is.finite(out$p_int)))
  out$p_int_Holm <- with(out, ave(p_int, family, method, res, FUN = function(p) p.adjust(p, "holm")))
} else {
  message("Design and genotype counts only. No fit requested.")
}
save_table(out, a[6])
