# Conditional covariates, nested regressions and relatedness-adjusted fine-mapping
source("common.R")
args <- commandArgs(trailingOnly = TRUE)
out <- args[2]
path <- function(...) file.path(out, paste0("chr", args[3]), paste0(...))
analysis <- model_data(out)
d <- analysis$data
X <- analysis$X
raw <- read_ids(path("region.raw"), header = TRUE)
idx <- align(d, raw)
columns <- names(raw)[-(1:6)]
ids <- sub("_[^_]+$", "", columns)
alleles <- sub("^.*_", "", columns)
stopifnot(length(ids) > 0, !anyDuplicated(ids))
fill <- function(x, value) {
    stopifnot(is.finite(value))
    x[is.na(x)] <- value
    x
}

if (args[1] == "leads") {
    leads <- setNames(args[4:5], traits)
    if (!all(leads %in% ids) || anyDuplicated(leads)) {
        stop("Supply two distinct lead IDs within the extraction interval")
    }
    gt <- as.matrix(raw[, match(leads, ids) + 6L, with = FALSE])
    colnames(gt) <- traits
    observed <- gt[idx, , drop = FALSE]
    stopifnot(all(is.na(gt) | gt == 0 | gt == 1 | gt == 2))
    paired <- complete.cases(observed)
    ld <- cor(observed[paired, 1], observed[paired, 2])^2
    stopifnot(is.finite(ld))
    afull <- colMeans(gt, na.rm = TRUE)
    aobs <- colMeans(observed, na.rm = TRUE)
    manifest <- data.table(Trait = traits, SNP = leads, Counted = alleles[match(leads, ids)],
                           Missing = colSums(is.na(observed)), CohortMean = aobs, PanelMean = afull,
                           PairN = sum(paired), LD_r2 = ld)
    write_tab(manifest, path("leads.tsv"))

    # Own-lead conditioning uses the cohort mean. Cross-conditioning and OLS
    # use the full panel mean, with all fits restricted to the same cohort.
    gt <- observed
    for (t in traits) {
        q <- d[, c("FID", "IID", pcs), with = FALSE]
        q$lead <- fill(observed[, t], aobs[t])
        write_tab(q, path(t, ".own.qcovar"), FALSE)
        gt[, t] <- q$lead <- fill(observed[, t], afull[t])
        write_tab(q, path(t, ".other.qcovar"), FALSE)
    }
    stopifnot(qr(cbind(X, gt))$rank == ncol(X) + 2)
    compare <- function(t) {
        y <- d[[t]]
        other <- setdiff(traits, t)
        base <- summary(lm(y ~ X - 1))
        own <- summary(lm(y ~ X + gt[, t] - 1))
        alt <- summary(lm(y ~ X + gt[, other] - 1))
        both <- summary(lm(y ~ X + gt[, t] + gt[, other] - 1))
        # X includes an intercept. Use the centered total sum of squares.
        r2 <- function(m) 1 - sum(m$residuals^2)/sum((y - mean(y))^2)
        p <- ncol(X)
        data.table(Trait = t, Own = leads[t], Other = leads[other], N = length(y),
                   OwnBeta = own$coefficients[p + 1, 1], OwnP = own$coefficients[p + 1, 4],
                   OtherBeta = alt$coefficients[p + 1, 1], OtherP = alt$coefficients[p + 1, 4],
                   JointOwnBeta = both$coefficients[p + 1, 1], JointOwnP = both$coefficients[p + 1, 4],
                   JointOtherBeta = both$coefficients[p + 2, 1], JointOtherP = both$coefficients[p + 2, 4],
                   DeltaOwn = r2(own) - r2(base), DeltaOther = r2(alt) - r2(base),
                   DeltaBoth = r2(both) - r2(base), OwnGivenOther = r2(both) - r2(alt),
                   OtherGivenOwn = r2(both) - r2(own))
    }
    write_tab(rbindlist(lapply(traits, compare)), path("increments.tsv"))

} else if (args[1] == "fine") {
    suppressPackageStartupMessages(library(susieR))
    t <- args[4]
    stopifnot(t %in% traits)
    n <- nrow(d)
    samples <- read_ids(path("background.grm.id"), c("FID","IID"))
    key <- align(d, samples)
    g <- fread(file = path("background.grm.gz"), header = FALSE, col.names = c("i","j","M","K"))
    m <- nrow(samples)
    stopifnot(nrow(g) == m * (m + 1)/2, !anyDuplicated(g, by = c("i","j")),
              all(g$j >= 1 & g$j <= g$i & g$i <= m), all(g$M > 0), all(is.finite(g$K)))
    K <- matrix(0, m, m)
    K[cbind(g$i,g$j)] <- K[cbind(g$j,g$i)] <- g$K
    h <- reml(path(t, ".hsq"), n)
    V <- h["V(G)"] * K[key, key] + h["V(e)"] * diag(n)
    L <- t(chol(V))
    q <- qr(forwardsolve(L, X))
    stopifnot(q$rank == ncol(X))
    y <- qr.resid(q, as.numeric(forwardsolve(L, d[[t]])))
    G <- as.matrix(raw[idx, ..columns])
    storage.mode(G) <- "double"
    colnames(G) <- ids
    rm(raw, K, V, g)
    for (j in which(colSums(is.na(G)) > 0)) G[, j] <- fill(G[, j], mean(G[, j], na.rm = TRUE))
    G <- qr.resid(q, forwardsolve(L, G))
    stopifnot(all(colSums(G^2) > 1e-10), all(is.finite(y)), ncol(G) >= 2)
    set.seed(20260828)
    fit <- susie(G, y, L = min(10L, ncol(G)), intercept = FALSE, standardize = TRUE,
                 estimate_residual_variance = TRUE, coverage = 0.95, min_abs_corr = 0.5,
                 max_iter = 500, verbose = FALSE)
    if (!isTRUE(fit$converged)) stop("SuSiE did not converge")
    pip <- as.numeric(susie_get_pip(fit))
    stopifnot(length(pip) == length(ids), all(is.finite(pip) & pip >= 0 & pip <= 1))
    ans <- data.table(SNP = ids, Counted = alleles, PIP = pip)
    cs <- fit$sets$cs
    membership <- data.table(Set = integer(), SNP = character())
    if (length(cs)) membership <- rbindlist(lapply(seq_along(cs), function(i) {
        data.table(Set = i, SNP = ids[cs[[i]]])
    }))
    write_tab(ans[order(-PIP)], path(t, ".pip.tsv"))
    write_tab(membership, path(t, ".sets.tsv"))
    write_tab(data.table(Trait = t, N = n, SNPs = ncol(G), Iterations = fit$niter,
                         Sets = length(cs), Vg = h["V(G)"], Ve = h["V(e)"]),
              path(t, ".fit.tsv"))
    saveRDS(fit, path(t, ".susie.rds"))

    # Count residual signals against the original genome-wide suggestive threshold.
    chromosome <- readLines(path("snps.txt"))
    leads <- fread(file = path("leads.tsv"), colClasses = c(SNP = "character"))
    cutoff <- as.numeric(readLines(file.path(out, "cutoff.txt")))
    checks <- lapply(traits, function(s) {
        scan <- fread(file = path(t, ".given_", s, ".mlma"), colClasses = c(SNP = "character"))
        stopifnot(all(c("SNP","Chr","p","se","b") %in% names(scan)), all(scan$Chr == as.integer(args[3])),
                  !anyDuplicated(scan$SNP), setequal(scan$SNP, chromosome))
        remaining <- scan[SNP != leads[Trait == s, SNP]]
        stopifnot(all(is.finite(remaining$p)), all(remaining$p >= 0 & remaining$p <= 1),
                  all(is.finite(remaining$b)), all(is.finite(remaining$se) & remaining$se > 0))
        data.table(Trait = t, Conditioned = leads[Trait == s, SNP],
                   OtherSNP = leads[Trait != s, SNP],
                   OtherP = remaining[SNP == leads[Trait != s, SNP], p],
                   Remaining = nrow(remaining), BelowCutoff = sum(remaining$p < cutoff),
                   MinP = min(remaining$p))
    })
    write_tab(rbindlist(checks), path(t, ".conditional.tsv"))
} else stop("Unknown region stage")
