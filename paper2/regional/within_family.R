#!/usr/bin/env Rscript
# Dam-clustered tests and family-blocked residual permutations.
args <- commandArgs(TRUE)
if (!length(args) %in% 4:7)
  stop("Usage: Rscript within_family.R cohort.tsv discovery.tsv selected.traw output.tsv [permutations] [seed] [permutation_order.tsv]")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])), "common.R"))
B <- if (length(args) >= 5L) as.integer(args[5]) else 10000L
seed <- if (length(args) >= 6L) as.integer(args[6]) else 20260828L
stopifnot(B > 0L, is.finite(seed), !file.exists(args[4]))
d <- informative(cohort(args[1]))
m <- read_markers(args[2], args[3], d)
g <- m$dosage
blocks <- split(seq_len(nrow(d)), d$Family)
# Preserve the sequence of draws after sample and family identifiers are recoded.
# Only the order of draws changes. Group membership always comes from the pedigree.
if (length(args) == 7L) {
  index <- read_table(args[7])
  need(index, "PermutationOrder")
  if (!setequal(keys(index), keys(d))) stop("Order file must cover exactly the informative animals")
  position <- as.numeric(index$PermutationOrder[match(keys(d), keys(index))])
  if (!identical(sort(position), as.numeric(seq_len(nrow(d)))))
    stop("Expected each permutation position from 1 to N once")
  blocks <- lapply(blocks, function(i) i[order(position[i])])
  blocks <- blocks[order(vapply(blocks, function(i) position[i[1]], numeric(1)))]
  if (!all(position[unlist(blocks, use.names = FALSE)] == seq_len(nrow(d))))
    stop("Order file splits a mating group")
}
n <- nrow(d)
nf <- length(blocks)
nd <- nlevels(d$Dam)

# Center by the actual members of each mating group. Missing calls have
# zero centered dosage (equivalent to the observed family mean).
center <- function(x) {
  for (i in blocks) {
    a <- x[i, , drop = FALSE]
    mu <- colMeans(a, na.rm = TRUE)
    a <- sweep(a, 2, mu)
    a[is.na(a)] <- 0
    x[i, ] <- a
  }
  stopifnot(max(abs(rowsum(x, d$Family))) < 1e-8)
  x
}

z <- center(as.matrix(d[c("Sex", "Platform")]))
z <- z[, colSums(z^2) > 1e-12, drop = FALSE]
q <- if (ncol(z)) qr(z) else NULL
k <- nf + ncol(z) + 1L
stopifnot(!ncol(z) || q$rank == ncol(z), n > k)
residualize <- function(x) if (ncol(z)) qr.resid(q, x) else x
y <- residualize(center(as.matrix(d[c("BW", "BL")])))
gc <- center(g)
informative_groups <- colSums(rowsum(gc^2, d$Family) > 1e-10)
x <- residualize(gc)
ss <- colSums(x^2)
if (any(informative_groups < 2L | ss < 1e-12))
  stop("Insufficient within-family variation. Inspect the target set before testing.")
stopifnot(max(abs(rowsum(x, d$Family))) < 1e-8, max(abs(rowsum(y, d$Family))) < 1e-8)

# Frisch-Waugh-Lovell regression, with the full design rank in the CR1 factor.
cr1 <- function(score, cluster, count) {
  scale <- count / (count - 1) * (n - 1) / (n - k)
  se <- sqrt(scale * colSums(rowsum(score, cluster)^2)) / ss
  if (any(!is.finite(se) | se <= 0)) stop("Non-estimable cluster variance")
  se
}
estimate <- function(phenotype, both = FALSE) {
  b <- drop(crossprod(phenotype, x)) / ss
  score <- x * (phenotype - sweep(x, 2, b, "*"))
  se <- cr1(score, d$Dam, nd)
  list(beta = b, t = b / se, dam_se = se,
       family_se = if (both) cr1(score, d$Family, nf))
}

set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
test <- function(trait) {
  r <- y[, trait]
  observed <- estimate(r, TRUE)
  abs_t <- abs(observed$t)
  point <- maxT <- numeric(length(abs_t))
  for (j in seq_len(B)) {
    # The reduced-model fitted values vanish on projection. Shuffle only its
    # residuals, using the same within-family permutation at every SNP.
    rp <- r
    for (i in blocks) rp[i] <- sample(r[i], replace = FALSE)
    tp <- abs(estimate(residualize(rp))$t)
    point <- point + (tp >= abs_t)
    maxT <- maxT + (max(tp) >= abs_t)
  }
  data.frame(trait, m$variants[c("SNP", "ALT")], N = n, N_called = colSums(!is.na(g)),
             ALT_freq = colMeans(g, na.rm = TRUE) / 2, families = nf, dams = nd,
             informative_groups, beta = observed$beta, se_dam = observed$dam_se,
             p_dam = 2 * pt(-abs_t, nd - 1L), se_family = observed$family_se,
             p_family = 2 * pt(-abs(observed$beta / observed$family_se), nf - 1L),
             seed, permutations = B, markers = length(abs_t),
             p_pointwise = (point + 1) / (B + 1), p_maxT = (maxT + 1) / (B + 1),
             row.names = NULL)
}
save_table(do.call(rbind, lapply(c("BW", "BL"), test)), args[4])
