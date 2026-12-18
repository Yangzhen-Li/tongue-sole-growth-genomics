#!/usr/bin/env Rscript
# Full-cohort variance components, within-sex models and bivariate correlations.
source("common.R")
args <- commandArgs(TRUE)
if (length(args) != 1L) stop("Usage: Rscript models.R study_directory")
study <- load_design(args[1])
ph <- study$ph
out <- new_dir(file.path(args[1], "models"))
runs <- new_dir(file.path(out, "fits"))

# Descriptive phenotype statistics.
descriptive <- rbindlist(lapply(traits, function(tr) {
  y <- ph[[tr]]
  test <- t.test(y ~ ph$Sex)
  groups <- c("all", "1", "2")
  rbindlist(lapply(groups, function(g) {
    x <- if (g == "all") y else y[ph$Sex == g]
    data.table(trait = tr, sex = g, N = length(x), mean = mean(x), SD = sd(x),
               Welch_P = if (g == "all") test$p.value else NA_real_)
  }))
}))
write_tsv(descriptive, file.path(out, "descriptive.tsv"))
r <- function(d) cor(d$BW, d$BL)
phen <- data.table(group = c("all", "within_sex_residuals", "1", "2"),
                   r = c(r(ph), cor(resid(lm(BW ~ factor(Sex), ph)), resid(lm(BL ~ factor(Sex), ph))),
                         r(ph[Sex == "1"]), r(ph[Sex == "2"])))
write_tsv(phen, file.path(out, "phenotypic_correlations.tsv"))

paired <- function(d, u, scale, disjoint) {
  cols <- names(d)[3:4]
  prefix <- file.path(runs, paste(c(u$panel, cols, scale), collapse = "_"))
  v <- fit(d, u$xrm, prefix, sex_effect = !disjoint, disjoint = disjoint)
  cv <- fread(paste0(prefix, ".covars"), sep = "\t")
  a <- cv[!endsWith(Item, "_e")]
  e <- cv[endsWith(Item, "_e")]
  stopifnot(nrow(a) == 1L, all(is.finite(c(a$r, a$r_SE, a$COVar))), abs(a$r) <= 1)
  pair_id <- paste(cols, collapse = ":")
  stopifnot(identical(a$Item, paste0(pair_id, "_", u$matrix_id)))
  if (nrow(e)) stopifnot(identical(e$Item, paste0(pair_id, "_e")))
  if (disjoint) {
    # Residual covariance is fixed at zero for disjoint observations.
    stopifnot(nrow(e) == 0L || (nrow(e) == 1L && e$COVar == 0))
    resid_cov <- 0
    resid_r <- phen_r <- NA_real_
  } else {
    stopifnot(nrow(e) == 1L, all(is.finite(c(e$r, e$COVar))))
    resid_cov <- e$COVar
    resid_r <- e$r
    phen_r <- (a$COVar + resid_cov) / sqrt(prod(v$a$Var + v$e$Var))
  }
  data.table(panel = u$panel, scale = scale, first = cols[1], second = cols[2],
             n1 = sum(!is.na(d[[3]])), n2 = sum(!is.na(d[[4]])),
             h2_first = v$a$h2[1], se_first = v$a$h2_SE[1],
             h2_second = v$a$h2[2], se_second = v$a$h2_SE[2],
             additive_cov = a$COVar, rg = a$r, rg_SE = a$r_SE,
             residual_cov = resid_cov, residual_r = resid_r, phenotypic_r = phen_r)
}

uni <- biv <- list()
for (i in seq_len(nrow(study$panels))) {
  u <- study$panels[i]
  message("Estimating components for ", u$panel)
  core <- u$panel %in% c("full", "pedigree", "dr2")
  groups <- if (core) c("all", "1", "2") else "all"
  for (tr in traits) for (g in groups) {
    d <- ph[, c("ID", "Sex", tr), with = FALSE]
    if (g != "all") d <- d[Sex == g]
    prefix <- file.path(runs, paste(u$panel, tr, g, sep = "_"))
    v <- fit(d, u$xrm, prefix, sex_effect = g == "all")
    uni[[length(uni) + 1L]] <- data.table(
      panel = u$panel, density = u$density, sex = g, trait = tr, N = nrow(d),
      Va = v$a$Var, Va_SE = v$a$Var_SE, Ve = v$e$Var, Ve_SE = v$e$Var_SE,
      h2 = v$a$h2, h2_SE = v$a$h2_SE)
  }
  if (!core) next
  biv[[length(biv) + 1L]] <- paired(ph[, .(ID, Sex, BW, BL)], u, "raw", FALSE)
  if (u$panel == "dr2") next
  for (tr in traits) for (scale in c("raw", "log10")) {
    y <- ph[[tr]]
    if (scale == "log10") y <- log10(y)
    d <- ph[, .(ID, Sex, male = ifelse(Sex == "1", y, NA_real_),
                         female = ifelse(Sex == "2", y, NA_real_))]
    setnames(d, 3:4, paste0(tr, c("_male", "_female")))
    biv[[length(biv) + 1L]] <- paired(d, u, scale, TRUE)
  }
}
uni <- rbindlist(uni)
by_density <- uni[sex == "all", .(
  n_panels = .N, Va = mean(Va), Ve = mean(Ve), h2_mean = mean(h2),
  h2_mean_model_SE = mean(h2_SE), h2_between_panel_SD = sd(h2),
  h2_between_panel_SE = se(h2)), by = .(density, trait)]
write_tsv(uni, file.path(out, "univariate.tsv"))
write_tsv(by_density, file.path(out, "heritability_by_density.tsv"))
write_tsv(rbindlist(biv), file.path(out, "bivariate.tsv"))

# A common reference for all prediction panels.
reference <- uni[panel == "pedigree" & sex == "all", .(trait, h2)]
stopifnot(nrow(reference) == 2L, all(reference$h2 > 0))
saveRDS(list(h2 = setNames(reference$h2, reference$trait),
             design = unname(tools::md5sum(file.path(args[1], "design.rds")))),
        file.path(out, "reference.rds"))
