#!/usr/bin/env Rscript
# Fit one masked model per fold. Report ability, the common h2-scaled metric and slope.
source("common.R")
args <- commandArgs(TRUE)
if (!length(args) %in% 1:2)
  stop("Usage: Rscript cross_validation.R study_directory [random|family|both]")
scheme <- if (length(args) == 2) args[2] else "both"
stopifnot(scheme %in% c("random", "family", "both"))
schemes <- if (scheme == "both") c("random", "family") else scheme
study <- load_design(args[1])
ph <- study$ph
ref <- readRDS(file.path(args[1], "models", "reference.rds"))
stopifnot(identical(ref$design, unname(tools::md5sum(file.path(args[1], "design.rds")))),
          setequal(names(ref$h2), traits), all(is.finite(ref$h2) & ref$h2 > 0))

predict_fold <- function(u, tr, r, j, held, out) {
  scratch <- new_dir(tempfile("fit_", tmpdir = out))
  prefix <- file.path(scratch, "model")
  d <- ph[, c("ID", "Sex", tr), with = FALSE]
  d[held, (tr) := NA_real_]
  fit(d, u$xrm, prefix)
  pred <- fread(paste0(prefix, ".rand"), sep = "\t", colClasses = list(character = "ID"))
  check_ids(pred$ID, readLines(paste0(u$xrm, ".id")), prefix)
  if (!identical(names(pred)[2], u$matrix_id)) stop("Unexpected effect column in ", prefix)
  idx <- match(ph$ID[held], pred$ID)
  ebv <- pred[[2]][idx]
  if (any(!is.finite(ebv))) stop("Missing or non-finite held-out prediction in ", prefix)

  # Sex-specific means are the fitted values of an intercept + sex model in training.
  mu <- tapply(ph[[tr]][!held], ph$Sex[!held], mean)
  y <- ph[[tr]][held] - unname(mu[ph$Sex[held]])
  if (!all(is.finite(y)) || sd(y) == 0 || sd(ebv) == 0)
    stop("Undefined correlation in ", prefix, ". Check fold size and relationship support.")
  ability <- cor(ebv, y)
  slope <- cov(ebv, y) / var(ebv)
  h2 <- ref$h2[[tr]]
  metrics <- data.table(panel = u$panel, density = u$density, subset = u$subset,
                        trait = tr, Repeat = r, fold = j, n_val = sum(held), pedigree_h2 = h2,
                        ability = ability, scaled = ability / sqrt(h2), slope = slope)
  log <- file.path(out, "logs", sprintf("%s_%s_R%d_F%d.log", u$panel, tr, r, j))
  if (!file.rename(paste0(prefix, ".runlog"), log)) stop("Cannot retain ", log)
  unlink(scratch, recursive = TRUE)
  list(scores = metrics, predictions = data.table(ID = ph$ID[held], Repeat = r, fold = j,
                                                   trait = tr, y_resid = y, EBV = ebv))
}

for (method in schemes) {
  out <- new_dir(file.path(args[1], paste0("cv_", method)))
  logs <- new_dir(file.path(out, "logs"))
  predictions <- new_dir(file.path(out, "predictions"))
  results <- list()
  for (i in seq_len(nrow(study$panels))) {
    u <- study$panels[i]
    message(method, " validation for ", u$panel)
    records <- list()
    for (tr in traits) for (r in seq_len(study$ncv)) {
      split <- study$folds[Repeat == r]
      check_ids(split$ID, ph$ID, method)
      fold <- split[[method]][match(ph$ID, split$ID)]
      stopifnot(setequal(fold, seq_len(study$k)), !anyNA(fold))
      if (method == "family")
        stopifnot(all(tapply(fold, ph$family, function(x) length(unique(x)) == 1L)))
      for (j in seq_len(study$k)) {
        ans <- predict_fold(u, tr, r, j, fold == j, out)
        results[[length(results) + 1L]] <- ans$scores
        records[[length(records) + 1L]] <- ans$predictions
      }
    }
    val <- rbindlist(records)
    stopifnot(nrow(val) == nrow(ph) * study$ncv * length(traits),
              !anyDuplicated(val, by = c("ID", "Repeat", "trait")))
    write_tsv(val, file.path(predictions, paste0(u$panel, ".tsv")))
  }
  scores <- rbindlist(results)
  keys <- c("panel", "trait", "Repeat", "fold")
  measures <- c("ability", "scaled", "slope")
  stopifnot(nrow(scores) == nrow(study$panels) * length(traits) * study$k * study$ncv,
            !anyDuplicated(scores, by = keys), all(is.finite(unlist(scores[, ..measures]))))
  write_tsv(scores, file.path(out, "fold_metrics.tsv"))

  # Give each fold equal weight within a partition.
  partition <- scores[, lapply(.SD, mean), .SDcols = measures,
                      by = .(density, panel, trait, Repeat)]
  write_tsv(partition, file.path(out, "partition_metrics.tsv"))
  partition[, unit := "partition"]
  if (method == "random" && anyDuplicated(study$panels$density)) {
    replicated <- study$panels[, .N, by = density][N > 1L, density]
    subsets <- partition[density %in% replicated, lapply(.SD, mean),
                         by = .(density, panel, trait), .SDcols = measures]
    subsets[, unit := "marker_subset"]
    units <- rbindlist(list(partition[!density %in% replicated], subsets), fill = TRUE)
  } else {
    # Family validation averages marker subsets before measuring partition variation.
    units <- partition[, lapply(.SD, mean), by = .(density, trait, Repeat, unit), .SDcols = measures]
  }
  summary <- units[, .(n_units = .N, ability = mean(ability), ability_SE = se(ability),
                       scaled = mean(scaled), scaled_SE = se(scaled),
                       slope = mean(slope), slope_SE = se(slope)),
                   by = .(density, trait, unit)]
  write_tsv(summary, file.path(out, "summary.tsv"))
}
