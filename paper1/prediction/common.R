# HIBLUP utilities for growth traits.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
traits <- c("BW", "BL")

positive <- function(x) {
  if (!length(x) || anyNA(x) || !all(grepl("^[1-9][0-9]*$", x)) || anyNA(as.integer(x)))
    stop("Expected positive integers, got ", paste(x, collapse = ", "))
  as.integer(x)
}
threads <- positive(Sys.getenv("THREADS", "1"))

new_dir <- function(path) {
  if (file.exists(path) || !dir.create(path, recursive = TRUE))
    stop("Choose a new output directory: ", path)
  path
}

write_tsv <- function(x, path) {
  fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
}

run_external <- function(exe, args, log) {
  if (!nzchar(Sys.which(exe))) stop("Executable not found: ", exe)
  status <- system2(exe, shQuote(as.character(args)), stdout = log, stderr = log)
  if (status != 0L) stop("Command failed. See ", log)
}

check_ids <- function(got, expected, label) {
  if (anyNA(got) || anyDuplicated(got) || !setequal(got, expected))
    stop("Missing, extra or repeated IDs in ", label)
}

# HIBLUP stores one ID per row, with the relationship matrix in a binary companion.
verify_matrix <- function(xrm, expected) {
  ids <- readLines(paste0(xrm, ".id"))
  check_ids(ids, expected, xrm)
  n <- as.double(length(ids))
  if (file.size(paste0(xrm, ".bin")) != 4 * n * (n + 1) / 2)
    stop("Unexpected triangular matrix size for ", xrm)
}

load_design <- function(path) {
  study <- readRDS(file.path(path, "design.rds"))
  study$panels[, xrm := file.path(path, "matrices", matrix_id)]
  if (!identical(study$matrix_checksums, matrix_checksums(path, study$panels)))
    stop("Relationship matrices or their ID lists have changed")
  for (j in seq_len(nrow(study$panels))) {
    ids <- if (study$panels$panel[j] == "pedigree") study$ped$id else study$ph$ID
    verify_matrix(study$panels$xrm[j], ids)
  }
  study
}

matrix_checksums <- function(path, panels) {
  files <- as.vector(outer(panels$matrix_id, c(".bin", ".id"), paste0))
  unname(tools::md5sum(file.path(path, "matrices", files)))
}

# Each trait occupies one phenotype column after ID and Sex.
fit <- function(frame, xrm, prefix, sex_effect = TRUE, disjoint = FALSE) {
  multi <- ncol(frame) == 4L
  stopifnot(ncol(frame) %in% 3:4, identical(names(frame)[1:2], c("ID", "Sex")))
  if (disjoint) stopifnot(multi, !sex_effect, all(rowSums(!is.na(frame[, 3:4])) == 1L))
  phe <- paste0(prefix, ".pheno")
  log <- paste0(prefix, ".runlog")
  write_tsv(frame, phe)
  pos <- 3:ncol(frame)
  args <- c(if (multi) "--multi-trait" else "--single-trait",
            "--pheno", phe, "--pheno-pos", pos,
            "--xrm", xrm, "--add", "--vc-method", "AI",
            "--ai-maxit", if (disjoint) 80 else if (multi) 60 else 50,
            "--threads", threads, "--out", prefix)
  if (!multi) args <- c(args, "--tol", "1e-6")
  if (sex_effect) args <- c(args, "--dcovar", rep(2L, length(pos)))
  # HIBLUP sets residual covariance to zero when traits have no shared observations.
  run_external("hiblup", args, log)
  lines <- readLines(log, warn = FALSE)
  if (!startsWith(tail(c("", grep("[Converged?]", lines, fixed = TRUE, value = TRUE)), 1L), "[Converged?] Yes"))
    stop("Unconfirmed convergence. See ", log)
  vars <- fread(paste0(prefix, ".vars"), sep = "\t")
  if (multi) {
    v <- vars[!endsWith(Item, "_e")]
    e <- vars[endsWith(Item, "_e")]
  } else {
    v <- vars[Item != "e"]
    e <- vars[Item == "e"]
  }
  fields <- c("Var", "Var_SE", "h2", "h2_SE")
  if (nrow(v) != length(pos) || nrow(e) != length(pos) ||
      !all(is.finite(unlist(vars[, ..fields]))) || any(vars$Var < 0) ||
      any(v$h2 < 0 | v$h2 > 1)) stop("Invalid components in ", prefix)
  if (!multi && !identical(v$Item, basename(xrm))) stop("Unexpected relationship term in ", prefix)
  if (multi && (!identical(v$Item, paste0(names(frame)[pos], "_", basename(xrm))) ||
                !identical(e$Item, paste0(names(frame)[pos], "_e"))))
    stop("Unexpected trait order in ", prefix)
  list(a = v, e = e)
}

se <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_
