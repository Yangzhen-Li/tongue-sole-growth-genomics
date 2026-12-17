# I/O for selected biallelic variants and two growth phenotypes.
read_table <- function(path, header = TRUE, sep = "\t") {
  x <- read.table(path, sep = sep, header = header, quote = "", comment.char = "",
                  check.names = FALSE, colClasses = "character",
                  na.strings = c("", "NA"), stringsAsFactors = FALSE)
  if (!nrow(x) || anyDuplicated(names(x))) stop("Empty table or duplicate columns: ", path)
  x
}

need <- function(x, fields) {
  missing <- setdiff(fields, names(x))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
}

# PLINK Av writes each sample as FID_IID. Check the combined key for collisions.
keys <- function(d) {
  need(d, c("FID", "IID"))
  id <- paste(d$FID, d$IID, sep = "_")
  if (anyNA(d[c("FID", "IID")]) || anyDuplicated(d$IID) || anyDuplicated(id) || any(grepl("[[:space:]]", id)))
    stop("Missing, duplicate or ambiguous FID_IID")
  id
}

cohort <- function(path) {
  d <- read_table(path)
  rownames(d) <- keys(d)
  need(d, c("Sex", "Platform", "BW", "BL"))
  for (v in c("BW", "BL", "Sex", "Platform")) {
    d[[v]] <- as.numeric(d[[v]])
    if (any(!is.finite(d[[v]]) | d[[v]] == -9)) stop("Incomplete column: ", v)
  }
  for (v in c("Sex", "Platform")) {
    if (!setequal(unique(d[[v]]), 1:2)) stop(v, " must have both groups coded 1 and 2")
  }
  d[order(d$IID, d$FID), , drop = FALSE]
}

# Unknown parents must never form a shared group.
informative <- function(d) {
  need(d, c("Family", "Dam"))
  known <- function(x) !is.na(x) & !x %in% c("0", "-9", ".")
  d <- d[known(d$Dam) & known(d$Family), , drop = FALSE]
  if (anyDuplicated(unique(d[c("Family", "Dam")])$Family))
    stop("Family must identify one mating group nested in one dam")
  d <- d[duplicated(d$Family) | duplicated(d$Family, fromLast = TRUE), , drop = FALSE]
  d$Family <- factor(d$Family)
  d$Dam <- factor(d$Dam)
  if (nlevels(d$Dam) < 2) stop("Need at least two dams with informative families")
  d
}

read_markers <- function(discovery, traw, d) {
  info <- read_table(discovery)
  need(info, c("SNP", "Chr", "bp"))
  if (anyNA(info[c("SNP", "Chr", "bp")]) || anyDuplicated(info$SNP))
    stop("Check discovery SNPs and coordinates")
  id <- strsplit(info$SNP, ":", fixed = TRUE)
  if (!all(lengths(id) == 4)) stop("Use CHR:POS:REF:ALT identifiers")
  a <- do.call(rbind, id)
  stopifnot(all(a[,1] == info$Chr), all(a[,2] == info$bp),
            all(grepl("^[1-9][0-9]*$", c(info$Chr, info$bp))))
  info$REF <- a[,3]
  info$ALT <- a[,4]
  if (any(info$REF == info$ALT) || any(!grepl("^[ACGT]$", c(info$REF, info$ALT))))
    stop("Expected biallelic SNPs")
  raw <- read_table(traw)
  need(raw, c("CHR", "SNP", "POS", "COUNTED", "ALT"))
  if (anyDuplicated(raw$SNP) || !setequal(raw$SNP, info$SNP))
    stop("Export exactly the markers in discovery.tsv")
  raw <- raw[match(info$SNP, raw$SNP), , drop = FALSE]
  stopifnot(all(raw$CHR == info$Chr), all(raw$POS == info$bp))
  forward <- raw$COUNTED == info$ALT & raw$ALT == info$REF
  reverse <- raw$COUNTED == info$REF & raw$ALT == info$ALT
  if (!isTRUE(all(forward | reverse))) stop("Alleles do not match the reference")
  ix <- match(keys(d), names(raw))
  if (anyNA(ix) || any(ix <= 6L)) stop("Missing sample in the genotype export")
  g <- t(as.matrix(raw[ix]))
  if (!all(is.na(g) | g %in% c("0", "1", "2"))) stop("Expected hard calls 0, 1, 2 or NA")
  storage.mode(g) <- "double"
  g[, reverse] <- 2 - g[, reverse, drop = FALSE]
  colnames(g) <- info$SNP
  stopifnot(identical(rownames(g), rownames(d)), all(colSums(!is.na(g)) > 0))
  list(variants = info, dosage = g)
}

save_table <- function(x, path) {
  if (file.exists(path)) stop("Output already exists: ", path)
  write.table(x, path, quote = FALSE, sep = "\t", row.names = FALSE, na = "NA")
}
