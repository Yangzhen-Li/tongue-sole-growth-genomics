#!/usr/bin/env Rscript
# Construct pedigree, full-panel and marker-subset additive relationship matrices.
source("common.R")
args <- commandArgs(TRUE)
if (!length(args) %in% 4:5)
  stop("Usage: Rscript panels.R traits.tsv full_prefix scaffold_prefix new_directory [dr2_prefix]")
inputs <- c(full = args[2], scaffold = args[3])
if (length(args) == 5L) inputs["dr2"] <- args[5]
out <- args[4]
saved <- Sys.getenv("SAVED_DESIGN")
check_only <- Sys.getenv("CHECK_ONLY", "0")
if (!check_only %in% c("0", "1")) stop("CHECK_ONLY must be 0 or 1")
if (nzchar(saved) && !dir.exists(saved)) stop("Missing SAVED_DESIGN directory")

sizes <- positive(strsplit(Sys.getenv("DENSITIES", "500,1000,2000,5000,10000,20000,50000,100000"), ",")[[1]])
nsets <- positive(Sys.getenv("PANEL_REPS", "5"))
ncv <- positive(Sys.getenv("CV_REPEATS", "10"))
k <- positive(Sys.getenv("CV_FOLDS", "5"))
autosomes <- positive(Sys.getenv("AUTOSOMES", "20"))
stopifnot(k >= 2L, !anyDuplicated(sizes))

ph <- fread(file = args[1], sep = "\t", colClasses = "character", na.strings = c("", "NA"))
if (anyDuplicated(names(ph)) || !all(c("ID", "Sex", traits, "Sire", "Dam") %in% names(ph)))
  stop("Required, unique columns: ID, Sex, BW, BL, Sire, Dam")
ph <- ph[, .(ID, Sex, BW = as.numeric(BW), BL = as.numeric(BL), Sire, Dam)]
parents <- setdiff(unique(c(ph$Sire, ph$Dam)), "0")
stopifnot(!anyNA(ph), all(is.finite(ph$BW) & ph$BW > 0 & is.finite(ph$BL) & ph$BL > 0),
          !anyDuplicated(ph$ID), !any(ph$ID %in% c("0", parents)),
          !any(grepl("[[:space:]]", c(ph$ID, parents))),
          !length(intersect(setdiff(ph$Sire, "0"), ph$Dam)),
          setequal(ph$Sex, c("1", "2")), length(parents) > 0L)

# One generation of offspring, with recorded parents as unrelated founders.
ped <- rbind(data.table(id = parents, father = "0", mother = "0"),
             ph[, .(id = ID, father = Sire, mother = Dam)])
ph[, family := .GRP, by = .(Sire, Dam)]
unknown <- which(ph$Sire == "0" | ph$Dam == "0")
if (length(unknown)) ph[unknown, family := max(ph$family) + seq_along(unknown)]
families <- ph[, .N, by = family][order(-N)]
if (nrow(families) < k) stop("Fewer families than folds")

# Match saved folds by offspring ID, independently of phenotype and FAM order.
read_folds <- function(method) {
  path <- file.path(saved, paste0("folds_", method, ".csv"))
  f <- fread(file = path, sep = ",", colClasses = "character", header = TRUE)
  cols <- paste0("rep", seq_len(ncv))
  if (!identical(names(f), c("ID", cols)))
    stop("Expected ID and rep1 through rep", ncv, " in ", path)
  check_ids(f$ID, ph$ID, path)
  f <- f[match(ph$ID, ID)]
  for (col in cols) {
    values <- positive(f[[col]])
    if (!setequal(values, seq_len(k))) stop("Unexpected validation fold in ", path)
    set(f, j = col, value = values)
  }
  f
}
if (nzchar(saved)) {
  random_folds <- read_folds("random")
  family_folds <- read_folds("family")
}

folds <- vector("list", ncv)
for (r in seq_len(ncv)) {
  if (nzchar(saved)) {
    random <- random_folds[[r + 1L]]
    grouped <- family_folds[[r + 1L]]
  } else {
    set.seed(1000 + r)
    random <- sample(rep(seq_len(k), length.out = nrow(ph)))
    set.seed(5000 + r)
    shuffled <- families[sample(.N)]
    loads <- integer(k)
    assigned <- integer(nrow(shuffled))
    for (i in seq_len(nrow(shuffled))) {
      j <- which.min(loads)
      assigned[i] <- j
      loads[j] <- loads[j] + shuffled$N[i]
    }
    grouped <- assigned[match(ph$family, shuffled$family)]
  }
  if (anyNA(grouped) || any(vapply(split(grouped, ph$family), uniqueN, integer(1)) != 1L))
    stop("A family spans multiple validation folds in repeat ", r)
  for (f in list(random, grouped)) for (j in seq_len(k)) {
    if (sum(f == j) < 2L || length(unique(ph$Sex[f != j])) != 2L)
      stop("A fold is too small or a training partition lacks one sex")
  }
  folds[[r]] <- data.table(ID = ph$ID, Repeat = r, random = random, family = grouped)
}
folds <- rbindlist(folds)

# Check PLINK inputs before starting any matrix construction.
for (label in names(inputs)) {
  prefix <- inputs[[label]]
  files <- paste0(prefix, c(".bed", ".bim", ".fam"))
  if (!all(file.exists(files))) stop("Incomplete PLINK files for ", prefix)
  fam <- fread(file = files[3], header = FALSE, colClasses = "character")
  if (ncol(fam) != 6L) stop("Expected six FAM columns for ", prefix)
  check_ids(fam[[2]], ph$ID, prefix)
  variants <- fread(file = files[2], header = FALSE,
                    colClasses = list(character = 2), select = c(1, 2, 4))
  setnames(variants, c("chr", "snp", "bp"))
  stopifnot(nrow(variants) > 0L, !anyNA(variants), all(variants$chr %in% seq_len(autosomes)),
            is.numeric(variants$bp), all(is.finite(variants$bp) & variants$bp > 0 & variants$bp == floor(variants$bp)),
            !anyDuplicated(variants$snp), !any(variants$snp %in% c("", ".")))
  if (!identical(readBin(files[1], "raw", n = 3L), as.raw(c(108, 27, 1))) ||
      file.size(files[1]) != 3 + ceiling(nrow(fam) / 4) * nrow(variants))
    stop("Expected a SNP-major BED with dimensions matching BIM and FAM for ", prefix)
  if (label == "scaffold") bim <- variants
  rm(variants)
}
stopifnot(max(sizes) <= nrow(bim))
setorder(bim, chr, bp)
chunks <- split(bim$snp, factor(bim$chr, levels = sort(unique(bim$chr))))
counts <- lengths(chunks)

# Resolve all requested marker lists before fitting the first panel.
marker_sets <- list()
# Allocate by largest remainder and sample one marker per ordered block.
for (d in sizes) {
  quota <- d * as.double(counts) / sum(counts)
  allocation <- floor(quota)
  extra <- head(order(quota - allocation, decreasing = TRUE), d - sum(allocation))
  allocation[extra] <- allocation[extra] + 1L
  stopifnot(sum(allocation) == d, all(allocation <= counts))
  for (s in seq_len(nsets)) {
    if (nzchar(saved)) {
      path <- file.path(saved, "SNP_density_panels", sprintf("even_%d.rep%d.snplist", d, s))
      selected <- readLines(path, warn = FALSE)
      if (length(selected) != d || anyDuplicated(selected) || anyNA(match(selected, bim$snp)))
        stop("Invalid marker count, duplicate, or marker absent from scaffold in ", path)
    } else {
      selected <- unlist(lapply(seq_along(chunks), function(i) {
        ids <- chunks[[i]]
        n <- allocation[i]
        if (!n) return(character())
        bounds <- floor(seq(0, length(ids), length.out = n + 1))
        set.seed(7000 + d + 13 * s + i)
        vapply(seq_len(n), function(b) {
          lo <- bounds[b] + 1
          hi <- bounds[b + 1L]
          ids[if (lo == hi) lo else sample(lo:hi, 1L)]
        }, character(1))
      }), use.names = FALSE)
    }
    stopifnot(length(selected) == d, !anyDuplicated(selected))
    label <- sprintf("density_%d_rep%d", d, s)
    marker_sets[[label]] <- selected
  }
}
message("Checked ", nrow(ph), " offspring, ", nrow(families), " validation groups, ",
        length(marker_sets), " marker lists and ", nrow(folds)*2L, " fold assignments",
        if (nzchar(saved)) " (saved design)" else " (generated design)")
if (check_only == "1") quit(save = "no", status = 0L)

out <- new_dir(out)
markers <- new_dir(file.path(out, "markers"))
matrices <- new_dir(file.path(out, "matrices"))
write_tsv(ped, file.path(out, "pedigree.tsv"))
write_tsv(ph, file.path(out, "traits.tsv"))
write_tsv(folds, file.path(out, "folds.tsv"))

make_xrm <- function(label, source, density, replicate, pedigree = FALSE) {
  prefix <- file.path(matrices, label)
  xrm <- paste0(prefix, if (pedigree) ".PA" else ".GA")
  input <- if (pedigree) c("--pedigree", source) else c("--bfile", source)
  if (label == "full") input <- c(input, "--step", 20000)
  run_external("hiblup", c("--make-xrm", input, "--add", "--threads", threads, "--out", prefix),
               paste0(prefix, ".runlog"))
  verify_matrix(xrm, if (pedigree) ped$id else ph$ID)
  data.table(panel = label, density = density, subset = replicate, matrix_id = basename(xrm))
}
panels <- list(make_xrm("pedigree", file.path(out, "pedigree.tsv"), "pedigree", 1L, TRUE))
for (label in setdiff(names(inputs), "scaffold"))
  panels[[length(panels) + 1L]] <- make_xrm(label, inputs[label], label, 1L)

for (d in sizes) {
  for (s in seq_len(nsets)) {
    label <- sprintf("density_%d_rep%d", d, s)
    selected <- marker_sets[[label]]
    prefix <- file.path(markers, label)
    snps <- paste0(prefix, ".snps")
    writeLines(selected, snps)
    run_external("plink2", c("--bfile", inputs["scaffold"], "--chr-set", autosomes, "--extract", snps,
                             "--make-bed", "--threads", threads, "--out", prefix),
                 paste0(prefix, ".runlog"))
    subset <- fread(file = paste0(prefix, ".bim"), header = FALSE, colClasses = "character", select = 2)
    check_ids(subset[[1]], selected, prefix)
    panels[[length(panels) + 1L]] <- make_xrm(label, prefix, as.character(d), s)
  }
}
panels <- rbindlist(panels)
write_tsv(panels, file.path(out, "panels.tsv"))
saveRDS(list(ph = ph, ped = ped, panels = panels, folds = folds, k = k, ncv = ncv,
             saved_design = nzchar(saved), matrix_checksums = matrix_checksums(out, panels)),
        file.path(out, "design.rds"))
