# Effective marker counts from PLINK A-transpose files, one chromosome at a time
source("common.R")
args <- commandArgs(trailingOnly = TRUE)
n <- as.integer(args[4])
windows <- c(50, 100, 200)
counts <- numeric(length(windows))
read_markers <- 0
kept <- 0
con <- file(args[1], "r")
header <- strsplit(trimws(readLines(con, n = 1)), "[[:space:]]+")[[1]]
stopifnot(length(header) == n + 6, identical(header[1:6], c("CHR","SNP","(C)M","POS","COUNTED","ALT")))
pending <- matrix(numeric(0), 0, n)
repeat {
    records <- readLines(con, n = 2000)
    if (length(records)) {
        d <- fread(text = paste0(paste(records, collapse = "\n"), "\n"), header = FALSE,
                   select = c(1L, 6L + seq_len(n)), na.strings = "NA")
        stopifnot(nrow(d) == length(records), all(d[[1]] == as.integer(args[2])))
        read_markers <- read_markers + nrow(d)
        g <- as.matrix(d[, -1, with = FALSE])
        stopifnot(ncol(g) == n, all(is.na(g) | g == 0 | g == 1 | g == 2))
        storage.mode(g) <- "double"
        g <- g - rowMeans(g, na.rm = TRUE)
        g[is.na(g)] <- 0  # Mean imputation after centering
        norm <- sqrt(rowSums(g^2))
        ok <- norm > 0
        kept <- kept + sum(ok)
        pending <- rbind(pending, g[ok, , drop = FALSE] / norm[ok])
    }

    # Carry partial windows across read batches. All three window sizes divide 200.
    take <- if (length(records)) nrow(pending) %/% 200 * 200 else nrow(pending)
    if (take > 0) {
        for (i in seq_along(windows)) {
            w <- windows[i]
            for (start in seq(1, take, by = w)) {
                idx <- start:min(start + w - 1, take)
                ld <- tcrossprod(pending[idx, , drop = FALSE])
                ev <- pmax(eigen(ld, symmetric = TRUE, only.values = TRUE)$values, 0)
                counts[i] <- counts[i] + which(cumsum(ev) >= 0.995 * sum(ev))[1L]
            }
        }
        pending <- pending[-seq_len(take), , drop = FALSE]
    }
    if (!length(records)) break
}
close(con)
stopifnot(read_markers > 0, all(counts <= kept), !anyNA(counts))
write_tab(data.table(Chr = args[2], Window = windows, Variants = read_markers,
                     Polymorphic = kept, N = n, Meff = counts), args[3])
