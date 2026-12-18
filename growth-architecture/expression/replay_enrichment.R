#!/usr/bin/env Rscript
# Recalculate the upper-tail tests from recorded foreground and background counts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript replay_enrichment.R COUNTS.tsv[.gz] OUT.tsv")
if (file.exists(args[2])) stop("Choose a new output path")
x <- read.delim(args[1], check.names = FALSE, quote = "", fill = FALSE,
                colClasses = "character", na.strings = c("", "NA"))
keys <- c("database", "direction", "ID")
counts <- c("hits", "query", "term_size", "background")
stopifnot(nrow(x) > 0L, !anyDuplicated(names(x)), all(c(keys, counts) %in% names(x)))
x <- x[c(keys, counts)]
stopifnot(!anyNA(x), all(nzchar(trimws(x$ID))), !anyDuplicated(x[keys]),
          all(x$database %in% c("GO", "KEGG")), all(x$direction %in% c("UP", "DOWN")))
for (v in counts) {
    if (any(!grepl("^[0-9]+$", x[[v]]))) stop("Expected integer counts in ", v)
    x[[v]] <- as.numeric(x[[v]])
    stopifnot(all(is.finite(x[[v]])))
}
valid <- with(x, hits >= 1 & hits <= pmin(query, term_size) &
                 query + term_size - hits <= background)
if (!all(valid)) stop("Inconsistent foreground and background counts")
family <- interaction(x$database, x$direction, drop = TRUE)
for (v in c("query", "background")) {
    if (any(tapply(x[[v]], family, function(y) length(unique(y))) != 1L))
        stop("Inconsistent denominator within a test family")
}
x$pvalue <- with(x, phyper(hits - 1, term_size, background - term_size,
                          query, lower.tail = FALSE))
x$p.adjust <- ave(x$pvalue, family, FUN = function(p) p.adjust(p, method = "BH"))
stopifnot(all(is.finite(x$p.adjust)))
dir.create(dirname(args[2]), recursive = TRUE, showWarnings = FALSE)
write.table(x, args[2], sep = "\t", row.names = FALSE, quote = FALSE)
print(table(family, significant = x$p.adjust < 0.05))
