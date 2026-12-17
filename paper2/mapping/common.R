# Common file conventions for pooled and stratified scans
suppressPackageStartupMessages(library(data.table))
setDTthreads(as.integer(Sys.getenv("OMP_NUM_THREADS", "1")))
traits <- c("BW", "BL")
pcs <- paste0("PC", 1:5)
write_tab <- function(x, path, header = TRUE) {
    fwrite(x, file = path, sep = "\t", col.names = header, quote = FALSE)
}
read_ids <- function(path, columns = NULL, header = FALSE) {
    d <- fread(file = path, header = header, colClasses = list(character = 1:2))
    if (!is.null(columns)) setnames(d, columns)
    stopifnot(!anyDuplicated(names(d)), identical(names(d)[1:2], c("FID", "IID")), !anyNA(d[, .(FID, IID)]),
              !anyDuplicated(d, by = c("FID", "IID")), !anyDuplicated(d$IID),
              !any(grepl("[[:space:]]|^$", c(d$FID, d$IID))))
    d
}
align <- function(cohort, other) {
    k <- other[cohort, on = .(FID, IID), which = TRUE]
    stopifnot(!anyNA(k), length(k) == nrow(cohort), !anyDuplicated(k))
    k
}
model_data <- function(out) {
    d <- read_ids(file.path(out, "cohort.tsv"), header = TRUE)
    pc <- read_ids(file.path(out, "pc.eigenvec"), c("FID", "IID", pcs))
    stopifnot(nrow(d) == nrow(pc))
    d <- cbind(d, pc[align(d, pc), ..pcs])
    if (!all(vapply(d[, ..pcs], function(x) is.numeric(x) && all(is.finite(x)) && !any(x == -9), logical(1))))
        stop("Each PC must be numeric and complete")
    fixed <- c(if (uniqueN(d$Sex) > 1) "factor(Sex)",
               if (uniqueN(d$Platform) > 1) "factor(Platform)", pcs)
    X <- model.matrix(reformulate(fixed), data = d)
    stopifnot(all(is.finite(X)), nrow(X) == nrow(d), qr(X)$rank == ncol(X))
    list(data = d, X = X)
}
reml <- function(path, n) {
    h <- fread(file = path, header = TRUE, fill = TRUE)
    z <- setNames(as.numeric(h$Variance), h$Source)
    stopifnot(!anyDuplicated(h$Source), z["n"] == n, z["Vp"] > 0,
              z["V(G)"] >= 0, z["V(e)"] > 0, all(is.finite(z[c("Vp", "V(G)", "V(e)")])))
    if (abs(z["V(G)"] + z["V(e)"] - z["Vp"]) > 2e-6 * max(1, z["Vp"])) stop("Inconsistent REML variances")
    z
}
