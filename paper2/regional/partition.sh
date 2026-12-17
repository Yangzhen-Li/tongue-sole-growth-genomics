#!/usr/bin/env bash
# Joint GREML of a closed interval and its complement, with the interval first.
set -euo pipefail
[[ $# == 6 ]] || { echo "Usage: bash partition.sh BFILE MAPPING_DIR CHR START END OUT" >&2; exit 1; }
panel=$1
map=$2
chr=$3
start=$4
end=$5
out=$6
threads=${THREADS:-1}
autosomes=${AUTOSOMES:-20}
for v in "$chr" "$start" "$end" "$threads" "$autosomes"; do
    [[ "$v" =~ ^[1-9][0-9]*$ ]] || { echo "Expected a positive integer: $v" >&2; exit 1; }
done
[[ $start -le $end && $chr -le $autosomes ]] || { echo "Check interval" >&2; exit 1; }
for f in "$panel".{bed,bim,fam} "$map"/{BW.pheno,BL.pheno,covar.txt,pc.eigenvec,keep.txt}; do
    [[ -s "$f" ]] || { echo "Missing file: $f" >&2; exit 1; }
done
if [[ -e "$map/scan.done" || -e "$map/scan.sha256" ]]; then
    AUTOSOMES="$autosomes" bash "$(dirname "$0")/../mapping/run.sh" verify "$panel" "$map"
fi
export OMP_NUM_THREADS="$threads" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir "$out"
awk -v c="$chr" -v a="$start" -v b="$end" -v n="$autosomes" '
    NF != 6 || $1 < 1 || $1 > n || $2=="." {exit 1}
    $1 == c && $4 >= a && $4 <= b {print $2}
' "$panel.bim" > "$out/core.snps"
core=$(wc -l < "$out/core.snps")
all=$(wc -l < "$panel.bim")
[[ "$core" -gt 0 && "$core" -lt "$all" ]] || { echo "Both sets need markers" >&2; exit 1; }
gcta=(gcta64 --thread-num "$threads" --autosome-num "$autosomes")
"${gcta[@]}" --bfile "$panel" --extract "$out/core.snps" --make-grm --out "$out/core"
"${gcta[@]}" --bfile "$panel" --exclude "$out/core.snps" --make-grm --out "$out/rest"
cmp "$out/core.grm.id" "$out/rest.grm.id"
# Relative prefixes keep GCTA's one-prefix-per-line list portable.
printf 'core\nrest\n' > "$out/mgrm.txt"
map=$(realpath "$map")
cd "$out"
for trait in BW BL; do
    args=(--reml --pheno "$map/$trait.pheno" --covar "$map/covar.txt"
          --qcovar "$map/pc.eigenvec" --reml-maxit 300)
    "${gcta[@]}" "${args[@]}" --mgrm mgrm.txt --reml-lrt 1 --out "$trait.full"
    "${gcta[@]}" "${args[@]}" --grm rest --out "$trait.rest"
done
Rscript - "$core" "$all" "$(wc -l < "$map/keep.txt")" <<'RS'
a <- as.numeric(commandArgs(TRUE))
summarize <- function(trait) {
  hsq <- function(model) read.delim(paste0(trait, ".", model, ".hsq"), row.names = 1, fill = TRUE)
  full <- hsq("full")
  rest <- hsq("rest")
  val <- function(key) full[key, "Variance"]
  stopifnot(val("n") == a[3], rest["n", "Variance"] == a[3],
            abs(val("logL0") - rest["logL", "Variance"]) <= 0.01,
            val("df") == 1, val("Pval") >= 0, val("Pval") <= 1,
            val("Vp") > 0, val("V(G1)") >= 0, val("V(G2)") >= 0)
  total <- val("V(G1)") + val("V(G2)")
  share <- if (total > 0) val("V(G1)") / total else NA_real_
  data.frame(trait, N = a[3], core_markers = a[1], rest_markers = a[2] - a[1],
             core_h2 = val("V(G1)/Vp"), core_se = full["V(G1)/Vp", "SE"],
             rest_h2 = val("V(G2)/Vp"), rest_se = full["V(G2)/Vp", "SE"],
             core_genetic_share = share, enrichment = share / (a[1] / a[2]),
             LRT = val("LRT"), p = val("Pval"))
}
write.table(do.call(rbind, lapply(c("BW", "BL"), summarize)), "partition.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
RS
