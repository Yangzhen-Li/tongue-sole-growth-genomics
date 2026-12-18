#!/usr/bin/env bash
# Run from this directory. Use a fresh output directory for each cohort.
set -euo pipefail
die() { printf '%s\n' "$*" >&2; exit 1; }
[[ $# -ge 3 ]] || die "Usage: bash run.sh {scan|import|verify|meff|cojo|genes|region} BFILE OUT [arguments]"
stage=$1
panel=$2
out=$3
shift 3
threads=${THREADS:-1}
autosomes=${AUTOSOMES:-20}
[[ $threads =~ ^[1-9][0-9]*$ && $autosomes =~ ^[1-9][0-9]*$ ]] || die "Invalid THREADS or AUTOSOMES"
export OMP_NUM_THREADS="$threads" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for tool in plink gcta64 Rscript sha256sum; do command -v "$tool" >/dev/null || die "Missing $tool"; done
[[ $(plink --version 2>&1) == "PLINK v1.9"* ]] || die "Put the PLINK 1.9 genetics executable first in PATH"
# Resolve the *current* panel and the local scan files from the scan directory.
# Rebuild the full list during verification so stale absolute paths or missing
# entries in an old manifest cannot silently authorize different inputs.
scan_manifest() (
    local rel
    rel=$(realpath -es --relative-to="$out" -- "$panel.bed") || exit 1
    cd -- "$out" || exit 1
    sha256sum -- "${rel%.bed}".{bed,bim,fam} cohort.tsv keep.txt covar.txt pc.eigenvec autosomes.txt \
        {BW,BL}.{pheno,ma,loco.mlma,hsq} cutoff.txt markers.txt chromosomes.txt hit_counts.tsv discovery.tsv
)
plink_base=(--chr-set "$autosomes" --threads "$threads")
plink_args=("${plink_base[@]}" --keep-allele-order)
gcta_args=(--autosome-num "$autosomes" --thread-num "$threads")
# Import pooled statistics without fitting a genome-wide model.
if [[ $stage == import ]]; then
    [[ $# == 1 && $autosomes == 20 ]] || die "import requires the Tongue_sole_growth directory and AUTOSOMES=20"
    archive=$(realpath -e -- "$1")
    [[ ! -e "$out" && ! -L "$out" ]] || die "Use a fresh output directory"
    for suffix in bed bim fam log nosex; do
        [[ ! -e "$panel.$suffix" && ! -L "$panel.$suffix" ]] || die "Use a fresh panel prefix"
    done
    files=(01_Genotype/Sole_growth_1222.{bed,bim,fam} 01_Genotype/GWAS_{SNP_list.txt.gz,sample_list.txt}
           02_Phenotype/GWAS_covariates.tsv 05_GWAS_summary/GWAS_{BW,BL}.tsv.gz 07_Design/{BW,BL}.hsq)
    (
        cd -- "$archive"
        for f in "${files[@]}"; do
            [[ -s $f ]] || die "Missing archive input: $f"
            hash=$(awk -v name="$f" '$2==name {print $1}' MD5SUMS.txt)
            [[ $hash =~ ^[a-fA-F0-9]{32}$ ]] || die "Missing or duplicate checksum for $f"
            printf '%s  %s\n' "$hash" "$f"
        done | md5sum --strict --quiet -c -
    )
    mkdir -p -- "$(dirname "$out")" "$(dirname "$panel")"
    mkdir -- "$out"
    gzip -dc -- "$archive/01_Genotype/GWAS_SNP_list.txt.gz" > "$out/markers.list"
    plink "${plink_args[@]}" --bfile "$archive/01_Genotype/Sole_growth_1222" \
        --extract "$out/markers.list" --make-bed --out "$panel"
    [[ $(wc -l < "$panel.fam") == 1222 && $(wc -l < "$panel.bim") == 5422555 ]] || die "Unexpected panel dimensions"
    awk '{print $2}' "$panel.bim" | cmp -s - "$out/markers.list" || die "Unexpected SNP set or order"
fi
for suffix in bed bim fam; do
    if [[ ! -s "$panel.$suffix" ]]; then
        [[ $stage == scan ]] || die "Scan inputs or outputs have changed: missing $panel.$suffix"
        die "Missing $panel.$suffix"
    fi
done
if [[ $stage != scan && $stage != import ]]; then
    [[ -s "$out/scan.done" ]] || die "Finish the combined scan first"
    saved_panel=$(cat "$out/scan.done")
    [[ $saved_panel == /* ]] || saved_panel="$out/$saved_panel"
    [[ "$panel.bed" -ef "$saved_panel" ]] || die "Scan inputs or outputs have changed: different genotype panel"
    scan_manifest | cmp -s -- "$out/scan.sha256" - || die "Scan inputs or outputs have changed"
    [[ $(cat "$out/autosomes.txt") == "$autosomes" ]] || die "Different AUTOSOMES setting"
fi
finish_combined() {
    scan_manifest > "$out/scan.sha256"
    realpath -es --relative-to="$out" -- "$panel.bed" > "$out/scan.done"
}
case "$stage" in
import)
    Rscript survey.R prepare "$panel" "$out" "$archive/02_Phenotype/GWAS_covariates.tsv" all "$autosomes" cohort
    echo "$autosomes" > "$out/autosomes.txt"
    echo cohort > "$out/pc_source.txt"
    LC_ALL=C sort "$archive/01_Genotype/GWAS_sample_list.txt" > "$out/archive.samples"
    LC_ALL=C sort "$out/keep.txt" | cmp -s - "$out/archive.samples" || die "Inconsistent GWAS samples"
    [[ $(wc -l < "$out/keep.txt") == 1214 ]] || die "Unexpected GWAS cohort size"
    Rscript survey.R design "$panel" "$out"
    for t in BW BL; do
        gzip -dc -- "$archive/05_GWAS_summary/GWAS_$t.tsv.gz" > "$out/$t.loco.mlma"
        cp -- "$archive/07_Design/$t.hsq" "$out/$t.hsq"
    done
    Rscript survey.R summary "$panel" "$out" all
    finish_combined
    ;;
verify)
    [[ $# == 0 ]] || die "No extra arguments for verify"
    ;;
scan)
    [[ $# == 1 || $# == 2 ]] || die "scan requires COHORT.tsv [1|2]"
    stratum=${2:-all}
    pc_source=${PC_SOURCE:-compute}
    [[ $pc_source == compute || $pc_source == cohort ]] || die "Use PC_SOURCE=compute or cohort"
    [[ $stratum == all || $stratum == 1 || $stratum == 2 ]] || die "Use 1 or 2"
    mkdir -p "$(dirname "$out")"
    mkdir "$out"
    Rscript survey.R prepare "$panel" "$out" "$1" "$stratum" "$autosomes" "$pc_source"
    echo "$autosomes" > "$out/autosomes.txt"
    if [[ $stratum != all ]]; then
        # Match the within-stratum PLINK minor-allele coding used for each separate scan.
        plink "${plink_base[@]}" --bfile "$panel" --keep "$out/keep.txt" --make-bed --out "$out/subset"
        panel="$out/subset"
    fi
    if [[ $pc_source == compute ]]; then
        # Prune on the panel, then compute PCs on the phenotyped sample.
        plink "${plink_args[@]}" --bfile "$panel" --indep-pairwise 200 50 0.2 --out "$out/prune"
        plink "${plink_args[@]}" --bfile "$panel" --keep "$out/keep.txt" \
            --extract "$out/prune.prune.in" --pca 5 --out "$out/pc"
    fi
    echo "$pc_source" > "$out/pc_source.txt"
    Rscript survey.R design "$panel" "$out"
    gcta64 "${gcta_args[@]}" --bfile "$panel" --make-grm-gz --out "$out/genome"
    for t in BW BL; do
        fixed=(--pheno "$out/$t.pheno" --qcovar "$out/pc.eigenvec")
        if [[ -s "$out/covar.txt" ]]; then fixed+=(--covar "$out/covar.txt"); fi
        gcta64 "${gcta_args[@]}" "${fixed[@]}" --grm-gz "$out/genome" --reml --out "$out/$t"
        mv -- "$out/$t.log" "$out/$t.reml.log"
        gcta64 "${gcta_args[@]}" "${fixed[@]}" --bfile "$panel" --mlma-loco --out "$out/$t"
    done
    Rscript survey.R summary "$panel" "$out" "$stratum"
    if [[ $stratum == all ]]; then
        # Bind downstream analyses to this panel, cohort, fixed effects and scan results.
        finish_combined
    fi
    ;;
meff)
    [[ $# == 0 ]] || die "No extra arguments for meff"
    mkdir "$out/meff"
    while read -r chr; do
        base="$out/meff/chr$chr"
        plink "${plink_args[@]}" --bfile "$panel" --chr "$chr" --keep "$out/keep.txt" \
            --recode A-transpose --out "$base"
        Rscript meff.R "$base.traw" "$chr" "$base.tsv" "$(wc -l < "$out/keep.txt")"
        rm -- "$base.traw"
    done < "$out/chromosomes.txt"
    Rscript survey.R thresholds "$panel" "$out"
    ;;
cojo)
    [[ $# == 0 ]] || die "No extra arguments for cojo"
    mkdir "$out/cojo"
    for t in BW BL; do
        hits=$(awk -v t="$t" '$1==t {print $2}' "$out/hit_counts.tsv")
        [[ $hits =~ ^[0-9]+$ ]] || die "Invalid hit count for $t"
        if (( hits > 0 )); then
            gcta64 "${gcta_args[@]}" --bfile "$panel" --keep "$out/keep.txt" \
                --cojo-file "$out/$t.ma" --cojo-slct --cojo-p "$(cat "$out/cutoff.txt")" \
                --cojo-wind 10000 --cojo-collinear 0.9 --out "$out/cojo/$t"
            Rscript survey.R pve "$panel" "$out" "$t"
        else
            echo "No marker below 1/M for $t. Skipping selection."
        fi
    done
    ;;
genes)
    [[ $# == 1 && -s $1 ]] || die "genes requires a four-column GENE_LIST"
    mkdir "$out/genes"
    Rscript survey.R annotations "$panel" "$out" "$1"
    for t in BW BL; do
        # Use the full genotyped population as the LD reference for fastBAT.
        gcta64 "${gcta_args[@]}" --bfile "$panel" --fastBAT "$out/$t.ma" \
            --fastBAT-gene-list "$1" --out "$out/genes/$t"
        Rscript survey.R rank "$panel" "$out" "$t" "$1"
    done
    ;;
region)
    [[ $# == 5 ]] || die "region requires CHR START END BW_LEAD BL_LEAD"
    chr=$1
    [[ $chr =~ ^[1-9][0-9]*$ && $2 =~ ^[1-9][0-9]*$ && $3 =~ ^[1-9][0-9]*$ ]] || die "Invalid region"
    [[ $2 -le $3 && $chr -le $autosomes ]] || die "Check chromosome and coordinates"
    d="$out/chr$chr"
    mkdir "$d"
    awk -v c="$chr" '$1==c {print $2}' "$panel.bim" > "$d/snps.txt"
    [[ -s "$d/snps.txt" ]] || die "Chromosome absent"
    plink "${plink_args[@]}" --bfile "$panel" --chr "$chr" --from-bp "$2" --to-bp "$3" \
        --recode A --out "$d/region"
    Rscript region.R leads "$out" "$chr" "$4" "$5"
    gcta64 "${gcta_args[@]}" --bfile "$panel" --exclude "$d/snps.txt" --make-grm-gz --out "$d/background"
    for t in BW BL; do
        model=(--pheno "$out/$t.pheno" --covar "$out/covar.txt" --grm-gz "$d/background")
        for lead in BW BL; do
            mode=other
            if [[ $lead == "$t" ]]; then mode=own; fi
            gcta64 "${gcta_args[@]}" "${model[@]}" --bfile "$panel" --extract "$d/snps.txt" \
                --mlma --qcovar "$d/$lead.$mode.qcovar" --out "$d/$t.given_$lead"
            [[ -s "$d/$t.given_$lead.mlma" ]] || die "Missing conditional scan"
        done
        gcta64 "${gcta_args[@]}" "${model[@]}" --reml --qcovar "$out/pc.eigenvec" --out "$d/$t"
        Rscript region.R fine "$out" "$chr" "$t"
    done
    ;;
*) die "Unknown analysis $stage" ;;
esac
