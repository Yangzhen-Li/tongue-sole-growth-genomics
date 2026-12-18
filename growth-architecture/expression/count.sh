#!/usr/bin/env bash
# One paired-end RNA library. Use a STAR index and exon annotations from the same assembly.
set -euo pipefail
if [[ $# != 5 ]]; then
    echo 'Usage: bash count.sh R1.fq.gz R2.fq.gz STAR_INDEX annotation.gtf OUT' >&2
    exit 1
fi
r1=$1
r2=$2
index=$3
gtf=$4
out=$5
threads=${THREADS:-2}
strand=${STRAND:-0}
[[ $strand =~ ^[012]$ && $threads =~ ^[1-9][0-9]*$ ]] || { echo "Check STRAND and THREADS" >&2; exit 1; }
[[ -s $r1 && -s $r2 && -s $gtf && -s $index/Genome ]] || { echo "Missing input" >&2; exit 1; }
if [[ "$r1" -ef "$r2" ]]; then
    echo "R1 and R2 refer to the same file" >&2
    exit 1
fi
mkdir -p "$(dirname "$out")"
mkdir "$out"
fastp -i "$r1" -I "$r2" -o "$out/R1.fq.gz" -O "$out/R2.fq.gz" -q 20 -l 20 -c -w "$threads" \
    -j "$out/fastp.json" -h "$out/fastp.html"
STAR --runThreadN "$threads" --genomeDir "$index" --sjdbGTFfile "$gtf" \
    --readFilesIn "$out/R1.fq.gz" "$out/R2.fq.gz" --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate --outSAMunmapped Within --outSAMattributes NH HI AS NM MD \
    --outSAMstrandField intronMotif --twopassMode Basic --outFilterMismatchNmax 3 --outFileNamePrefix "$out/"
featureCounts -T "$threads" -p --countReadPairs -B -C -s "$strand" -t exon -g gene_id \
    -a "$gtf" -o "$out/counts.txt" "$out/Aligned.sortedByCoord.out.bam"
# A fragment count is usable only when the library has assigned pairs.
awk -F '\t' '$1=="Assigned" && $2+0>0 {ok=1} END{exit !ok}' "$out/counts.txt.summary" || {
    echo "No assigned fragments. Check the alignments, annotation and library strand." >&2
    exit 1
}
