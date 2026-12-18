# Expression contrasts based on predicted growth

Check that `plink --version` starts with `PLINK v1.9`. Some systems install PuTTY under the same command name. For PLINK 2 steps, check `plink2 --version` and use a6.9LM or later.

The analysis ranks genotyped animals with no measured body weight using a separate training cohort. High and low groups are defined once per animal and carried across tissues. The study used liver, heart and gill from 20 animals. Its primary comparison used the three highest and three lowest ranked males. An expression difference between these groups can inform candidate prioritization. Testing regulation by a specific locus would require a genotype-based analysis.

## Use the shared growth dataset

From `growth-architecture/expression`, set `rna` to the extracted transcriptome directory. The example assumes that the archive was extracted under `data/` at the repository root.

```bash
set -euo pipefail
rna=../../data/Tongue_sole_growth/06_Transcriptome
out=../../results/rna
Rscript differential.R --check-archive "$rna" "$out/check"
Rscript differential.R --archive "$rna" "$out/de"
```

The first command needs only base R. It reads `sample_metadata.tsv` and `raw_gene_counts.tsv.gz` directly. It checks the 60 library names, one BW score per fish, ranks and groups, model rank and gene filters. It writes ranks, group assignments and `input_summary.tsv`. For the primary liver contrast, 11,539 genes pass the count filter. This check fits no models.

The second command uses DESeq2 (tested with 1.50.2) for all four contrasts in each tissue. Both archive commands use the study settings even if you have set environment variables for another project. Optionally add a file with one candidate gene ID per line to the second command. Use a fresh output directory for each run.

The shared archive provides scores and counts. Steps 1 and 2 below describe how to generate them for a new population. Step 4 needs gene and pathway annotation files.

## Adapt the analysis to another population

Run from `growth-architecture/expression`. Set `data=../../data` and `out=../../results/rna` if you start at step 2 or 3. For existing scores and raw counts, use step 3.

## 1. Rank expression samples

Use the training VCF from [panel construction](../../genomic-prediction/imputation/). Impute the expression samples separately against the production reference. All target samples must be absent from both the reference and the phenotype training set. The target VCF for this step has already passed assay QC.

```bash
set -euo pipefail
data=../../data
panels=../../results/panels
out=../../results/rna
mkdir -p "$out"
python3 ../../genomic-prediction/imputation/panels.py impute --reference "$panels/qc/wgs.vcf.gz" \
    --target "$data/rna_capture.vcf.gz" --out "$out/imputed"
python3 ../../genomic-prediction/imputation/panels.py combine --training "$panels/data/gwas.vcf.gz" \
    --target "$out/imputed/imputed.vcf.gz" --out "$out/genotypes"
python3 score.py "$out/genotypes/combined" "$data/cohort.tsv" "$data/rna.ids" "$out/ranking"
```

The training table has at least `FID IID Sex BW` as tab-separated columns. Match both ID fields to the combined FAM. The panel builder sets FID to IID. If you use the shared growth table with a newly built panel, match records by IID and take FID from that panel. The target list contains one IID per line. Use unique IIDs and numeric autosomes. The combined genotype panel can include genotyped animals without training records. PLINK 1.9 prunes markers and calculates five PCs in the combined panel. GCTA (tested with 1.94.1) fits BW by REML with sex and PCs in the training records and projects the breeding values to SNP effects. PLINK sums these effects for scoring. The script checks training IDs, full-model convergence and the number of loaded predictors. It exports only target scores to `ranking/scores.tsv`. Set `GCTA` and `PLINK` to override the default commands `gcta64` and `plink`.

## 2. Count paired-end fragments

Each library has one row in a tab-delimited file. Use unique library names made from letters, digits, underscores or hyphens. Reserve `gene_id` for the first column of the count matrix. The final directory name for each library must match its Library value. Sex codes are 1 for male and 2 for female. The example shows three of the rows.

```text
IID	Library	Tissue	Sex
fish01	L01	liver	1
fish01	H01	heart	1
fish02	L02	liver	2
```

Run the first command for each library, changing the input names and final directory. The STAR index and GTF must use the same assembly and sequence names. The counting script uses fastp, STAR two-pass alignment and featureCounts (tested with Subread 2.1.1) with paired reads, both ends mapped, exon features and gene_id grouping. Match `STRAND` to your library protocol. The study used 0 for unstranded counting, and featureCounts also supports 1 for stranded and 2 for reverse-stranded counting.

```bash
THREADS=4 STRAND=0 bash count.sh "$data/L01_1.fq.gz" "$data/L01_2.fq.gz" \
    "$data/star_index" "$data/exons.gtf" "$out/counts/L01"
# After counting every library
Rscript matrix.R "$data/libraries.tsv" "$out/counts" "$out/counts.tsv"
```

## 3. Test for differential expression

Verify each library against sample records or genotype concordance before analysis. With your own data, the script checks the table structure and coverage. Swapping two libraries from the same tissue can pass those checks and change the results. The shared dataset also uses a `<Tissue>_<IID>` naming check, which detects inconsistent labels but cannot verify biological identity.

Provide `scores.tsv` with columns `IID GEBV`, the library table, and an integer count matrix with `gene_id` followed by one column per library. Each tissue needs one library for each scored animal. The optional final argument is a list of gene IDs, one per line.

```bash
Rscript differential.R "$out/ranking/scores.tsv" "$data/libraries.tsv" "$out/counts.tsv" \
    "$out/de" ../../results/genes/candidates.txt
```

| Model | Animals per group | Design |
|---|---:|---|
| primary | 3 within the focal sex | ~group |
| wide | 6 within the focal sex | ~group |
| mixed | 3 from all animals | ~group |
| adjusted | Same individuals as mixed | ~sex + group |

Set `FOCAL_SEX`, `GROUP_SIZE`, `WIDE_SIZE` or a comma-separated `MODELS` list to suit the cohort. For example, use `MODELS=primary,wide` for a single-sex cohort. The script checks group sizes, ties at the cutoffs and model rank. Positive log2 fold changes indicate higher expression in the high-GEBV group. Raw fragment counts must reach 10 in at least half the contrast samples. Each tissue uses the same selected fish. The DESeq2 results use default independent filtering. Differentially expressed genes have BH-adjusted P < 0.05.

The output includes ranks, group membership, gene-level tests, the number of genes with adjusted P values in each comparison and an optional candidate table. Blind variance stabilization, PCA coordinates and sample correlations use all scored animals in each tissue. No transformed expression values enter the count models.

## 4. Test liver enrichment by direction

Supply long-format maps with a header. Each row denotes a single link. The required columns are `gene_id GO`, `gene_id KO` and `pathway KO`. Use consistent KO identifiers such as K00001. Save the database release and mapping date with your analysis. Database changes can affect the returned terms, denominators and adjusted P values. Mapping files are supplied locally by the user.

```bash
Rscript annotations.R "$data/proteins.emapper.annotations" "$out/maps"
Rscript enrichment.R "$out/de/liver.primary.tsv" "$out/maps/go.tsv" "$out/maps/ko.tsv" \
    "$data/pathways.tsv" "$out/ora"
```

The first command is optional if the two gene maps already exist. It takes the first eggNOG-mapper record per gene after removing a trailing numeric transcript suffix, reads GOs and KEGG_ko, and checks GO identifiers against GO.db including obsolete entries and the study annotation term GO:0017144. Adapt the ID conversion if your gene names contain version numbers.

The second command uses clusterProfiler (tested with 4.18.4) with local term membership for reproducible offline tests. The starting universe is the set of genes with a nonmissing adjusted P value in that contrast. GO uses unique genes and term sizes 3–1,000. KEGG uses unique orthologues and pathway sizes 3–500. Each direction and database forms a separate BH family of returned tests. The GO table also provides a sensitivity adjustment across all size-eligible terms. The summary distinguishes input, mapped and returned units. A mapped orthologue can contribute to the denominator even if all its pathways fall outside the size limits.

## Recalculate the published liver enrichment statistics

From `growth-architecture/expression`, use the archived counts for all 15,000 GO and KEGG tests. This step requires only base R. It recalculates one-sided hypergeometric P values and applies Benjamini–Hochberg correction separately for each database and direction. Select rows with `p.adjust < 0.05` to recover the significant terms in Tables S3 and S4.

```bash
Rscript replay_enrichment.R ../../data/Tongue_sole_growth/06_Transcriptome/liver_enrichment_counts.tsv.gz \
  ../../results/liver_enrichment.tsv
```

The study used eggNOG-mapper 2.1.13 with eggNOG v5. GO.db 3.22.0 reproduces the GO term list. KEGG links were retrieved on 9 December 2026. The archive preserves the test counts, including the original denominators. For a different gene list, use the mapping procedure above and record the version of each new map.
