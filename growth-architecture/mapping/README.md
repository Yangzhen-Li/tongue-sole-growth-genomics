# From genome-wide scans to a candidate interval

Use this module to map body weight (BW) and body length (BL), test how much two lead markers add to the same model and fine-map a region with a chromosome-excluded relationship matrix.

Run all commands from `growth-architecture/mapping`. The scripts use Bash, GNU coreutils, cmp, awk, PLINK 1.9 (`plink`, tested with v1.9.0-b.8), GCTA (`gcta64`, tested with 1.94.1), and R with `data.table`, `R.utils` and `susieR` (tested with 0.14.2). With Python 3.9+ you can try the complete pooled analysis on four simulated chromosomes.

Check that `plink --version` starts with `PLINK v1.9`. PuTTY also installs a command named `plink`. For the PLINK 2 export in the regional workflow, check `plink2 --version` and use a6.9LM or newer. Run `meff.R` and the other R scripts from `growth-architecture/mapping` so they can load `common.R`.

```bash
python3 demo.py ../../results/mapping-demo
```

The demo simulates 240 genotypes, deliberately reverses the order of 235 phenotype records and introduces missing marker calls. Check `pooled/hit_counts.tsv` for the two simulated leads at 1.6 and 1.8 Mb on chromosome 2.

## Inputs

- A coordinate-sorted PLINK BED/BIM/FAM panel of biallelic autosomal SNPs after quality filtering. Use positive integer chromosomes, unique SNP IDs, explicit alleles and one unique IID per sample. Keep the original sample order in the FAM paired with each binary panel. The study used DR2 ≥ 0.80, MAF ≥ 0.01 and identifiers of the form `CHROM:POS:REF:ALT`. The panel may include additional genotyped individuals outside the analysis cohort.
- A tab-delimited cohort file with `FID` and `IID` first, matching the FAM file exactly. Include both traits and the categorical covariates for every row. Use 1 and 2 for genetic sex (ZZ, ZW) and platform (WGS, imputed targeted genotypes). The mapping scripts ignore additional columns such as `Family` and `Dam`. For family analyses retain those columns in the original input and use `NA` or 0 for unknown parentage.
- For fastBAT, a headerless list with four tab-separated fields per gene, in order of chromosome, 1-based start, inclusive end and unique gene ID. Use the same reference and chromosome numbers as the panel.

```text
FID	IID	Sex	Platform	BW	BL
A01	A01	1	1	107.5	22.1
A02	A02	2	2	185.1	25.8
```

## Start from the shared GWAS results

Extract `Tongue_sole_growth` under `data/` in the repository root. The following example uses the two combined LOCO summaries in `05_GWAS_summary` and genome-wide REML estimates in `07_Design`. It checks ten required inputs against `MD5SUMS.txt`, builds the GWAS-filtered panel for all 1,222 offspring and aligns the 1,214 GWAS records with their saved PCs. Import skips genome-wide model fitting. Allow at least 4 GB of free disk space for import and additional space for downstream results. Use new paths for both the panel prefix and the output directory.

```bash
set -euo pipefail
data=../../data/Tongue_sole_growth
work=../../results/imported
panel="$work/autosomes"
out="$work/pooled"
export AUTOSOMES=20 THREADS=4
bash run.sh import "$panel" "$out" "$data"
bash run.sh verify "$panel" "$out"
cat "$out/hit_counts.tsv"
```

The two rows should show eight BW and five BL markers below 1/M. You can now choose any of the following stages. For the genes stage, first build `genes.txt` using the [gene extraction example](../../README.md) with the matching genome annotation.

```bash
bash run.sh cojo "$panel" "$out"
bash run.sh region "$panel" "$out" 6 12870000 16180000 6:14371894:T:G 6:13184687:C:T
bash run.sh genes "$panel" "$out" ../../results/genes/genes.txt
```

To check the published fastBAT ranks, use `05_GWAS_summary/fastBAT_BW.tsv.gz` and `fastBAT_BL.tsv.gz` from the archive. Sort by increasing `Pvalue` within each trait and multiply the P values by 20,583 for Bonferroni correction, capping the results at 1. Sample order and numerical differences across systems can affect LD pruning, changing some marker counts, P values and ranks. The archived tables preserve the results used in the study.

For the [regional analyses](../regional/), point `map` to this pooled output and use `$data/02_Phenotype/GWAS_covariates.tsv` as the cohort. The region stage generates the background GRM for interactions. The next section shows how to rebuild all three scans from the study genotypes.

## Rebuild the scans with the Chinese tongue sole data

Set `data` to the extracted `Tongue_sole_growth` folder. For a combined scan, select the GWAS SNPs across all 1,222 offspring. Supply `GWAS_covariates.tsv` as the cohort file. It contains BW, BL and covariates for the 1,214 fish in `GWAS_sample_list.txt`. The additional genotypes contribute to the full-panel LD and background relationship matrices.

```bash
set -euo pipefail
data=../../data/Tongue_sole_growth
work=../../results/sole
mkdir -p "$work"
panel="$work/autosomes"
cohort="$data/02_Phenotype/GWAS_covariates.tsv"
out="$work/pooled"
gzip -dc "$data/01_Genotype/GWAS_SNP_list.txt.gz" > "$work/snps.txt"
plink --bfile "$data/01_Genotype/Sole_growth_1222" --chr-set 20 \
    --extract "$work/snps.txt" --keep-allele-order --make-bed --out "$panel"
test "$(wc -l < "$panel.fam")" -eq 1222
test "$(wc -l < "$panel.bim")" -eq 5422555
export AUTOSOMES=20 THREADS=4
PC_SOURCE=cohort bash run.sh scan "$panel" "$out" "$cohort"
PC_SOURCE=cohort bash run.sh scan "$panel" "$work/ZZ" "$cohort" 1
PC_SOURCE=cohort bash run.sh scan "$panel" "$work/ZW" "$cohort" 2
```

`PC_SOURCE=cohort` reads PC1–PC5 for the combined scan and within_sex_PC1–within_sex_PC5 for the respective sex-specific scan. Supply values computed in the corresponding analysis population. The script aligns the PCs to the selected individuals by FID and IID and checks the fixed-effect design. Retain platform in all three scans and sex in the combined scan. The six stored LOCO tables in `05_GWAS_summary` can also be used directly to inspect associations without rerunning these models.

The combined scan retains the panel allele order. Within each sex, PLINK 1.9 assigns the minor allele to A1 when making the subset. Check A1 separately in each table. To express results per ALT copy for a biallelic marker with A1 equal to REF, use `-b` and `1 - Freq`. The standard error and P value stay unchanged.

## Run with your own data

Each scan creates a fresh directory. The default `PC_SOURCE=compute` estimates PCs from the supplied genotypes. After a combined scan, keep the panel and outputs together in the same relative layout. Downstream stages check the local files against `scan.sha256`. To check a copied scan before reusing it, run `bash run.sh verify "$panel" "$out"`. Set the autosome count to match your species. The shell defaults to one thread.

```bash
export THREADS=4 AUTOSOMES=20
panel=../../data/autosomes
cohort=../../data/cohort.tsv
out=../../results/gwas

bash run.sh scan "$panel" "$out" "$cohort"
bash run.sh scan "$panel" "${out}_ZZ" "$cohort" 1
bash run.sh scan "$panel" "${out}_ZW" "$cohort" 2

bash run.sh verify "$panel" "$out"
bash run.sh meff  "$panel" "$out"
bash run.sh cojo  "$panel" "$out"
bash run.sh genes "$panel" "$out" ../../data/genes.txt

# Replace these study coordinates and SNP IDs with your own region and two distinct leads.
bash run.sh region "$panel" "$out" 6 12870000 16180000 6:14371894:T:G 6:13184687:C:T
```

The four analysis commands after verification use the pooled scan. They run independently and each creates its own subdirectory. The region arguments are chromosome, inclusive start and end in bp, BW lead ID and BL lead ID. Choose an interval containing both leads.

## Methods and outputs

| Stage | Analysis | Key files under the output directory |
|---|---|---|
| `scan` | LD pruning (200 SNPs, step 50, r² 0.2), five PCs, genome-wide REML and leave-one-chromosome-out association. Fixed effects include the PCs and variable sex and platform factors. Prune and estimate PCs separately within each stratum when computing them from genotypes. | `pc.eigenvec`, `BW.hsq`, `BW.loco.mlma` and BL equivalents, `hit_counts.tsv`, `discovery.tsv` |
| `meff` | Sum the minimum number of eigenvalues explaining ≥99.5% of variance within non-overlapping windows of 50, 100 and 200 consecutive polymorphic markers. Use cohort means for missing calls, restart at each chromosome and include final partial windows. | `meff/thresholds.tsv` with genome-wide counts below 0.05/Meff for each window size |
| `cojo` | Stepwise conditional and joint analysis in the GWAS cohort at 1/M, 10 Mb window and collinearity cutoff 0.9. Supply a constant cohort N per marker. Report 100 × 2p(1−p)b²/Vp using the joint effect and REML phenotypic variance. | `cojo/BW.pve.tsv` and BL equivalent if any markers qualify |
| `genes` | GCTA-fastBAT uses the full genotyped panel for LD with 50 kb flanks and r² cutoff 0.9 in GCTA 1.94.1. Apply Bonferroni correction separately to the returned valid tests for each trait. | `genes/BW.ranked.tsv` and BL equivalent |
| `region` | Pairwise LD, ordinary regression increments, own-lead and reciprocal conditional MLMA scans of the whole chromosome, and GLS-SuSiE for the specified interval. | `chr6/leads.tsv`, `increments.tsv`, `background.grm.gz`, trait-specific `.conditional.tsv`, `.pip.tsv`, `.sets.tsv` and `.fit.tsv` inside the chromosome directory |

M is the number of panel variants. Both traits must cover the panel and agree with its marker IDs, coordinates and allele order. If a stratum contains fixed markers, check the tested set before interpreting the results. Inspect the numbers tested and the REML variance estimates in each scan. `discovery.tsv` lists the union below 1/M and flags trait leads. GCTA reports effects for A1. Check the counted allele before comparing these estimates to ALT effects. Retain the original cohort file, pooled outputs and chromosome-excluded GRM for [regional analyses](../regional/).

## Regional model details

LD uses pairwise complete calls. For the conditioning marker, the own-lead model fills missing calls with the cohort mean. Cross-conditioning and the ordinary regressions use the panel mean. The background GRM excludes the target chromosome and uses the full genotype panel. All models use the same phenotyped cohort. Regression coefficients follow the counted alleles in `leads.tsv`. Incremental R² is measured relative to the sex, platform and PC model.

For fine-mapping, fill missing calls at each variant with its cohort mean. Fit REML with a chromosome-excluded GRM, whiten the response, genotype and fixed-effect matrices by Cholesky factorization, then project the whitened response and genotypes off the whitened fixed effects. Fit SuSiE to every SNP in the interval with up to ten effects, 95% coverage and minimum absolute correlation 0.5. An empty credible-set file with a header indicates no retained set. These models use hard calls and do not propagate imputation uncertainty.

The region stage holds several dense matrices in memory. The effective-test calculation reads one PLINK transposed chromosome file at a time. Write all outputs to a private location because several files contain genotypes, phenotypes or sample IDs.
