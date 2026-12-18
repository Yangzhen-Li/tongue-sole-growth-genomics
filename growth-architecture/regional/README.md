# Regional association and variance components

Check that `plink --version` starts with `PLINK v1.9`. Some systems install PuTTY under the same command name. For PLINK 2 steps, check `plink2 --version` and use a6.9LM or later.

Run the examples from `growth-architecture/regional`. The [mapping workflow](../mapping/) provides the combined scan, discovery markers, five PCs and a chromosome-excluded GRM. The three analyses can run separately.

## Start from the shared GWAS summary files

Run the following from `growth-architecture/regional` with Python 3.9+, PLINK 2 and R. Extract the data archive under `data/` in the repository root. The helper counts the markers in the GWAS SNP list and streams the two pooled GCTA files in that same marker order. It checks the paired allele labels, selects the union of sites with P below 1/M for either trait and exports just those genotypes from the full panel. The study files yield eight SNPs.

```bash
set -euo pipefail
data=../../data/Tongue_sole_growth
cohort="$data/02_Phenotype/GWAS_covariates.tsv"
out=../../results/selected
python3 from_summary.py "$data" "$out"
Rscript within_family.R "$cohort" "$out/discovery.tsv" "$out/selected.traw" \
    "$out/family.tsv" 10000 20260828
```

The original analysis used a fixed order of mating groups and of offspring within each group for random draws. Recoding identifiers can change that order. Effects and cluster-robust standard errors are invariant to relabelling. Monte Carlo P values can vary slightly with the draw order even at the same seed.

For the published permutation results, use the order supplied in `07_Design/permutation_order.tsv` in the data archive. Run this command in the same shell after the selection step above. It has one row per informative fish and columns `FID`, `IID` and `PermutationOrder`. The last column numbers observations from 1 through N in the original sequence of groups and members. The script verifies that each mating group occupies one contiguous block. The cohort file determines membership.

```bash
Rscript within_family.R "$cohort" "$out/discovery.tsv" "$out/selected.traw" \
    "$out/family_replay.tsv" 10000 20260828 "$data/07_Design/permutation_order.tsv"
```

## Inputs

- Use the same autosomal PLINK BED/BIM/FAM prefix and the original tab-delimited cohort table as in the combined scan. Required fields are `FID IID Sex Platform BW BL`, with a header. Both phenotypes must be present. Codes 1 and 2 indicate ZZ and ZW for `Sex` and the two genotyping sources for `Platform`.
- For both family analyses, add `Family` (unique mating pair) and `Dam` (maternal parent) to the original cohort table. Set unknown entries to `NA` or `0`. Keep family labels distinct from PLINK sample IDs. The six-column copy in the mapping output omits pedigree fields.
- The selected-marker file needs `SNP Chr bp` and, for interactions, `Lead_BW Lead_BL` (one 1 per column, otherwise 0). Use biallelic `CHR:POS:REF:ALT` IDs. PLINK's counted allele is checked against both alleles and recoded to ALT copies. Use best-guess calls of 0, 1 or 2 and preserve missing calls.
- Use R 4.3 or later. The optional genome-wide family screen requires PLINK 2 and the R package `data.table`. Variance partitioning uses GCTA 1.94.1. Fitting the interaction models requires a licensed ASReml-R 4.2 installation.

Set paths, chromosome count and thread limits for your panel. The example uses the two lead positions from the tongue sole study. Change these coordinates, the discovery list and the background GRM together for a new region.

```bash
set -euo pipefail
panel=../../data/autosomes
cohort=../../data/cohort.tsv
map=../../results/gwas
out=../../results/regional
export AUTOSOMES=20 THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$out"
markers="$map/discovery.tsv"
awk -F '\t' 'NR > 1 { print $1 }' "$markers" > "$out/selected.txt"
plink2 --bfile "$panel" --chr-set "$AUTOSOMES" --extract "$out/selected.txt" \
    --export Av --threads "$THREADS" --out "$out/selected"
```

These commands assume the mapping file order with `SNP` first. Use a fresh output directory. When signals span multiple chromosomes, provide one chromosome per interaction run and specify the test families before fitting.

## Within-family association

```bash
Rscript within_family.R "$cohort" "$markers" "$out/selected.traw" "$out/family.tsv" 10000 20260828

# Optional genome-wide screen with ordinary standard errors
Rscript family_screen.R "$panel" "$cohort" "$out/screen"
```

Both scripts exclude fish without known mating groups or dams and remove singleton groups. For the selected markers, the script centers each phenotype, dosage, sex and platform within mating group, then projects out within-group sex and platform differences. A missing genotype contributes zero to the centered dosage. The observed call count and ALT frequency exclude missing genotypes.

`family.tsv` gives effects in original trait units per ALT copy. The main CR1 sandwich standard error clusters by dam. The sensitivity analysis clusters by mating group. Both use the corresponding cluster count minus one for the reference t distribution. Freedman–Lane permutations shuffle reduced-model residuals within mating groups, then refit the nuisance effects. Tests use the absolute dam-clustered t statistic. Each trait has its own maxT distribution over the supplied markers. Keep the full discovery set in the input for the intended multiplicity correction.

The optional screen uses family indicators, sex and platform in PLINK 2. Its `summary.tsv` reports inflation, valid tests and threshold counts using the number of reported markers as the denominator.

## Regional GREML

```bash
bash partition.sh "$panel" "$map" 6 13184687 14371894 "$out/partition"
```

This stage takes the full filtered panel, splits its markers using one-based inclusive bounds, then builds both GRMs on that panel. GCTA fits the phenotyped subset with the combined scan's discrete covariates and PCs. The script tests the first component with GCTA's constrained likelihood-ratio test and checks the reduced likelihood against a separate rest-only fit. `partition.tsv` includes each component divided by phenotypic variance, the interval's share of total SNP variance and its enrichment relative to the fraction of markers. Estimates for a discovery-selected interval describe that cohort.

## SNP-by-sex interaction

```bash
Rscript interaction.R "$cohort" "$markers" "$out/selected.traw" "$map/pc.eigenvec" \
    "$map/chr6/background" "$out/design.tsv" --check
Rscript interaction.R "$cohort" "$markers" "$out/selected.traw" "$map/pc.eigenvec" \
    "$map/chr6/background" "$out/interaction.tsv"
```

The first command checks sample alignment, the GRM, fixed-effect rank, genotype counts and the planned test set without fitting models. The specified PC file supplies all five PCs for the fit, even when the cohort table also contains PC columns. The PC file is headerless with `FID IID PC1 ... PC5`. Supply the prefix for GCTA's `.grm.gz` lower triangle and `.grm.id`. Centering or pairwise missingness can leave a non-positive-definite GRM. If its Cholesky decomposition fails, the script adds the same constant 1/N to every entry and records it in `GRM_intercept_shift`. This changes only the fixed-intercept direction. Every REML error contrast sums to zero, so the contrast covariance and SNP slopes are unchanged. A second Cholesky failure stops the analysis.

The fixed effects are platform, five PCs, ALT count, sex and ALT count × sex. A common additive variance multiplies the chromosome-excluded GRM. `complete` with sex-specific residual variances (`het`) gives the primary fits. The other fits use a common residual variance (`hom`) or replace missing calls by the rounded pooled mean. All MAC and called-sample columns refer to observed genotypes within each sex. `N_fit` gives the model sample size.

`beta_int` estimates the ZW minus ZZ effect per ALT copy. Intervals and two-sided P values use Wald normal approximations. Inspect `boundary` and model logs before interpreting results. The script applies Holm correction within each combination of residual structure, missing-data method and test family. For eight discovery markers and two distinct leads, the families comprise four raw lead tests, twelve other raw tests and eight lead scale checks across log10 and within-sex z scores. The latter use the full cohort's sex-specific means and sample standard deviations before marker-wise exclusion. Log10 checks require positive phenotypes.

## Try the mapping demo

After running `demo.py` in the mapping module, these commands use its two simulated chromosome 2 leads. Artificial groups of eight samples exercise family indexing only. Use recorded mating pairs for inference.

```bash
set -euo pipefail
demo=../../results/mapping-demo
map="$demo/pooled"
out="$demo/regional"
mkdir "$out"
awk -F '\t' -v OFS='\t' 'NR==1 {print $1,$2,$3,$4,$5,$6,"Family","Dam"; next}
  {print $1,$2,$3,$4,$5,$6,int((NR-2)/8)+1,int((NR-2)/16)+1}' "$demo/cohort.tsv" > "$out/cohort.tsv"
awk -F '\t' 'NR==1 || $2==2' "$map/discovery.tsv" > "$out/markers.tsv"
awk -F '\t' 'NR>1 {print $1}' "$out/markers.tsv" > "$out/ids.txt"
plink2 --bfile "$demo/panel" --extract "$out/ids.txt" --export Av --threads 1 --out "$out/selected"
Rscript within_family.R "$out/cohort.tsv" "$out/markers.tsv" "$out/selected.traw" "$out/family.tsv" 100
Rscript interaction.R "$out/cohort.tsv" "$out/markers.tsv" "$out/selected.traw" \
    "$map/pc.eigenvec" "$map/chr2/background" "$out/design.tsv" --check
AUTOSOMES=$(cat "$map/autosomes.txt") bash partition.sh "$demo/panel" "$map" 2 1600000 1800000 "$out/partition"
```
