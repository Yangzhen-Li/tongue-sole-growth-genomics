# Pedigree and genomic prediction for growth

Compare breeding values from pedigree (ABLUP) and genomic (GBLUP) relationships. The analysis uses body weight (BW) and body length (BL) in the same offspring. Marker subsets come from a directly genotyped scaffold. The full panel combines directly genotyped and imputed animals.

## Try the example

Run these commands from `genomic-prediction/prediction` with R, the R package `data.table`, PLINK 2 (`plink2`) and HIBLUP (`hiblup`) on your PATH. The example was tested with R 4.5.3, data.table 1.17.8, PLINK 2.0 a6.9LM and HIBLUP 1.7.0 on Linux. Install the external programs separately under their respective terms. Run `plink2 --version` to check for PLINK 2.0 a6.9LM or newer. This module only uses PLINK 2.

We used HIBLUP 1.6.0 for the original relationship matrices, genetic parameters and random cross-validation. We used 1.7.0 for the sex-limited bivariate models, the family-wise comparison across densities and the DR2 sensitivity analysis.

```sh
Rscript simulate.R demo
DENSITIES=220 PANEL_REPS=2 CV_REPEATS=2 CV_FOLDS=3 \
  Rscript panels.R demo/traits.tsv demo/full demo/scaffold demo/work
Rscript models.R demo/work
Rscript cross_validation.R demo/work
```

The example simulates 420 offspring from 42 full-sib families, with two sires per dam. Both marker panels contain simulated hard calls. This demonstrates prediction and the two validation schemes without running imputation. Inspect `demo/work/cv_family/summary.tsv` and `demo/work/cv_random/summary.tsv`.

## Use the shared growth data

The prediction cohort contains all 1,222 offspring. From `genomic-prediction/prediction`, set `data` to the extracted `Tongue_sole_growth` directory. Run this check first with the default density and validation settings.

```bash
data=../../data/Tongue_sole_growth
saved="$data/04_Genomic_prediction"
traits="$data/02_Phenotype/phenotype.tsv"
full="$data/01_Genotype/Sole_growth_1222"
direct="$saved/Unimputed_1222"
SAVED_DESIGN="$saved" CHECK_ONLY=1 Rscript panels.R "$traits" "$full" "$direct" work
```

This reads both FAM and BIM pairs, checks BED format and size, and verifies the 40 lists and 24,440 assignments across both validation schemes. The check ends before creating output or fitting any models. For the full analysis, keep the same shell variables and run the following commands on suitable compute resources.

```bash
SAVED_DESIGN="$saved" Rscript panels.R "$traits" "$full" "$direct" work
Rscript models.R work
Rscript cross_validation.R work
```

The two validation schemes together require 8,400 single-trait fits. The direct-call scaffold retains missing genotypes. Use its BED/BIM/FAM files for the density series. The 5,600,252-SNP panel is the full-panel comparison. The optional DR2-only comparison requires an additional panel with its own site list. The GWAS filter also applies a minor-allele frequency cutoff and retains a different set of markers.

With `SAVED_DESIGN`, the program matches `folds_random.csv` and `folds_family.csv` by offspring ID and reads `SNP_density_panels/even_<size>.rep<subset>.snplist` by marker ID. The fold tables must contain `ID` and `rep1` through `rep10` for the default design. Invalid or missing lists, incomplete partitions and split families in family-wise validation stop the run. Without this setting, the script generates partitions and marker lists. Regenerating folds from a reordered phenotype table can change the validation sets even with the same random seeds.

## Use your own data

Supply a tab-delimited file with one complete record per offspring. The following lines illustrate the columns.

```text
ID	Sex	BW	BL	Sire	Dam
fish0001	1	104.3	22.8	P1	Q1
fish0002	2	152.2	28.5	P1	Q1
fish0011	1	99.7	22.1	P2	Q1
```

- Use unique identifiers without whitespace. Sex codes are 1 for male and 2 for female. Both traits must be positive for the log-scale models.
- The model takes one generation of offspring and their recorded parents. Parents enter as unrelated founders. Use `0` for an unknown parent. A record lacking either parent receives its own validation group. Supply complete parent pairs when full-sib exclusion is essential. For a deeper pedigree, replace the pedigree construction in `panels.R` and retain explicit full-sib grouping for the focal generation.
- Provide PLINK prefixes without `.bed`, `.bim` or `.fam`. Each panel must contain the same unique IIDs as the table. Use biallelic autosomal SNPs with unique variant IDs, consistent allele definitions and numeric chromosome codes. The tongue sole analysis used chromosomes 1–20.
- `full` is the primary dense panel. `scaffold` contains direct calls shared across genotyping platforms, with MAF ≥ 0.01 and genotype call rate ≥ 0.95 in the study. The optional last prefix `dr2` repeats the full-panel analyses on sites with Beagle DR2 ≥ 0.8 in the imputed component. Apply that same site list to the directly genotyped component before merging.

```sh
export THREADS=2
Rscript panels.R data/traits.tsv data/full data/scaffold run1 data/dr2
Rscript models.R run1
Rscript cross_validation.R run1 random
Rscript cross_validation.R run1 family
```

Choose a new study directory. Each stage refuses to overwrite its output directory. `cross_validation.R` accepts `both` (default) in place of the two separate runs. For a large study, schedule these commands on suitable compute resources. With all eight densities and the optional filtered panel, the two validation schemes fit 8,600 single-trait models.

## Panel design and model outputs

Set these environment variables when running `panels.R`. The resulting `design.rds` fixes the inputs to the next two stages.

| Variable | Default | Purpose |
|---|---|---|
| AUTOSOMES | 20 | Number of autosomes |
| DENSITIES | 500,1000,2000,5000,10000,20000,50000,100000 | Comma-separated subset sizes up to the scaffold size |
| PANEL_REPS | 5 | Marker subsets per density |
| CV_REPEATS | 10 | Number of repeats per validation scheme |
| CV_FOLDS | 5 | Folds per partition |
| THREADS | 1 | Threads per external call, set for each stage |
| SAVED_DESIGN | unset | Directory containing the marker lists and both fold files |
| CHECK_ONLY | 0 | Set to 1 to check inputs and design without running HIBLUP |

1. **Relationships.** For newly generated subsets, each chromosome receives a quota proportional to its scaffold SNP count using largest remainders. Within each chromosome, sort by physical position, divide the ordered markers into contiguous blocks of similar marker count, and draw one SNP per block. This gives approximately even genomic coverage where marker spacing is regular. HIBLUP builds additive pedigree and genomic relationships with `--make-xrm`. The unfiltered full panel uses blocks of 20,000 markers. Other panels use the default block size. Marker lists, panel names and fold assignments are retained.
2. **Genetic parameters.** `models.R` fits average-information REML models. Pooled models include sex as a fixed effect. `models/univariate.tsv` reports additive and residual variance and heritability by panel. `heritability_by_density.tsv` separates model SE from variation between marker subsets. Within-sex fits omit the sex effect. `bivariate.tsv` includes paired BW and BL and sex-limited models. For the latter, each offspring contributes to one trait column only. HIBLUP automatically sets residual covariance to zero for these disjoint records, and additive genetic correlations are estimated on the raw and log10 scales using pedigree and unfiltered dense relationships. The filtered panel covers pooled and within-sex heritability, paired BW–BL correlation and prediction.
3. **Prediction.** In the generated design, random folds balance animals. Family folds assign each shuffled full-sib group to the lightest fold. Half-sibs may remain across folds. Traits and panels share assignments within each scheme. Validation phenotypes are masked for every model. Sex-specific training means are applied to validation observations. Model logs and one held-out record per animal, trait, partition and panel are retained.
4. **Interpretation.** Each fold reports predictive ability (Pearson correlation of held-out EBV and phenotype residual), a descriptive scaled metric (ability divided by the square root of full-cohort pedigree heritability for that trait), and calibration slope (phenotype residual on EBV). Full-cohort heritability is common to all panels and the scaled value can exceed one. Examine the unscaled ability as well. Fold means receive equal weight. For random validation, SEs across marker subsets summarize replicated densities. Single panels use the repeated partitions. This also provides a slope SE for single panels. Family validation averages marker subsets within each partition before calculating SEs across partitions. These SEs describe sensitivity to the design within a cohort.

Inspect convergence, variance boundaries and relationship support in the saved logs. The scripts stop on missing or duplicate identifiers, unconfirmed convergence, incomplete predictions or undefined correlations. A family holdout can yield identical pedigree predictions when held-out animals have no recorded relatives in training. In that case the correlation is undefined. Keep generated directories private because they contain genotypes, pedigree, phenotypes and breeding values.
