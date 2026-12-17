# Genotype imputation and validation

Run the commands in this directory. Use Python 3.9 or later, pysam, BCFtools with the fill-tags plugin, PLINK 2, Java and Beagle 5.5. The default executable is `beagle`. To use a local JAR, set `BEAGLE_JAR` and optionally `JAVA_HEAP` (default 4g). BCFtools must be able to read indexed, coordinate-sorted VCFs.

Check `plink2 --version` before running these commands. Use PLINK 2.0 a6.9LM or a later build. For steps elsewhere in the repository that use PLINK 1.9, confirm that `plink --version` starts with `PLINK v1.9`. Some systems install a PuTTY client under the same name.

## 1. Set up the two assays

Start with filtered SNP calls from the same reference assembly. Align sample identifiers across assays first. Retain one biallelic SNP per position and use the same reference and alternate allele order. Number autosomes consecutively from 1. Supply `--autosomes N` to qc, impute, build and combine for a species with a different number. Each output directory must be new. The script writes temporary files next to the requested directory and moves the completed results into place only after the step succeeds.

```bash
set -euo pipefail
input=../../data
work=../../results/panels
mkdir -p "$work"
python3 panels.py qc --wgs "$input/wgs.vcf.gz" --capture "$input/capture.vcf.gz" --out "$work/qc"

python3 panels.py split --wgs "$work/qc/wgs.vcf.gz" --capture "$work/qc/capture.vcf.gz" \
    --validation "$input/validation.ids" --direct "$input/direct.ids" \
    --targets "$input/targets.ids" --out "$work/sets"
```

For both assays the PLINK filters require MAF ≥ 0.01. WGS samples must have a call rate ≥ 90%. Site call rates are ≥ 98% in WGS and ≥ 95% in capture. The split reads three headerless files with one IID per line.

| File | Role | Study size |
|---|---|---:|
| validation.ids | Dual-assay offspring held out of the validation reference | 102 |
| direct.ids | WGS offspring in the growth cohort, including the validation animals | 491 |
| targets.ids | Capture-only growth cohort offspring with phenotype records | 731 |

The study used 675 WGS animals including 184 parents. The validation reference contained 573 animals. The truth file retains allele frequencies computed in the full WGS panel before subsetting. WGS calls serve as the comparison assay. Both discovery and initial site selection included the validation animals.

## 2. Validate and impute

```bash
python3 panels.py impute --reference "$work/sets/reference.vcf.gz" \
    --target "$work/sets/validation.vcf.gz" --out "$work/validation"
python3 accuracy.py "$work/validation/imputed.vcf.gz" "$work/sets/truth.vcf.gz" "$work/accuracy"

python3 panels.py impute --reference "$work/qc/wgs.vcf.gz" \
    --target "$work/sets/targets.vcf.gz" --out "$work/production"
python3 panels.py build --imputed "$work/production/imputed.vcf.gz" \
    --direct "$work/sets/direct.vcf.gz" --targets "$work/sets/targets.vcf.gz" --out "$work/data"
```

Each chromosome runs in two steps. Beagle phases the reference with imputation disabled, then imputes the targets with genotype probabilities. The target and reference sample sets must be disjoint. Adjust `--threads` (default 2) and Java memory for the cohort. Allow space for temporary VCFs and merged genotype panels.

The build step compares complete allele keys before merging. It writes PLINK BED/BIM/FAM prefixes with FID equal to IID and variant IDs of the form `CHROM:POS:REF:ALT`.

| Prefix | Genotypes | Analysis |
|---|---|---|
| full | Direct WGS and imputed target calls | Primary high-density prediction |
| scaffold | Direct capture and WGS calls at matching SNPs, MAF ≥ 0.01 and call rate ≥ 95% | Reduced marker panels |
| dr2 | Full panel with Beagle DR2 ≥ 0.80 | Prediction sensitivity |
| gwas | DR2-filtered panel with MAF ≥ 0.01 and genotype call rate ≥ 95% | Association mapping and the training panel for RNA ranking |

The build step reads DR2 from the imputed target panel before merging. Sites without a valid DR2 are excluded from the filtered panels. Use `--dr2`, `--maf` and `--geno` to set minimum DR2, minimum MAF and maximum site missingness, respectively. The scaffold uses its own fixed filters. The WGS and imputed components must have identical sites in the same order. Resolve any missing, duplicate or discordant variants upstream.

## 3. Interpret validation results

`accuracy.py` aligns records by chromosome, position, REF and ALT, and samples by IID. Only variants carrying the Beagle IMP flag enter the summaries. Supply `--sites candidates.txt` with one variant ID per line for additional site-level output.

- `samples.tsv` reports hard-call matches and comparable calls for each validation animal.
- `summary.tsv` reports overall results and separate strata by WGS MAF or Beagle DR2. The suffix is the inclusive lower bound. Class counts refer to the WGS ALT count. Target AF boundary frequency refers to INFO/AF equal to 0 or 1 in the imputed panel. Its MAF median uses 0.0001 resolution.
- Hard-call concordance uses two nonmissing GTs. Empirical dosage correlation uses nonmissing WGS GT and imputed DS. Pooled r² combines site-by-animal observations. Mean site r² averages across variable sites with at least three usable pairs and variation in both measures. Quantiles report lower limits of 0.001-wide bins. Review the non-estimable counts alongside r².
- Beagle DR2 is a model estimate. Report empirical r² separately and consider reference relatedness when interpreting validation in a breeding population.

## 4. Vary reference size and composition

Keep `reference_sets.py` and `panels.py` together. Run `python3 reference_sets.py` from this directory with Python’s default import settings so it can load the neighbouring module.

```bash
python3 reference_sets.py "$work/sets/reference.ids" "$input/parents.ids" "$work/subsets"
subset=parents_234_1
python3 panels.py impute --reference "$work/sets/reference.vcf.gz" \
    --target "$work/sets/validation.vcf.gz" --keep "$work/subsets/$subset.ids" --out "$work/$subset"
python3 accuracy.py "$work/$subset/imputed.vcf.gz" "$work/sets/truth.vcf.gz" "$work/stats_$subset"
```

The example uses all 184 parents plus 50 sampled offspring. For other cohorts change the file name to one listed in `subsets/panels.tsv`. Set `--random` for random total sizes, `--offspring` for random counts added to the fixed parent set, and `--reps` for repetitions. Defaults generate 27 lists. Each imputation phases its own reference. Repeated full-size draws have identical membership. Record IMP sites and comparable calls in each run before summarizing across subsets.

## 5. Relate concordance to family representation

This step requires R and GCTA (`gcta64`). Use a PLINK parentage panel containing all validation animals and all reference animals. Construct the GRM after restricting to those animals. Supply an IID for every reference parent, even if its family label is unknown.

```bash
gcta64 --bfile "$input/parentage_wgs" --make-grm-gz --thread-num 2 --out "$work/rel"
Rscript relatedness.R "$work/accuracy/samples.tsv" "$input/quality.tsv" \
    "$work/sets/reference.ids" "$work/rel" "$work/relatedness"
```

The tab-delimited quality file needs `IID Family miss_panel het_panel`. Enter missingness and observed heterozygosity as fractions on the directly genotyped parentage panel. Use `NA` or `0` for an unknown family. Optional columns `miss_wgs het_wgs Block` enable a model including WGS metrics and a batch factor. Supply batch labels from your own records. Inspect correlations for all animals and for those with panel missingness ≤ 1%. Partial Pearson tests use the covariate matrix rank to determine degrees of freedom.
