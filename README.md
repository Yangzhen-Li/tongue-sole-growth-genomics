# Growth genetics in Chinese tongue sole

**Yangzhen Li**

How many markers are needed to predict growth in a breeding population? Which genomic regions contribute to body weight and body length, and what does tissue expression add to the genetic evidence?

This repository brings together the analyses we used to study growth in Chinese tongue sole (*Cynoglossus semilaevis*). We combined targeted sequencing and whole-genome sequencing to build a dense autosomal panel, evaluated genomic prediction across marker densities and families, and investigated a shared growth region on chromosome 6.

The scripts are organized by research question. You can run a single module with your own data or follow the workflow across both studies. The examples generate synthetic data. Individual genotypes, pedigrees, phenotypes and sequencing reads from the breeding population are excluded.

## Analyses

### Genotype imputation and genomic prediction for growth traits in tongue sole

We used 102 offspring genotyped on both platforms to evaluate imputation. For prediction, we compared pedigree and genomic models in 1,222 offspring. Random cross-validation and withholding full-sib families answer different questions about how prediction transfers across relatives.

| Module | Main analyses |
|---|---|
| [Imputation and validation](genomic-prediction/imputation/README.md) | Panel QC, chromosome-wise Beagle imputation, concordance, dosage r², reference size and composition, relatedness |
| [Parentage](genomic-prediction/parentage/README.md) | LD pruning and diploid parentage assignment with APIS |
| [Genetic parameters and prediction](genomic-prediction/prediction/README.md) | Marker panels from 500 to 100,000 SNPs, ABLUP and GBLUP, heritability, genetic correlations, sex-limited models and repeated cross-validation |

### Statistical dissection of the genomic architecture of growth traits in tongue sole

We mapped body weight (BW) and body length (BL) in the 1,214 offspring retained for GWAS. We then examined the chromosome 6 association within families, estimated its contribution to SNP variance and compared tissue expression in a separate group of animals ranked by predicted BW.

| Module | Main analyses |
|---|---|
| [Association mapping](growth-architecture/mapping/README.md) | LOCO GWAS, stratified scans, LD-adjusted thresholds, COJO, reciprocal conditioning, GLS–SuSiE and fastBAT |
| [Regional analyses](growth-architecture/regional/README.md) | Within-family tests, blocked permutations, two-component GREML and SNP-by-sex interaction |
| [Expression](growth-architecture/expression/README.md) | Indirect GBLUP, paired-end RNA-seq processing, tissue-specific DESeq2 contrasts and directional GO and KEGG enrichment |

## Try an example

Check that `plink --version` starts with `PLINK v1.9`. Some systems install PuTTY under the same command name. For PLINK 2 steps, check `plink2 --version` and use a6.9LM or later. The PLINK 2 export of allele counts requires support for `--export Av`.

From the repository root, choose one example. Each writes to a new directory. The module guides describe the required software and inputs.

```bash
# Two assays, held-out validation and construction of the prediction panels
python3 tests/demo_panels.py results/panels-demo

# ABLUP and GBLUP with reduced cross-validation settings
(
  cd genomic-prediction/prediction
  Rscript simulate.R demo
  DENSITIES=220 PANEL_REPS=2 CV_REPEATS=2 CV_FOLDS=3 \
    Rscript panels.R demo/traits.tsv demo/full demo/scaffold demo/work
  Rscript models.R demo/work
  Rscript cross_validation.R demo/work
)

# Four simulated chromosomes and a shared association region
(cd growth-architecture/mapping && python3 demo.py ../../results/mapping-demo)

# Simulated liver libraries, GEBV contrasts and enrichment
Rscript tests/demo_expression.R results/expression-demo
```

The panel example checks 400 imputed variants in 12 held-out animals. The prediction example writes fold scores and individual predictions for random and family-wise partitions. The mapping example also supplies inputs for the [regional examples](growth-architecture/regional/README.md). The expression example tests all four contrasts and both enrichment directions.

## Use the shared growth dataset

Download the [shared growth dataset](https://doi.org/10.6084/m9.figshare.35370511) from Figshare and extract it under `data/` so that the panel files are in `data/Tongue_sole_growth/01_Genotype/`. Run these checks from the repository root. They read the saved validation design and expression inputs without fitting any models.

```bash
set -euo pipefail
data="$PWD/data/Tongue_sole_growth"
(
  cd genomic-prediction/prediction
  saved="$data/04_Genomic_prediction"
  SAVED_DESIGN="$saved" CHECK_ONLY=1 Rscript panels.R \
    "$data/02_Phenotype/phenotype.tsv" "$data/01_Genotype/Sole_growth_1222" \
    "$saved/Unimputed_1222" work
)
Rscript growth-architecture/expression/differential.R --check-archive \
  "$data/06_Transcriptome" results/rna-inputs
```

| Question | Where to start |
|---|---|
| How did marker density and family structure affect prediction? | [Prediction](genomic-prediction/prediction/README.md) uses the two panels, 40 recorded marker lists and both sets of validation folds for 1,222 offspring. |
| Which variants were associated with growth? | [Mapping](growth-architecture/mapping/README.md) can import the saved combined scans and REML estimates directly. To rerun the scans, use the GWAS marker list, the 1,214 GWAS records and the matching principal components for each analysis. |
| Did the associations persist within families? | [Regional tests](growth-architecture/regional/README.md) can select the eight markers from the two pooled summary files and run within-family tests without repeating the scans. The recorded permutation order is in `07_Design/permutation_order.tsv`. |
| Which genes differed between groups ranked by predicted BW? | [Expression](growth-architecture/expression/README.md) reads the gene count matrix and library metadata for 20 other fish. |

Keep the full set of 1,222 genotypes for the GWAS-filtered background matrices and fastBAT LD reference. Use the 1,214 records in `02_Phenotype/GWAS_covariates.tsv` for association. The full `phenotype.tsv` contains 1,222 offspring and flags those same 1,214 with `GWAS_included = 1`. The shared PLINK files use FID 0 and a unique IID. When starting from your own VCFs, the panel builder sets FID to IID. Match both fields to the panel in use.

The dataset supplies the processed panels and study phenotypes. Repeating imputation validation requires the paired assay calls and reference genotypes. Reconstructing the pedigree requires candidate-parent genotypes. The RNA workflow can begin with the supplied predictions and counts. Estimating new scores requires genotypes for the RNA fish. Use the recorded liver enrichment counts to recalculate the published GO and KEGG P values. Gene coordinates and new enrichment analyses require separate annotations. See each module for the required formats.

## Adapt the workflow

Use Linux, Bash, Python 3.9+ and R 4.3+ with the software for the modules you need. Keep study files outside version control. The examples below use `data/` for inputs and `results/` for outputs.

| Task | Additional software |
|---|---|
| Genotype processing | BCFtools with fill-tags, PLINK 2, Java, Beagle 5.5, Python pysam |
| Parentage and prediction | PLINK 1.9 and 2, APIS, data.table, HIBLUP (tested with 1.7.0) |
| Mapping and regional analysis | PLINK 1.9 and 2, GCTA 1.94.1, data.table, R.utils, susieR. Interaction fitting uses licensed ASReml-R 4.2 |
| RNA analysis | PLINK 1.9, GCTA, fastp, STAR, Subread featureCounts, DESeq2, clusterProfiler, data.table, GO.db and AnnotationDbi |

1. **Choose your starting point.** The imputation workflow starts from filtered VCFs. For upstream SNP calls, see [our variant calling workflow](https://github.com/Yangzhen-Li/tongue_sole_SNP_InDel_calling/). Existing PLINK panels can enter the prediction or mapping modules directly.
2. **Check identifiers.** Use stable sample IDs across platforms. Family and dam are separate pedigree fields. Use one tab-delimited row per animal in phenotype files and one row per library in RNA metadata.
3. **Match the reference.** The study used 20 autosomes from the [tongue sole T2T reference](https://doi.org/10.6084/m9.figshare.32424417). Use consistent chromosome names and allele orientation across assays. Coordinates are one-based and intervals include both endpoints. Replace the chromosome count, leads, intervals and marker densities for your population.
4. **Connect the modules.** The panel builder produces `full`, `scaffold` and `dr2` for prediction and `gwas` for mapping. In the mapping and regional examples, point `panel` to `../../results/panels/data/gwas` when using that output. The expression module can also start from a count matrix and a two-column score file.

### Gene coordinates and candidates

The shared [gene extractor](shared/genes.py) reads GFF3 gene records and a headerless, tab-separated chromosome map. The map connects the annotation sequence IDs to the numeric autosomes used in PLINK. Include only the chromosomes you intend to analyse.

```bash
# Example for the 20 HapA autosomes in the tongue sole annotation
mkdir -p results
for i in {1..20}; do printf 'chr%02dA\t%d\n' "$i" "$i"; done > results/chromosomes.tsv
python3 shared/genes.py data/genes.gff3 results/chromosomes.tsv results/genes \
    --interval 6 13184687 14371894
```

Use `results/genes/genes.txt` as the genome-wide fastBAT input and `results/genes/candidates.txt` to extract expression results for genes overlapping the interval. The two lead coordinates define a positional interval. Fine-mapping reports credible sets separately.

## Reuse

The code in this repository is available under the [MIT License](LICENSE). See [CITATION.cff](CITATION.cff) for the software citation. The license covers the code only. Obtain HIBLUP, ASReml-R, Beagle and other external software separately under their respective terms. Record software versions, the reference assembly, input filters, sample sets and database releases alongside your results. When using these workflows, please cite the relevant study and the software used in your analysis.
