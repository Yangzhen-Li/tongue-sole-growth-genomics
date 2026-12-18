# Parentage assignment

Check that `plink --version` starts with `PLINK v1.9`. Some systems install PuTTY under the same command name. For PLINK 2 steps, check `plink2 --version` and use a6.9LM or later.

The shared growth data include pedigree records and offspring genotypes. Use the Sire and Dam columns in `02_Phenotype/phenotype.tsv` directly for prediction. Assignment with APIS also requires genotypes for candidate parents. The pedigree includes the 162 parents represented in recorded crosses. The shared data archive omits the candidate-parent genotypes.

## Prepare the assignment panel

Start with a coordinate-sorted autosomal PLINK panel containing all candidate sires, dams and offspring. Use unique sample and variant IDs. Run the commands from `genomic-prediction/parentage` with PLINK 2, PLINK 1.9, Python 3 and R with APIS 2.0.8.

```bash
plink2 --bfile population --max-alleles 2 --snps-only just-acgt \
  --maf 0.30 --geno 0.02 --make-bed --out base
plink2 --bfile base --indep-pairwise 50 5 0.2 --out ld
plink2 --bfile base --extract ld.prune.in --make-bed --out pruned
python3 select_markers.py pruned.bim selected.ids --autosomes 20 --per-chromosome 1000
plink --bfile pruned --extract selected.ids --recode A --out panel
Rscript assign.R panel.raw roles.tsv assignments
```

The tongue sole panel had 104,951 SNPs after LD pruning with PLINK 2.0 a6.9LM. The selection step sampled 1,000 ordered SNP ranks per chromosome, including both endpoints, for a total of 20,000 markers. The ranks are evenly spaced in the ordered list. Their physical spacing depends on marker density. Adapt the chromosome count and target size to the available data. If a reviewed assignment panel is available, use its variant IDs directly.

## Assign offspring

Supply a tab-separated file with columns `IID` and `Role`, one row per individual. Role is one of `offspring`, `sire` and `dam`. The dosage input uses PLINK 1.9 additive coding. The script maps 0, 1 and 2 to A/A, A/B and B/B consistently for all individuals. Missing calls are coded NA/NA. The default is one thread. Set `THREADS` to use additional cores.

The script runs diploid APIS using the Mendelian method with an assumed genotyping error rate of 0.05. It verifies one result per offspring and checks each reported parent against its candidate group. Inspect `assignment.rds` and `pedigree.tsv` before merging with earlier generations. APIS reports unassigned parents as `NA`. After review, encode unknown parents as `0` for the prediction table and join by offspring ID. The study also reviewed ambiguous assignments using genetic distances.
