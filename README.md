# CMS Methylation Classifier

A DNA methylation based classifier for the four Consensus Molecular Subtypes (CMS1 through CMS4) of colorectal cancer. Built on TCGA data (COAD and READ, n=318), validated externally on the Colonomics cohort (n=76).

The classifier addresses a gap in prior methylation based CMS classification: Van den Berg et al. (2021) reported 46.7% CMS4 sensitivity, concluding that methylation could not reliably distinguish the subtype where accurate classification matters most. This classifier reaches 71.4% CMS4 sensitivity on held-out TCGA and 75.0% on external Colonomics, both exceeding the 70% clinical biomarker sensitivity threshold.

## Why methylation

RNA based CMS classification (CMSclassifier) is the current standard, but RNA degrades in formalin fixed paraffin embedded (FFPE) tissue, the universal clinical sample. DNA methylation is stable in FFPE for years, making a methylation based classifier a viable path to CMS subtyping in routine pathology.

## Results summary

TCGA held-out test set (n=64):

| CMS  | Sensitivity | Specificity | PPV   |
|------|-------------|-------------|-------|
| CMS1 | 80.0%       | 98.1%       | 88.9% |
| CMS2 | 94.7%       | 88.5%       | 92.3% |
| CMS3 | 88.9%       | 98.2%       | 88.9% |
| CMS4 | 71.4%       | 96.5%       | 71.4% |

Overall accuracy: 89.1%

Colonomics external validation (n=76):

| CMS  | Sensitivity | Specificity | PPV    |
|------|-------------|-------------|--------|
| CMS1 | 66.7%       | 98.6%       | 66.7%  |
| CMS2 | 76.7%       | 87.5%       | 95.8%  |
| CMS3 | 100.0%      | 90.1%       | 41.7%  |
| CMS4 | 75.0%       | 89.7%       | 46.2%  |

Overall accuracy: 77.6%

## Methods overview

- **Training cohort:** 318 TCGA COAD and READ tumors with Illumina 450K methylation profiles
- **Labels:** CMS assigned via the Single Sample Predictor (SSP) method from CMSclassifier
- **Batch correction:** ComBat (sva package) applied across TCGA and Colonomics to enable cross cohort generalization
- **Model:** Multinomial elastic net regression (glmnet, alpha=0.6, CMS3 class weight 1.25)
- **Split:** 80% train, 20% held-out test (n=64), stratified by CMS
- **External validation:** Colonomics cohort (n=76 colon tumors)

See `docs/methods.md` for the full pipeline.

## Discriminative CpGs

Top discriminative CpGs by class map to genes consistent with established CMS biology:

- **CMS1 (MSI/immune):** CDH13, ZBTB46 (dendritic cell marker)
- **CMS2 (WNT/MYC):** VAV2, NME2 (MYC pathway regulator), SLC1A5
- **CMS3 (metabolic):** AKAP2, PRKAR1B (both PKA signaling), AMBRA1
- **CMS4 (mesenchymal/EMT):** SKI, SERPINB5 (invasion/EMT regulators)

## Repo structure

```
R/                      Analysis scripts, numbered in order of execution
  01_preprocess_tcga.R  Pull TCGA data via TCGAbiolinks, run SSP labeling
  02_combat_integration.R  ComBat batch correction with Colonomics
  03_train_classifier.R Multinomial elastic net training
  04_evaluate.R         Sensitivity, specificity, PPV per class
  05_top_cpgs.R         Top discriminative CpGs with gene annotation

docs/                   Methodology and results
  methods.md            Full pipeline documentation
  results.md            Complete per cohort results tables

example_output/         Example outputs
  sens_spec_table.md    Formatted metrics table
```

## Requirements

- R >= 4.3
- Bioconductor packages: `TCGAbiolinks`, `CMSclassifier`, `sva`, `IlluminaHumanMethylation450kanno.ilmn12.hg19`
- CRAN packages: `glmnet`, `data.table`

Install:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("TCGAbiolinks", "sva", "IlluminaHumanMethylation450kanno.ilmn12.hg19"))
install.packages(c("glmnet", "data.table"))
# CMSclassifier is on GitHub
devtools::install_github("Sage-Bionetworks/CMSclassifier")
```

## Data access

Raw data is publicly available:
- TCGA COAD and READ methylation (Illumina 450K): via TCGAbiolinks, GDC portal
- Colonomics methylation: GEO accession GSE48684

No data is included in this repository.

## Citation

This classifier is being prepared for publication. Current work has been submitted to:
- DDW (Digestive Disease Week) 2027
- ESRF (Eastern Atlantic Student Research Forum) 2027

## Author

Akil Talakola  
Fels Cancer Institute for Personalized Medicine  
Lewis Katz School of Medicine, Temple University  
Advised by Ivy Tran and Dr. Jayashri Ghosh

## License

MIT License, see LICENSE file.
