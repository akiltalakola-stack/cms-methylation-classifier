# CMS Methylation Classifier

![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)
![R](https://img.shields.io/badge/R-%E2%89%A54.3-276DC3?logo=r)
![Status: Preprint in prep](https://img.shields.io/badge/status-preprint%20in%20prep-orange)
![Submitted: DDW 2027](https://img.shields.io/badge/submitted-DDW%202027-informational)
![Submitted: ESRF 2027](https://img.shields.io/badge/submitted-ESRF%202027-informational)

A DNA methylation based classifier for the four Consensus Molecular Subtypes (CMS1 through CMS4) of colorectal cancer. Built on TCGA data (COAD and READ, n=318), validated externally on the Colonomics cohort (n=76).

The classifier addresses a gap in prior methylation based CMS classification: Van den Berg et al. (2021) reported 46.7% CMS4 sensitivity, concluding that methylation could not reliably distinguish the subtype where accurate classification matters most. This classifier reaches **71.4% CMS4 sensitivity on held-out TCGA** and **75.0% on external Colonomics**, both exceeding the 70% clinical biomarker sensitivity threshold.

## Why methylation

RNA based CMS classification (CMSclassifier) is the current standard, but RNA degrades in formalin fixed paraffin embedded (FFPE) tissue, the universal clinical sample. DNA methylation is stable in FFPE for years, making a methylation based classifier a viable path to CMS subtyping in routine pathology.

## Results

### Sensitivity and specificity

![Sensitivity and specificity by cohort](figures/metrics_bars.png)

Dashed line: 70% clinical biomarker threshold. CMS4 clears the threshold on both cohorts.

### ROC curves

![ROC curves by CMS class](figures/roc_curves.png)

One vs rest ROC curves for each CMS class. AUC values are shown in the legend.

### Confusion matrices

<p align="center">
  <img src="figures/confusion_tcga.png" width="48%" alt="TCGA confusion matrix" />
  <img src="figures/confusion_colonomics.png" width="48%" alt="Colonomics confusion matrix" />
</p>

### Predicted probability heatmap

![Per sample predicted probabilities](figures/probability_heatmap.png)

Each column is a TCGA test sample. Rows are the four CMS classes. Darker = higher predicted probability. Samples are ordered by true CMS label with true vs predicted shown as the top annotations, so misclassifications are visible.

### Top discriminative CpGs by class

![Top CpGs heatmap](figures/top_cpgs_heatmap.png)

Methylation values of the top 10 discriminative CpGs per CMS class across TCGA test samples, grouped by true CMS label. Block structure along the diagonal indicates each subtype's CpGs separate samples by class.


### Demographic subset analysis (supplementary)

![White-only vs full training comparison](figures/subset_to_white_comparison.png)

TCGA is multi-racial; Colonomics is a European cohort. I tested whether training on white-only TCGA patients would improve external generalization. Overall Colonomics accuracy improves (77.6% to 81.6%) and CMS1 and CMS2 sensitivities rise, but CMS4 sensitivity drops below the 70% clinical biomarker threshold. The full multi-racial training set remains optimal for CMS4 identification. See [`docs/results.md`](docs/results.md) for the full table.

### Per class metrics tables

TCGA held-out test set (n=64), overall accuracy 89.1%:

| CMS  | Sensitivity | Specificity | PPV   |
|------|-------------|-------------|-------|
| CMS1 | 80.0%       | 98.1%       | 88.9% |
| CMS2 | 94.7%       | 88.5%       | 92.3% |
| CMS3 | 88.9%       | 98.2%       | 88.9% |
| CMS4 | 71.4%       | 96.5%       | 71.4% |

Colonomics external validation (n=76), overall accuracy 77.6%:

| CMS  | Sensitivity | Specificity | PPV    |
|------|-------------|-------------|--------|
| CMS1 | 66.7%       | 98.6%       | 66.7%  |
| CMS2 | 76.7%       | 87.5%       | 95.8%  |
| CMS3 | 100.0%      | 90.1%       | 41.7%  |
| CMS4 | 75.0%       | 89.7%       | 46.2%  |

## Methods overview

- **Training cohort:** 318 TCGA COAD and READ tumors with Illumina 450K methylation profiles
- **Labels:** CMS assigned via the Single Sample Predictor (SSP) method from CMSclassifier
- **Batch correction:** ComBat (sva package) applied across TCGA and Colonomics to enable cross cohort generalization
- **Model:** Multinomial elastic net regression (glmnet, alpha=0.6, CMS3 class weight 1.25)
- **Split:** 80% train, 20% held-out test (n=64), stratified by CMS
- **External validation:** Colonomics cohort (n=76 colon tumors)

See [`docs/methods.md`](docs/methods.md) for the full pipeline.

## Discriminative CpGs

Top discriminative CpGs by class map to genes consistent with established CMS biology:

- **CMS1 (MSI/immune):** CDH13, ZBTB46 (dendritic cell marker)
- **CMS2 (WNT/MYC):** VAV2, NME2 (MYC pathway regulator), SLC1A5
- **CMS3 (metabolic):** AKAP2, PRKAR1B (both PKA signaling), AMBRA1
- **CMS4 (mesenchymal/EMT):** SKI, SERPINB5 (invasion/EMT regulators)

## Repo structure

```
R/                           Analysis scripts, numbered in order of execution
  01_preprocess_tcga.R       Pull TCGA data via TCGAbiolinks, run SSP labeling
  02_combat_integration.R    ComBat batch correction with Colonomics
  03_train_classifier.R      Multinomial elastic net training
  04_evaluate.R              Sensitivity, specificity, PPV per class
  05_top_cpgs.R              Top discriminative CpGs with gene annotation
  06_figures.R               Confusion matrices and metrics bar chart
  07_roc_curves.R            One vs rest ROC curves with AUC
  08_top_cpgs_heatmap.R      Top CpGs x samples heatmap
  09_probability_heatmap.R   Per sample predicted probability heatmap
  10_subset_to_white.R       Supplementary demographic subset analysis

docs/                        Methodology and results
  methods.md                 Full pipeline documentation
  results.md                 Complete per cohort results tables

figures/                     Generated figures (PNG)
example_output/              Example console outputs
```

## Requirements

- R >= 4.3
- Bioconductor: `TCGAbiolinks`, `CMSclassifier`, `sva`, `IlluminaHumanMethylation450kanno.ilmn12.hg19`
- CRAN: `glmnet`, `data.table`, `ggplot2`, `pROC`, `pheatmap`

Install:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("TCGAbiolinks", "sva",
                       "IlluminaHumanMethylation450kanno.ilmn12.hg19"))
install.packages(c("glmnet", "data.table", "ggplot2", "pROC", "pheatmap"))
# CMSclassifier is on GitHub
devtools::install_github("Sage-Bionetworks/CMSclassifier")
```

## Data access

Raw data is publicly available:
- TCGA COAD and READ methylation (Illumina 450K): via TCGAbiolinks, GDC portal
- Colonomics methylation: GEO accession GSE48684

No data is included in this repository.

## Citation

See [`CITATION.cff`](CITATION.cff). This work has been submitted to:
- DDW (Digestive Disease Week) 2027
- ESRF (Eastern Atlantic Student Research Forum) 2027

## Author

Akil Talakola  
Fels Cancer Institute for Personalized Medicine  
Lewis Katz School of Medicine, Temple University  
Advised by Ivy Tran, Zachary Reichenbach, and Dr. Jayashri Ghosh

## License

MIT License, see [LICENSE](LICENSE).
