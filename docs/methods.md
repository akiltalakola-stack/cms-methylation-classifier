# Methods

Detailed methodology for the CMS methylation classifier.

## 1. Data sources

### TCGA (training and internal test)

Colon adenocarcinoma (TCGA-COAD) and rectal adenocarcinoma (TCGA-READ) primary tumor samples with both Illumina 450K methylation and RNA-seq (STAR counts) data. Pulled via TCGAbiolinks (`R/01_preprocess_tcga.R`). Final cohort after labeling: 318 tumors.

### Colonomics (external validation)

GEO accession GSE48684. 76 colon tumor samples with Illumina 450K methylation profiles. Used as an independent external validation cohort.

## 2. CMS labeling

CMS labels are assigned using the Single Sample Predictor (SSP) method from the CMSclassifier R package. SSP operates on RNA-seq expression data and assigns one of CMS1, CMS2, CMS3, CMS4, or NA (unconfident call). Samples with NA SSP labels are excluded from training and evaluation.

## 3. ComBat batch correction

TCGA methylation and Colonomics methylation are integrated using ComBat (sva package) with a shared CpG set after a variance filter (SD > 0.05) and NA removal. Batch is encoded as cohort of origin. Parametric priors are used.

Rationale: without batch correction, the TCGA-trained model generalizes poorly to Colonomics because of cohort level technical differences in array processing.

## 4. Classifier

Multinomial elastic net regression via `cv.glmnet`:

- `family = "multinomial"`
- `alpha = 0.6` (selected via 5 fold CV over alpha in {0.3, 0.5, 0.6, 0.7})
- CMS3 class weight 1.25 (compensates for CMS3 under representation)
- `nfolds = 5` for lambda selection
- `type.measure = "deviance"`
- `lambda.min` used for prediction

Train/test split: 80/20 stratified by CMS class. Test set n = 64.

## 5. Evaluation

Per-class sensitivity, specificity, and positive predictive value (PPV) are reported for both the held-out TCGA test set and the Colonomics external cohort.

The 70% sensitivity threshold is used as a clinical biomarker reference, following established clinical biomarker literature.

## 6. Benchmark comparison

Compared against Van den Berg et al. 2021 multiclass CMS classifier:

- Van den Berg overall accuracy: 87.9%
- Van den Berg CMS4 sensitivity: 46.7% (7/15)

This classifier achieves 71.4% CMS4 sensitivity on TCGA held out and 75.0% on Colonomics, both exceeding the 70% clinical biomarker sensitivity threshold.

## 7. Top CpG annotation

Top discriminative CpGs per class are extracted from the model coefficients (non zero, ranked by absolute magnitude) and annotated to nearest genes using the Illumina 450K annotation (`IlluminaHumanMethylation450kanno.ilmn12.hg19`).

Top class signals map to genes consistent with established CMS biology:

- CMS1: immune/MSI signature (CDH13, ZBTB46)
- CMS2: WNT and MYC pathway (VAV2, NME2, SLC1A5)
- CMS3: metabolic (AKAP2, PRKAR1B - PKA signaling; AMBRA1 - autophagy)
- CMS4: EMT and TGF-beta regulation (SKI, SERPINB5)
