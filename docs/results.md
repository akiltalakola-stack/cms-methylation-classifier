# Results

Full per class, per cohort performance of the CMS methylation classifier.

## TCGA held out test set (n = 64)

Overall accuracy: 89.1% (57/64)

| CMS  | Sens  | n (correct/total) | Spec  | n (correct/total) | PPV   |
|------|-------|-------------------|-------|-------------------|-------|
| CMS1 | 80.0% | 8/10              | 98.1% | 53/54             | 88.9% |
| CMS2 | 94.7% | 36/38             | 88.5% | 23/26             | 92.3% |
| CMS3 | 88.9% | 8/9               | 98.2% | 54/55             | 88.9% |
| CMS4 | 71.4% | 5/7               | 96.5% | 55/57             | 71.4% |

## Colonomics external validation (n = 76)

Overall accuracy: 77.6% (59/76)

| CMS  | Sens   | n (correct/total) | Spec  | n (correct/total) | PPV    |
|------|--------|-------------------|-------|-------------------|--------|
| CMS1 | 66.7%  | 2/3               | 98.6% | 72/73             | 66.7%  |
| CMS2 | 76.7%  | 46/60             | 87.5% | 14/16             | 95.8%  |
| CMS3 | 100.0% | 5/5               | 90.1% | 64/71             | 41.7%  |
| CMS4 | 75.0%  | 6/8               | 89.7% | 61/68             | 46.2%  |

## Comparison to prior work

Van den Berg et al. 2021 reported a methylation based CMS classifier with:
- Overall accuracy: 87.9%
- CMS4 sensitivity: 46.7% (7/15)

This classifier matches the overall accuracy on TCGA (89.1%) and significantly improves CMS4 sensitivity (71.4% TCGA, 75.0% Colonomics), clearing the 70% clinical biomarker sensitivity threshold on both cohorts.

## Top discriminative CpGs by class

See `R/05_top_cpgs.R` output for full list. Headline signals:

- CMS1: CDH13 (hypermethylation marker in CRC), ZBTB46 (dendritic cell marker)
- CMS2: VAV2 (WNT), NME2 (MYC pathway), SLC1A5 (MYC driven metabolism)
- CMS3: AKAP2, PRKAR1B (PKA signaling), AMBRA1 (autophagy)
- CMS4: SKI (TGF-beta), SERPINB5 / maspin (EMT, invasion)

## Supplementary: demographic subset analysis

To test whether cross-cohort generalization is driven by demographic matching between the training and external cohorts (TCGA includes multiple self-reported racial groups; Colonomics is a European cohort), I retrained the classifier using only white-identified TCGA patients (n=180) with the same hyperparameters and tested on the same held-out TCGA samples and Colonomics cohort.

| Metric                 | White-only training (n=180) | Full training (n=254) |
|------------------------|------------------------------|-----------------------|
| TCGA test overall      | 85.9%                        | **89.1%**             |
| TCGA CMS4 sensitivity  | 57.1%                        | **71.4%**             |
| Colonomics overall     | **81.6%**                    | 77.6%                 |
| Colonomics CMS1 sens   | **100.0%**                   | 66.7%                 |
| Colonomics CMS2 sens   | **83.3%**                    | 76.7%                 |
| Colonomics CMS3 sens   | 100.0%                       | 100.0%                |
| Colonomics CMS4 sens   | 50.0%                        | **75.0%**             |

**Interpretation:** training on white-only TCGA improves overall Colonomics accuracy and sensitivity for CMS1 and CMS2, consistent with demographic matching to a European external cohort. However, CMS4 sensitivity on Colonomics drops below the 70% clinical biomarker threshold, indicating that for the clinically most important subtype, training sample size outweighs demographic matching. The full multi-racial training set remains optimal for CMS4 identification.
