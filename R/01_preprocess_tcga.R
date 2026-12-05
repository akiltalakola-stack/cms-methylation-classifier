# ============================================================================
# 01_preprocess_tcga.R
#
# Download TCGA COAD and READ methylation (Illumina 450K) and RNA-seq via
# TCGAbiolinks, then assign CMS labels using the Single Sample Predictor (SSP)
# from the CMSclassifier package.
#
# Inputs:  none (pulls from GDC)
# Outputs: data/tcga_methylation.RData       Methylation beta matrix (CpGs x samples)
#          data/tcga_ssp_labels.csv          Per sample CMS_SSP label
# ============================================================================

suppressMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(CMSclassifier)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

dir.create("data", showWarnings = FALSE)

# ---------- Methylation (450K) ---------------------------------------------

meth_query <- GDCquery(
  project       = c("TCGA-COAD", "TCGA-READ"),
  data.category = "DNA Methylation",
  platform      = "Illumina Human Methylation 450",
  data.type     = "Methylation Beta Value",
  sample.type   = "Primary Tumor"
)

GDCdownload(meth_query, method = "api", files.per.chunk = 20)
meth_se <- GDCprepare(meth_query)

# Beta matrix: rows CpGs, columns sample barcodes
meth_mat <- assay(meth_se)
save(meth_mat, file = "data/tcga_methylation.RData")

# ---------- RNA-seq for SSP labeling ---------------------------------------

rna_query <- GDCquery(
  project       = c("TCGA-COAD", "TCGA-READ"),
  data.category = "Transcriptome Profiling",
  data.type     = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type   = "Primary Tumor"
)

GDCdownload(rna_query, method = "api", files.per.chunk = 20)
rna_se <- GDCprepare(rna_query)

# Use TPM for SSP
rna_tpm <- assay(rna_se, "tpm_unstrand")

# Convert Ensembl gene IDs to Entrez for CMSclassifier
ensembl_ids <- sub("\\..*$", "", rownames(rna_tpm))
entrez_ids  <- mapIds(org.Hs.eg.db, keys = ensembl_ids,
                      column = "ENTREZID", keytype = "ENSEMBL",
                      multiVals = "first")
keep <- !is.na(entrez_ids) & !duplicated(entrez_ids)
rna_entrez <- rna_tpm[keep, ]
rownames(rna_entrez) <- entrez_ids[keep]

# ---------- SSP labeling ---------------------------------------------------

ssp <- classifyCMS(rna_entrez, method = "SSP")
labels <- data.frame(
  Sample     = colnames(rna_entrez),
  CMS_SSP    = ssp$predictedCMS$SSP,
  patient_id = substr(colnames(rna_entrez), 1, 12),
  stringsAsFactors = FALSE
)

write.csv(labels, "data/tcga_ssp_labels.csv", row.names = FALSE)

cat("TCGA preprocessing complete.\n")
cat("Methylation samples:", ncol(meth_mat), "\n")
cat("SSP labels assigned:", sum(!is.na(labels$CMS_SSP)), "\n")
cat("Label distribution:\n"); print(table(labels$CMS_SSP, useNA = "ifany"))
