# ============================================================================
# 03_train_classifier.R
#
# Train a multinomial elastic net CMS classifier on ComBat corrected TCGA
# methylation data. Uses alpha = 0.6, CMS3 class weight 1.25, and an 80/20
# train/test split stratified by CMS. Saves the fit for downstream evaluation.
#
# Inputs:  data/combat_output.RData       ComBat corrected TCGA matrix
#          data/tcga_ssp_labels.csv       CMS SSP labels
# Outputs: data/best_expanded_model.RData Trained cv.glmnet object + split indices
# ============================================================================

suppressMessages({
  library(glmnet)
})

load("data/combat_output.RData")  # tcga_combat_expanded

labels <- read.csv("data/tcga_ssp_labels.csv", stringsAsFactors = FALSE)

# Transpose so rows are samples
X_tcga <- t(as.matrix(tcga_combat_expanded))

# TCGA column names are full 28 char barcodes; strip to 12 char patient ID
rownames(X_tcga) <- substr(rownames(X_tcga), 1, 12)
y_tcga <- labels$CMS_SSP[match(rownames(X_tcga), labels$patient_id)]

# Drop unlabeled samples
keep <- !is.na(y_tcga)
X_tcga <- X_tcga[keep, ]
y_tcga <- factor(y_tcga[keep], levels = c("CMS1", "CMS2", "CMS3", "CMS4"))

cat("Training set size:", nrow(X_tcga), "samples,", ncol(X_tcga), "CpGs\n")
cat("Label distribution:\n"); print(table(y_tcga))

# ---------- Train / test split (80 / 20, stratified) ----------------------

set.seed(42)
test_idx <- unlist(lapply(levels(y_tcga), function(cls) {
  cls_idx <- which(y_tcga == cls)
  sample(cls_idx, size = round(0.20 * length(cls_idx)))
}))
train_idx <- setdiff(seq_len(nrow(X_tcga)), test_idx)

X_train_t <- X_tcga[train_idx, ]
y_train_f <- y_tcga[train_idx]
X_test_t  <- X_tcga[test_idx, ]
y_test_f  <- y_tcga[test_idx]

# ---------- Multinomial elastic net ---------------------------------------

# CMS3 upweighted to compensate for class imbalance; alpha 0.6 was selected
# by cross validated grid search over alpha in {0.3, 0.5, 0.6, 0.7}.

class_weights <- ifelse(y_train_f == "CMS3", 1.25, 1.0)

set.seed(42)
cv_fit_best_expanded <- cv.glmnet(
  X_train_t, y_train_f,
  family         = "multinomial",
  alpha          = 0.6,
  weights        = class_weights,
  nfolds         = 5,
  type.measure   = "deviance"
)

cat("Best lambda:", cv_fit_best_expanded$lambda.min, "\n")

save(cv_fit_best_expanded, X_train_t, X_test_t, y_train_f, y_test_f,
     file = "data/best_expanded_model.RData")

cat("Model saved.\n")
