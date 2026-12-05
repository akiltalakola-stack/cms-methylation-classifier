# ============================================================================
# 04_evaluate.R
#
# Evaluate the trained CMS classifier on the TCGA held out test set and the
# Colonomics external validation cohort. Reports sensitivity, specificity, and
# positive predictive value (PPV) for each of the four CMS classes.
#
# Inputs:  data/best_expanded_model.RData  Trained model + split
#          data/combat_output.RData         ComBat matrices
#          data/colonomics_ssp_labels.csv   Colonomics CMS labels
# Outputs: Console output + example_output/sens_spec_table.md
# ============================================================================

suppressMessages({
  library(glmnet)
})

load("data/best_expanded_model.RData")   # cv_fit_best_expanded, X_test_t, y_test_f
load("data/combat_output.RData")          # colo_combat_expanded

colo_labels <- read.csv("data/colonomics_ssp_labels.csv", stringsAsFactors = FALSE)

# ---------- Metric helper --------------------------------------------------

report_metrics <- function(pred, actual, cohort_name) {
  cat(sprintf("\n=== %s ===\n", cohort_name))
  acc <- mean(pred == actual)
  cat(sprintf("Overall accuracy: %.1f%% (%d/%d)\n",
              100 * acc, sum(pred == actual), length(actual)))

  for (cls in levels(actual)) {
    tp <- sum(pred == cls & actual == cls)
    fn <- sum(pred != cls & actual == cls)
    tn <- sum(pred != cls & actual != cls)
    fp <- sum(pred == cls & actual != cls)
    sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA
    spec <- if ((tn + fp) > 0) tn / (tn + fp) else NA
    ppv  <- if ((tp + fp) > 0) tp / (tp + fp) else NA
    cat(sprintf("  %s: Sens %.1f%% (%d/%d), Spec %.1f%% (%d/%d), PPV %.1f%%\n",
                cls, 100 * sens, tp, tp + fn,
                100 * spec, tn, tn + fp,
                100 * ppv))
  }
}

# ---------- TCGA held out --------------------------------------------------

pred_tcga <- predict(cv_fit_best_expanded, newx = X_test_t,
                     s = "lambda.min", type = "class")[, 1]
pred_tcga <- factor(pred_tcga, levels = levels(y_test_f))

report_metrics(pred_tcga, y_test_f, "TCGA held out (tuned expanded 318, 80/20)")

# ---------- Colonomics external validation --------------------------------

X_colo <- t(as.matrix(colo_combat_expanded))
y_colo <- colo_labels$CMS_SSP[match(rownames(X_colo), colo_labels$Sample)]
keep <- !is.na(y_colo)
X_colo <- X_colo[keep, ]
y_colo <- factor(y_colo[keep], levels = c("CMS1", "CMS2", "CMS3", "CMS4"))

# Align Colonomics CpG columns to training feature order
shared <- intersect(colnames(X_colo), colnames(X_test_t))
X_colo_aligned <- matrix(0, nrow = nrow(X_colo), ncol = ncol(X_test_t),
                         dimnames = list(rownames(X_colo), colnames(X_test_t)))
X_colo_aligned[, shared] <- X_colo[, shared]

pred_colo <- predict(cv_fit_best_expanded, newx = X_colo_aligned,
                     s = "lambda.min", type = "class")[, 1]
pred_colo <- factor(pred_colo, levels = levels(y_colo))

report_metrics(pred_colo, y_colo, "Colonomics")
