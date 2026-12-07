# ============================================================================
# 10_subset_to_white.R
#
# Hypothesis test: does the classifier generalize better to the European
# Colonomics cohort when trained on just white TCGA patients (demographic
# matching) vs the full multi racial training set?
#
# This is a supplementary analysis for the DDW/ESRF poster to test whether
# cross cohort performance is driven by training population composition.
#
# Inputs:  data/tcga_expanded_methylation_se.RData  TCGA SE (has demographics)
#          data/best_expanded_model.RData            Original trained model + split
#          data/expanded_combat_output.RData         ComBat matrices
#          data/colonomics_ssp_labels.csv            Colonomics labels
# Outputs: Console output + figures/subset_to_white_comparison.png
# ============================================================================

suppressMessages({
  library(SummarizedExperiment)
  library(glmnet)
  library(ggplot2)
})

setwd("~/Documents/cms_project")
load("data/tcga_expanded_methylation_se.RData")
load("data/best_expanded_model.RData")
load("data/expanded_combat_output.RData")
colo_labels <- read.csv("data/colonomics_ssp_labels.csv", stringsAsFactors = FALSE)

classes <- c("CMS1", "CMS2", "CMS3", "CMS4")

# Find the SE object (name may vary)
se_obj <- ls()[sapply(ls(), function(x) inherits(get(x), "SummarizedExperiment"))]
meth_se <- get(se_obj[1])

# ---------- Build race lookup by patient barcode --------------------------
cd <- as.data.frame(colData(meth_se))
# submitter_id is usually 12 char patient barcode; verify
cat("Example submitter_id:", cd$submitter_id[1], "\n")
cat("Race distribution in SE:\n")
print(table(cd$race, useNA = "ifany"))

race_lookup <- setNames(cd$race, substr(cd$submitter_id, 1, 12))

# ---------- Match training cohort to race ---------------------------------
train_barcodes <- substr(rownames(X_train_t), 1, 12)
test_barcodes  <- substr(rownames(X_test_t), 1, 12)

train_race <- race_lookup[train_barcodes]
test_race  <- race_lookup[test_barcodes]

cat("\nTraining cohort race distribution:\n")
print(table(train_race, useNA = "ifany"))
cat("\nTest cohort race distribution:\n")
print(table(test_race, useNA = "ifany"))

# ---------- Subset training to white only ---------------------------------
white_train_idx <- which(train_race == "white")
cat("\nWhite patients in training set:", length(white_train_idx), "/",
    length(train_barcodes), "\n")

X_train_white <- X_train_t[white_train_idx, ]
y_train_white <- y_train_f[white_train_idx]
y_train_white <- droplevels(y_train_white)

cat("White training CMS distribution:\n")
print(table(y_train_white))

# ---------- Retrain on white only (same hyperparams) ----------------------
weights_white <- ifelse(y_train_white == "CMS3", 1.25, 1.0)

set.seed(42)
cv_fit_white <- cv.glmnet(X_train_white, y_train_white,
                          family       = "multinomial",
                          alpha        = 0.6,
                          weights      = weights_white,
                          nfolds       = 5,
                          type.measure = "deviance")

cat("\nWhite-only model best lambda:", cv_fit_white$lambda.min, "\n")

# ---------- Helper to compute sens/spec ----------------------------------
report_metrics <- function(pred, actual, cohort_name) {
  cat(sprintf("\n=== %s ===\n", cohort_name))
  acc <- mean(pred == actual)
  cat(sprintf("Overall accuracy: %.1f%% (%d/%d)\n",
              100 * acc, sum(pred == actual), length(actual)))
  rows <- lapply(classes, function(cls) {
    tp <- sum(pred == cls & actual == cls)
    fn <- sum(pred != cls & actual == cls)
    tn <- sum(pred != cls & actual != cls)
    fp <- sum(pred == cls & actual != cls)
    sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA
    spec <- if ((tn + fp) > 0) tn / (tn + fp) else NA
    cat(sprintf("  %s: Sens %.1f%% (%d/%d), Spec %.1f%% (%d/%d)\n",
                cls, 100 * sens, tp, tp + fn,
                100 * spec, tn, tn + fp))
    data.frame(Cohort = cohort_name, CMS = cls,
               Sensitivity = 100 * sens, Specificity = 100 * spec)
  })
  do.call(rbind, rows)
}

# ---------- Evaluate white-only model ------------------------------------
# On TCGA full test set (all races)
pred_tcga_white_model <- factor(
  predict(cv_fit_white, newx = X_test_t, s = "lambda.min", type = "class")[, 1],
  levels = classes)
m1 <- report_metrics(pred_tcga_white_model, y_test_f,
                     "White model on TCGA test (all races)")

# On Colonomics
X_colo <- t(as.matrix(colo_combat_expanded))
y_colo <- colo_labels$CMS_SSP[match(rownames(X_colo), colo_labels$Sample)]
keep <- !is.na(y_colo)
X_colo <- X_colo[keep, ]
y_colo <- factor(y_colo[keep], levels = classes)

shared <- intersect(colnames(X_colo), colnames(X_train_white))
X_colo_aligned <- matrix(0, nrow = nrow(X_colo), ncol = ncol(X_train_white),
                         dimnames = list(rownames(X_colo), colnames(X_train_white)))
X_colo_aligned[, shared] <- X_colo[, shared]

pred_colo_white_model <- factor(
  predict(cv_fit_white, newx = X_colo_aligned, s = "lambda.min", type = "class")[, 1],
  levels = classes)
m2 <- report_metrics(pred_colo_white_model, y_colo,
                     "White model on Colonomics")

# ---------- Original full-training results for comparison ---------------
pred_tcga_full <- factor(
  predict(cv_fit_best_expanded, newx = X_test_t, s = "lambda.min", type = "class")[, 1],
  levels = classes)
m3 <- report_metrics(pred_tcga_full, y_test_f,
                     "Full model on TCGA test")

pred_colo_full <- factor(
  predict(cv_fit_best_expanded, newx = X_colo_aligned, s = "lambda.min", type = "class")[, 1],
  levels = classes)
m4 <- report_metrics(pred_colo_full, y_colo,
                     "Full model on Colonomics")

# ---------- Comparison plot ---------------------------------------------
dir.create("figures", showWarnings = FALSE)
all_metrics <- rbind(m1, m2, m3, m4)
all_metrics$Training <- ifelse(grepl("White model", all_metrics$Cohort),
                               "White only", "All races")
all_metrics$Validation <- ifelse(grepl("Colonomics", all_metrics$Cohort),
                                 "Colonomics", "TCGA test")

p <- ggplot(all_metrics, aes(CMS, Sensitivity, fill = Training)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_hline(yintercept = 70, linetype = "dashed", color = "gray40") +
  geom_text(aes(label = sprintf("%.1f", Sensitivity)),
            position = position_dodge(0.8), vjust = -0.4, size = 3) +
  facet_wrap(~ Validation) +
  ylim(0, 110) +
  scale_fill_manual(values = c("All races" = "#1f77b4",
                               "White only" = "#ff7f0e")) +
  labs(y = "Sensitivity (%)", x = NULL,
       title = "Demographic subset test: training on white-only vs all races",
       caption = "Dashed line: 70% clinical biomarker threshold") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text = element_text(color = "black"))

ggsave("figures/subset_to_white_comparison.png", p,
       width = 10, height = 4.5, dpi = 150)

cat("\nSaved figures/subset_to_white_comparison.png\n")
