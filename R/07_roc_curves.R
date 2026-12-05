# ============================================================================
# 07_roc_curves.R
#
# One vs rest ROC curves with AUC for each CMS class, on both the TCGA held
# out test set and the Colonomics external cohort. Saves a 2x4 panel figure.
#
# Inputs:  data/best_expanded_model.RData       Trained model + split
#          data/combat_output.RData              Colonomics ComBat matrix
#          data/colonomics_ssp_labels.csv        Colonomics CMS labels
# Outputs: figures/roc_curves.png
# ============================================================================

suppressMessages({
  library(glmnet)
  library(pROC)
  library(ggplot2)
})

dir.create("figures", showWarnings = FALSE)

load("data/best_expanded_model.RData")
load("data/expanded_combat_output.RData")
colo_labels <- read.csv("data/colonomics_ssp_labels.csv", stringsAsFactors = FALSE)

classes <- c("CMS1", "CMS2", "CMS3", "CMS4")

# ---------- Probabilities --------------------------------------------------

get_probs <- function(X, model) {
  probs <- predict(model, newx = X, s = "lambda.min", type = "response")
  if (length(dim(probs)) == 3) probs <- probs[,,1]
  probs
}

prob_tcga <- get_probs(X_test_t, cv_fit_best_expanded)

X_colo <- t(as.matrix(colo_combat_expanded))
y_colo <- colo_labels$CMS_SSP[match(rownames(X_colo), colo_labels$Sample)]
keep <- !is.na(y_colo)
X_colo <- X_colo[keep, ]
y_colo <- factor(y_colo[keep], levels = classes)

shared <- intersect(colnames(X_colo), colnames(X_test_t))
X_colo_aligned <- matrix(0, nrow = nrow(X_colo), ncol = ncol(X_test_t),
                         dimnames = list(rownames(X_colo), colnames(X_test_t)))
X_colo_aligned[, shared] <- X_colo[, shared]
prob_colo <- get_probs(X_colo_aligned, cv_fit_best_expanded)

# ---------- ROC data frame builder ----------------------------------------

roc_df <- function(probs, actual, cohort) {
  do.call(rbind, lapply(classes, function(cls) {
    binary_label <- as.integer(actual == cls)
    r <- pROC::roc(binary_label, probs[, cls], quiet = TRUE,
                   direction = "<")
    data.frame(
      Cohort = cohort, CMS = sprintf("%s (AUC = %.3f)", cls, as.numeric(r$auc)),
      FPR = 1 - r$specificities,
      TPR = r$sensitivities
    )
  }))
}

tcga_roc <- roc_df(prob_tcga, y_test_f,
                   paste0("TCGA Held-Out (n=", length(y_test_f), ")"))
colo_roc <- roc_df(prob_colo, y_colo,
                   paste0("Colonomics External (n=", length(y_colo), ")"))

all_roc <- rbind(tcga_roc, colo_roc)

# ---------- Plot ----------------------------------------------------------

p <- ggplot(all_roc, aes(FPR, TPR, color = CMS)) +
  geom_line(linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "gray50") +
  facet_wrap(~ Cohort) +
  scale_color_brewer(palette = "Set1") +
  labs(x = "False Positive Rate (1 - Specificity)",
       y = "True Positive Rate (Sensitivity)",
       title = "One vs Rest ROC Curves by CMS Class") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        axis.text = element_text(color = "black")) +
  coord_fixed()

ggsave("figures/roc_curves.png", p, width = 10, height = 5.5, dpi = 150)
cat("Saved figures/roc_curves.png\n")
