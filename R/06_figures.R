# ============================================================================
# 06_figures.R
#
# Generate publication quality figures: confusion matrices for TCGA and
# Colonomics plus a side by side sensitivity/specificity bar chart. Outputs
# PNGs to figures/ for use in README, docs, and presentations.
#
# Inputs:  data/best_expanded_model.RData       Trained model + split
#          data/combat_output.RData              Colonomics ComBat matrix
#          data/colonomics_ssp_labels.csv        Colonomics CMS labels
# Outputs: figures/confusion_tcga.png
#          figures/confusion_colonomics.png
#          figures/metrics_bars.png
# ============================================================================

suppressMessages({
  library(glmnet)
  library(ggplot2)
})

dir.create("figures", showWarnings = FALSE)

load("data/best_expanded_model.RData")
load("data/combat_output.RData")
colo_labels <- read.csv("data/colonomics_ssp_labels.csv", stringsAsFactors = FALSE)

classes <- c("CMS1", "CMS2", "CMS3", "CMS4")

# ---------- Predictions ----------------------------------------------------

pred_tcga <- factor(predict(cv_fit_best_expanded, newx = X_test_t,
                            s = "lambda.min", type = "class")[, 1],
                    levels = classes)

X_colo <- t(as.matrix(colo_combat_expanded))
y_colo <- colo_labels$CMS_SSP[match(rownames(X_colo), colo_labels$Sample)]
keep <- !is.na(y_colo)
X_colo <- X_colo[keep, ]
y_colo <- factor(y_colo[keep], levels = classes)

shared <- intersect(colnames(X_colo), colnames(X_test_t))
X_colo_aligned <- matrix(0, nrow = nrow(X_colo), ncol = ncol(X_test_t),
                         dimnames = list(rownames(X_colo), colnames(X_test_t)))
X_colo_aligned[, shared] <- X_colo[, shared]
pred_colo <- factor(predict(cv_fit_best_expanded, newx = X_colo_aligned,
                            s = "lambda.min", type = "class")[, 1],
                    levels = classes)

# ---------- Confusion matrix plot helper ----------------------------------

plot_cm <- function(pred, actual, title, outpath) {
  cm <- as.data.frame(table(Actual = actual, Predicted = pred))
  cm$Freq_norm <- ave(cm$Freq, cm$Actual, FUN = function(x) x / sum(x))

  p <- ggplot(cm, aes(Predicted, Actual, fill = Freq_norm)) +
    geom_tile() +
    geom_text(aes(label = Freq), color = "black", fontface = "bold", size = 5) +
    scale_fill_gradient(low = "white", high = "#1f77b4",
                        name = "Row\nnormalized") +
    scale_y_discrete(limits = rev(classes)) +
    labs(title = title) +
    theme_minimal(base_size = 12) +
    theme(axis.text = element_text(color = "black"),
          panel.grid = element_blank())

  ggsave(outpath, p, width = 5.5, height = 4.5, dpi = 150)
}

plot_cm(pred_tcga, y_test_f,
        paste0("TCGA Held-Out Confusion Matrix (n=", length(y_test_f), ")"),
        "figures/confusion_tcga.png")

plot_cm(pred_colo, y_colo,
        paste0("Colonomics External Validation (n=", length(y_colo), ")"),
        "figures/confusion_colonomics.png")

# ---------- Sens/spec bar chart -------------------------------------------

metrics_df <- function(pred, actual, cohort) {
  do.call(rbind, lapply(levels(actual), function(cls) {
    tp <- sum(pred == cls & actual == cls)
    fn <- sum(pred != cls & actual == cls)
    tn <- sum(pred != cls & actual != cls)
    fp <- sum(pred == cls & actual != cls)
    data.frame(
      Cohort = cohort, CMS = cls,
      Sensitivity = 100 * tp / (tp + fn),
      Specificity = 100 * tn / (tn + fp)
    )
  }))
}

tcga_m <- metrics_df(pred_tcga, y_test_f,
                     paste0("TCGA Held-Out (n=", length(y_test_f), ")"))
colo_m <- metrics_df(pred_colo, y_colo,
                     paste0("Colonomics External (n=", length(y_colo), ")"))
all_m  <- rbind(tcga_m, colo_m)
long_m <- reshape(all_m, varying = c("Sensitivity", "Specificity"),
                  v.names = "Value", times = c("Sensitivity", "Specificity"),
                  timevar = "Metric", direction = "long")

p <- ggplot(long_m, aes(CMS, Value, fill = Metric)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_hline(yintercept = 70, linetype = "dashed", color = "gray40") +
  geom_text(aes(label = sprintf("%.1f", Value)),
            position = position_dodge(width = 0.8),
            vjust = -0.4, size = 3) +
  facet_wrap(~ Cohort) +
  scale_fill_manual(values = c("Sensitivity" = "#1f77b4",
                               "Specificity" = "#ff7f0e")) +
  ylim(0, 110) +
  labs(y = "Percentage (%)", x = NULL,
       caption = "Dashed line: 70% clinical biomarker threshold") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text = element_text(color = "black"))

ggsave("figures/metrics_bars.png", p, width = 11, height = 4.5, dpi = 150)

cat("Figures written to figures/\n")
