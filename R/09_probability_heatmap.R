# ============================================================================
# 09_probability_heatmap.R
#
# Per-sample class probability heatmap. Each column is a sample, each row is
# one of the four CMS classes, cell color is the predicted probability.
# Samples are ordered by their true CMS label and the top annotation row shows
# true vs predicted so misclassifications pop visually.
#
# Inputs:  data/best_expanded_model.RData       Trained model + split
# Outputs: figures/probability_heatmap.png
# ============================================================================

suppressMessages({
  library(glmnet)
  library(pheatmap)
})

dir.create("figures", showWarnings = FALSE)
load("data/best_expanded_model.RData")

classes <- c("CMS1", "CMS2", "CMS3", "CMS4")

# ---------- Predicted probabilities (TCGA test) ---------------------------

probs <- predict(cv_fit_best_expanded, newx = X_test_t,
                 s = "lambda.min", type = "response")
if (length(dim(probs)) == 3) probs <- probs[,,1]

pred_class <- apply(probs, 1, function(p) colnames(probs)[which.max(p)])
pred_class <- factor(pred_class, levels = classes)

# ---------- Order samples by true CMS, then by predicted probability of true class

samp_order <- order(y_test_f,
                    -probs[cbind(seq_along(y_test_f),
                                 match(y_test_f, colnames(probs)))])

probs_ord <- probs[samp_order, ]
anno_col <- data.frame(True = y_test_f[samp_order],
                       Predicted = pred_class[samp_order])
rownames(anno_col) <- rownames(probs_ord)

# Heatmap wants classes as rows, samples as columns
mat <- t(probs_ord)

cms_colors <- c(CMS1 = "#E41A1C", CMS2 = "#377EB8",
                CMS3 = "#4DAF4A", CMS4 = "#984EA3")

pheatmap(mat,
         cluster_rows = FALSE, cluster_cols = FALSE,
         show_colnames = FALSE,
         annotation_col = anno_col,
         annotation_colors = list(True = cms_colors,
                                  Predicted = cms_colors),
         color = colorRampPalette(c("white", "#08306B"))(100),
         main = sprintf("Predicted CMS Probabilities (TCGA test, n=%d)",
                        ncol(mat)),
         fontsize = 10,
         filename = "figures/probability_heatmap.png",
         width = 10, height = 4.5)

cat("Saved figures/probability_heatmap.png\n")
