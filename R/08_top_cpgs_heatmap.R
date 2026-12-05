# ============================================================================
# 08_top_cpgs_heatmap.R
#
# Heatmap of the top discriminative CpGs (union across the 4 CMS classes)
# across TCGA test set samples. Samples are grouped by their true CMS label
# to visualize whether the selected CpGs cluster samples by class.
#
# Inputs:  data/best_expanded_model.RData       Trained model + test matrix + labels
# Outputs: figures/top_cpgs_heatmap.png
# ============================================================================

suppressMessages({
  library(glmnet)
  library(pheatmap)
})

dir.create("figures", showWarnings = FALSE)
load("data/best_expanded_model.RData")

classes <- c("CMS1", "CMS2", "CMS3", "CMS4")
TOP_N <- 10   # per class

# ---------- Pull top CpGs per class from model coefficients ---------------

coefs <- coef(cv_fit_best_expanded, s = "lambda.min")
top_cpgs_by_class <- lapply(classes, function(cls) {
  cm <- as.matrix(coefs[[cls]])
  cm <- cm[-1, , drop = FALSE]                  # drop intercept
  cm <- cm[cm[, 1] != 0, , drop = FALSE]
  if (nrow(cm) == 0) return(character(0))
  ord <- order(abs(cm[, 1]), decreasing = TRUE)
  rownames(cm)[ord[1:min(TOP_N, nrow(cm))]]
})
names(top_cpgs_by_class) <- classes

top_cpgs <- unique(unlist(top_cpgs_by_class))
cat("Total unique top CpGs across classes:", length(top_cpgs), "\n")

# ---------- Build sample x CpG matrix -------------------------------------

M <- X_test_t[, top_cpgs, drop = FALSE]   # samples x CpGs

# Sort samples by true CMS label so the heatmap shows class block structure
samp_order <- order(y_test_f)
M <- M[samp_order, ]
anno_col <- data.frame(CMS = y_test_f[samp_order])
rownames(anno_col) <- rownames(M)

# pheatmap wants CpGs as rows, samples as columns
M <- t(M)

# Annotate CpGs by the class they were top for (first class wins on ties)
cpg_class <- setNames(rep(NA_character_, length(top_cpgs)), top_cpgs)
for (cls in classes) {
  for (cpg in top_cpgs_by_class[[cls]]) {
    if (is.na(cpg_class[cpg])) cpg_class[cpg] <- cls
  }
}
anno_row <- data.frame(`Top for` = cpg_class[rownames(M)],
                       check.names = FALSE)
rownames(anno_row) <- rownames(M)

# Color palette
cms_colors <- c(CMS1 = "#E41A1C", CMS2 = "#377EB8",
                CMS3 = "#4DAF4A", CMS4 = "#984EA3")

pheatmap(M,
         scale = "row",
         cluster_rows = TRUE, cluster_cols = FALSE,
         show_colnames = FALSE,
         annotation_col = anno_col,
         annotation_row = anno_row,
         annotation_colors = list(CMS = cms_colors,
                                  `Top for` = cms_colors),
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         main = sprintf("Top %d CpGs per CMS class on TCGA test set (n=%d)",
                        TOP_N, ncol(M)),
         fontsize_row = 7,
         filename = "figures/top_cpgs_heatmap.png",
         width = 10, height = 8)

cat("Saved figures/top_cpgs_heatmap.png\n")
