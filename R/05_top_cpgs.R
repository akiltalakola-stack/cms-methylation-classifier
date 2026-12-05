# ============================================================================
# 05_top_cpgs.R
#
# Extract the top discriminative CpGs per CMS class from the trained model
# (ranked by absolute coefficient) and annotate each CpG with its nearest gene
# symbol using the Illumina 450K annotation. Useful for biological
# interpretation and for checking whether the model recovers known CMS
# pathway signals.
#
# Inputs:  data/best_expanded_model.RData       Trained model
#          data/full_450k_cpg_genes.rds         CpG to gene annotation table
# Outputs: Console output with top 10 CpGs and genes per class
# ============================================================================

suppressMessages({
  library(glmnet)
})

load("data/best_expanded_model.RData")   # cv_fit_best_expanded
cpg_genes <- readRDS("data/full_450k_cpg_genes.rds")
# Expected columns: CpG, Genes, Group, Chr

coefs <- coef(cv_fit_best_expanded, s = "lambda.min")
cat("Classes in model:", paste(names(coefs), collapse = ", "), "\n")

for (cls in names(coefs)) {
  cm <- as.matrix(coefs[[cls]])
  cm <- cm[-1, , drop = FALSE]              # drop intercept
  cm <- cm[cm[, 1] != 0, , drop = FALSE]    # keep non zero
  if (nrow(cm) == 0) {
    cat(sprintf("\n=== %s: no non zero coefficients ===\n", cls))
    next
  }
  ord <- order(abs(cm[, 1]), decreasing = TRUE)
  top <- cm[ord[1:min(10, nrow(cm))], , drop = FALSE]
  cpgs <- rownames(top)

  # Annotate with nearest gene
  genes  <- cpg_genes$Genes[match(cpgs, cpg_genes$CpG)]
  groups <- cpg_genes$Group[match(cpgs, cpg_genes$CpG)]

  cat(sprintf("\n=== Top 10 CpGs for %s ===\n", cls))
  for (i in seq_along(cpgs)) {
    cat(sprintf("  %s  coef=%+.3f  gene=%s  region=%s\n",
                cpgs[i], top[i, 1],
                ifelse(is.na(genes[i])  || genes[i]  == "", "(intergenic)", genes[i]),
                ifelse(is.na(groups[i]) || groups[i] == "", "", groups[i])))
  }
}
