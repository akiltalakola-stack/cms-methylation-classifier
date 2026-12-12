# ============================================================================
# R/11_van_den_berg_validation.R
# External validation of CMS classifier on Van den Berg MATCH cohort
# GSE164811: 146 samples (124 CMS2, 22 CMS3), HumanMethylation450
# Results: CMS2 77.4% sens, CMS3 86.4% sens, PPV CMS2 99.0%
# ============================================================================
library(GEOquery)
library(glmnet)
library(pheatmap)

load("data/DDW_model_LOCKED_2026-12-11.RData")

if (!file.exists("GSE164811/GSE164811_BMIQ-norm-beta-matrix.txt.gz")) {
  getGEOSuppFiles("GSE164811")
}

beta_vdb <- read.table(
  gzfile("GSE164811/GSE164811_BMIQ-norm-beta-matrix.txt.gz"),
  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE
)
beta_vdb <- as.matrix(beta_vdb)
beta_vdb <- beta_vdb[, !grepl("Detection", colnames(beta_vdb), ignore.case = TRUE)]

gse <- getGEO("GSE164811", GSEMatrix = TRUE, getGPL = FALSE)
pheno_vdb <- pData(gse[[1]])
cms_col <- grep("cms|subtype", colnames(pheno_vdb), ignore.case = TRUE, value = TRUE)[1]
pheno_vdb$CMS <- paste0("CMS", pheno_vdb[[cms_col]])
pheno_vdb$patient_code <- sub("_coloncancer$", "", pheno_vdb$title)
pheno_vdb <- pheno_vdb[match(colnames(beta_vdb), pheno_vdb$patient_code), ]

model_cpgs <- rownames(cv_fit_best_expanded$glmnet.fit$beta[[1]])
X_vdb <- t(beta_vdb[model_cpgs, ])

train_means <- rowMeans(tcga_combat_expanded[model_cpgs, ], na.rm = TRUE)
cpg_means <- colMeans(X_vdb, na.rm = TRUE)
cpg_means[is.nan(cpg_means)] <- train_means[is.nan(cpg_means)]
na_mask <- is.na(X_vdb)
X_vdb[na_mask] <- cpg_means[col(X_vdb)[na_mask]]
X_vdb[is.na(X_vdb)] <- 0.5

pred_vdb <- predict(cv_fit_best_expanded, newx = X_vdb, s = "lambda.min", type = "class")
results_vdb <- data.frame(
  sample = colnames(beta_vdb),
  true   = pheno_vdb$CMS,
  pred   = as.vector(pred_vdb)
)
cm_vdb <- table(True = results_vdb$true, Pred = results_vdb$pred)
print(cm_vdb)

for (class in c("CMS2", "CMS3")) {
  tp <- sum(results_vdb$true == class & results_vdb$pred == class)
  fn <- sum(results_vdb$true == class & results_vdb$pred != class)
  fp <- sum(results_vdb$true != class & results_vdb$pred == class)
  tn <- sum(results_vdb$true != class & results_vdb$pred != class)
  cat(sprintf("%s  sens %.1f%%  spec %.1f%%  ppv %.1f%%  n=%d\n",
              class, tp/(tp+fn)*100, tn/(tn+fp)*100, tp/(tp+fp)*100, tp+fn))
}

write.csv(results_vdb, "results/van_den_berg_predictions.csv", row.names = FALSE)
write.csv(as.data.frame.matrix(cm_vdb), "results/van_den_berg_confusion.csv")

png("figures/van_den_berg_confusion.png", width = 1200, height = 900, res = 150)
cm_pct <- sweep(cm_vdb, 1, rowSums(cm_vdb), "/") * 100
pheatmap(cm_pct,
         display_numbers = matrix(sprintf("%d\n(%.1f%%)", cm_vdb, cm_pct), nrow = nrow(cm_vdb)),
         cluster_rows = FALSE, cluster_cols = FALSE,
         main = "Van den Berg MATCH external validation\nn = 146 (124 CMS2, 22 CMS3)",
         color = colorRampPalette(c("white","steelblue"))(50),
         number_color = "black", fontsize_number = 12)
dev.off()
cat("Done.\n")

