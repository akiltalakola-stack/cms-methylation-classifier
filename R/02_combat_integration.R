# ============================================================================
# 02_combat_integration.R
#
# Apply ComBat batch correction to integrate TCGA and Colonomics methylation
# matrices on their shared CpG set. This lets a model trained on TCGA
# generalize to an independent external cohort (Colonomics).
#
# Inputs:  data/tcga_methylation.RData       TCGA beta matrix (CpGs x samples)
#          data/colonomics_methylation.RData Colonomics beta matrix (CpGs x samples)
# Outputs: data/combat_output.RData          ComBat corrected matrices for both
# ============================================================================

suppressMessages({
  library(sva)
})

load("data/tcga_methylation.RData")         # meth_mat
load("data/colonomics_methylation.RData")   # colo_mat

# Rename to be explicit
tcga_mat <- meth_mat
colo_mat <- colo_mat

# ---------- Shared CpGs ----------------------------------------------------

shared_cpgs <- intersect(rownames(tcga_mat), rownames(colo_mat))
cat("Shared CpGs across TCGA and Colonomics:", length(shared_cpgs), "\n")

tcga_shared <- tcga_mat[shared_cpgs, ]
colo_shared <- colo_mat[shared_cpgs, ]

# ---------- Feature filter: drop CpGs with low variance or NAs ------------

combined <- cbind(tcga_shared, colo_shared)
cpg_sd <- apply(combined, 1, sd, na.rm = TRUE)
keep_cpgs <- cpg_sd > 0.05 & rowSums(is.na(combined)) == 0
combined <- combined[keep_cpgs, ]

cat("CpGs retained after SD and NA filter:", nrow(combined), "\n")

# ---------- ComBat batch correction ---------------------------------------

batch <- c(rep("TCGA", ncol(tcga_shared)), rep("Colonomics", ncol(colo_shared)))
combat_combined <- ComBat(dat = combined, batch = batch, par.prior = TRUE)

tcga_combat_expanded <- combat_combined[, batch == "TCGA"]
colo_combat_expanded <- combat_combined[, batch == "Colonomics"]

save(tcga_combat_expanded, colo_combat_expanded,
     file = "data/combat_output.RData")

cat("ComBat integration complete.\n")
cat("TCGA corrected dims:", dim(tcga_combat_expanded), "\n")
cat("Colonomics corrected dims:", dim(colo_combat_expanded), "\n")
