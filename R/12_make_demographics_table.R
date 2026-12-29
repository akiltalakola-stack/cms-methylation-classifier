# ============================================================================
# 12_make_demographics_table.R
#
# Pulls clinical/demographic data for TCGA samples and tabulates by CMS subtype
# for Table 1 of the paper. Shows the four CMS groups are comparable on age,
# sex, race, stage so methylation differences aren't confounded.
#
# Inputs:  data/tcga_ssp_labels.csv  (from 01_preprocess_tcga.R)
# Outputs: results/table1_demographics_by_cms.csv
#          results/table1_demographics_by_cms.html  (formatted for paper)
# ============================================================================

suppressMessages({
  library(TCGAbiolinks)
  library(dplyr)
  library(gtsummary)
  library(gt)
})

dir.create("results", showWarnings = FALSE)

# ---------- Pull clinical for COAD + READ ---------------------------------
coad_clin <- GDCquery_clinic(project = "TCGA-COAD", type = "clinical")
read_clin <- GDCquery_clinic(project = "TCGA-READ", type = "clinical")

clin_raw <- bind_rows(coad_clin, read_clin)

cat("Available columns in TCGA clinical data:\n")
print(names(clin_raw))
cat("\n")

# Flexible column picker: TCGA field names have shifted over the years.
# Pick the first column that exists for each target variable.
pick <- function(df, candidates) {
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) == 0) return(NULL)
  hit[1]
}

col_id    <- pick(clin_raw, c("submitter_id", "bcr_patient_barcode"))
col_age   <- pick(clin_raw, c("age_at_diagnosis", "age_at_index"))
col_sex   <- pick(clin_raw, c("gender", "sex", "sex_at_birth"))
col_race  <- pick(clin_raw, c("race"))
col_eth   <- pick(clin_raw, c("ethnicity"))
col_stage <- pick(clin_raw, c("ajcc_pathologic_stage", "tumor_stage"))
col_site  <- pick(clin_raw, c("primary_diagnosis", "tissue_or_organ_of_origin"))

cat("Using columns:\n")
cat("  patient id:", col_id, "\n")
cat("  age:",        col_age, "\n")
cat("  sex:",        col_sex, "\n")
cat("  race:",       col_race, "\n")
cat("  ethnicity:",  col_eth, "\n")
cat("  stage:",      col_stage, "\n")
cat("  site:",       col_site, "\n\n")

# Build the standardized clinical frame — only pull columns that were found
wanted <- list(
  submitter_id = col_id,
  age          = col_age,
  sex          = col_sex,
  race         = col_race,
  ethnicity    = col_eth,
  stage        = col_stage,
  site         = col_site
)
wanted <- wanted[!sapply(wanted, is.null)]

clin <- clin_raw %>% select(all_of(unlist(wanted)))
names(clin) <- names(wanted)

clin <- clin %>%
  mutate(patient_id = substr(submitter_id, 1, 12))

# Convert age from days to years if needed
if (!is.null(col_age) && col_age == "age_at_diagnosis") {
  clin$age <- round(as.numeric(clin$age) / 365.25, 1)
} else {
  clin$age <- as.numeric(clin$age)
}

# ---------- Merge with CMS labels ------------------------------------------
labels <- read.csv("data/tcga_ssp_labels.csv", stringsAsFactors = FALSE) %>%
  filter(!is.na(CMS_SSP))

demo <- clin %>%
  select(patient_id, age, sex, race, ethnicity, stage) %>%
  inner_join(labels %>% select(patient_id, CMS_SSP) %>% distinct(),
             by = "patient_id") %>%
  mutate(
    CMS_SSP = factor(CMS_SSP, levels = c("CMS1", "CMS2", "CMS3", "CMS4")),
    sex     = factor(sex),
    race    = factor(race),
    stage   = factor(stage)
  )

cat("Merged samples by CMS:\n")
print(table(demo$CMS_SSP))
cat("\n")

# ---------- Build Table 1 --------------------------------------------------
tbl <- demo %>%
  select(CMS_SSP, age, sex, race, ethnicity, stage) %>%
  tbl_summary(
    by = CMS_SSP,
    missing = "no",
    label = list(age ~ "Age at diagnosis",
                 sex ~ "Sex",
                 race ~ "Race",
                 ethnicity ~ "Ethnicity",
                 stage ~ "AJCC stage")
  ) %>%
  add_p(
    test = list(
      age       ~ "kruskal.test",
      sex       ~ "chisq.test",
      race      ~ "fisher.test",
      ethnicity ~ "chisq.test",
      stage     ~ "fisher.test"
    ),
    test.args = list(
      race  ~ list(simulate.p.value = TRUE, B = 10000),
      stage ~ list(simulate.p.value = TRUE, B = 10000)
    )
  ) %>%
  add_overall() %>%
  modify_header(label ~ "**Characteristic**") %>%
  modify_caption("**Table 1. Demographics by CMS subtype in the TCGA cohort.**")

# ---------- Save -----------------------------------------------------------
tbl %>% as_gt() %>% gtsave("results/table1_demographics_by_cms.html")

demo_summary <- demo %>%
  group_by(CMS_SSP) %>%
  summarise(
    n        = n(),
    age_med  = median(age, na.rm = TRUE),
    age_iqr  = paste0(round(quantile(age, 0.25, na.rm = TRUE), 1), " - ",
                      round(quantile(age, 0.75, na.rm = TRUE), 1)),
    male_pct   = round(100 * mean(sex == "male",   na.rm = TRUE), 1),
    female_pct = round(100 * mean(sex == "female", na.rm = TRUE), 1),
    white_pct  = round(100 * mean(race == "white", na.rm = TRUE), 1),
    black_pct  = round(100 * mean(race == "black or african american",
                                   na.rm = TRUE), 1),
    .groups = "drop"
  )

write.csv(demo_summary, "results/table1_demographics_by_cms.csv", row.names = FALSE)

cat("Table 1 written to results/table1_demographics_by_cms.html\n")
cat("Summary CSV at results/table1_demographics_by_cms.csv\n")
