############################################################
# TCGA-KIRC MULTIMODAL TRANSFORMER PROJECT
#
# SCRIPT 04
# FINAL SURVIVAL ENDPOINT QUALITY CONTROL
############################################################

library(readxl)
library(survival)

# ==========================================================
# 1. PROJECT DIRECTORIES
# ==========================================================

project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

raw_dir <- file.path(project_dir, "data", "raw")
processed_dir <- file.path(project_dir, "data", "processed")
results_dir <- file.path(project_dir, "results")

setwd(project_dir)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ==========================================================
# 2. LOAD SURVIVAL DATA
# ==========================================================

survival_final <- readRDS(
  file.path(
    processed_dir,
    "TCGA_KIRC_PFI_endpoint.rds"
  )
)

clinical_survival <- readRDS(
  file.path(
    processed_dir,
    "TCGA_KIRC_clinical_survival_cohort.rds"
  )
)

sample_map_survival <- read.csv(
  file.path(
    processed_dir,
    "TCGA_KIRC_survival_cohort_sample_map.csv"
  ),
  stringsAsFactors = FALSE
)

patient_ids <- as.character(
  survival_final$patient_id
)

stopifnot(
  !anyNA(patient_ids),
  !anyDuplicated(patient_ids),
  all(survival_final$PFI_event %in% c(0, 1)),
  all(is.finite(survival_final$PFI_time_days)),
  all(survival_final$PFI_time_days >= 0)
)

# ==========================================================
# 3. REIMPORT OFFICIAL CDR AS TEXT
# ==========================================================

cdr_file <- file.path(
  raw_dir,
  "TCGA-CDR-SupplementalTableS1.xlsx"
)

expected_md5 <- "a4591b2dcee39591f59e5e25a6ce75fa"

stopifnot(
  identical(
    unname(tools::md5sum(cdr_file)),
    expected_md5
  )
)

cdr_text <- as.data.frame(
  read_excel(
    cdr_file,
    sheet = "TCGA-CDR",
    col_types = "text",
    .name_repair = "unique"
  )
)

cdr_kirc_text <- subset(
  cdr_text,
  type == "KIRC"
)

stopifnot(
  !anyDuplicated(
    cdr_kirc_text$bcr_patient_barcode
  )
)

cdr_index <- match(
  patient_ids,
  cdr_kirc_text$bcr_patient_barcode
)

stopifnot(!anyNA(cdr_index))

cdr_check <- cdr_kirc_text[
  cdr_index,
  ,
  drop = FALSE
]

verified_event <- as.numeric(
  cdr_check$PFI
)

verified_time <- as.numeric(
  cdr_check$PFI.time
)

stopifnot(
  !anyNA(verified_event),
  !anyNA(verified_time)
)

endpoint_verified <- (
  all(verified_event == survival_final$PFI_event) &&
    all(verified_time == survival_final$PFI_time_days)
)

stopifnot(endpoint_verified)

# ==========================================================
# 4. AUDIT ZERO-DAY SURVIVAL OBSERVATIONS
# ==========================================================

zero_day_cases <- survival_final[
  survival_final$PFI_time_days == 0,
  ,
  drop = FALSE
]

cat("\nZERO-DAY SURVIVAL OBSERVATIONS\n")
print(zero_day_cases)

zero_day_source <- cdr_kirc_text[
  cdr_kirc_text$bcr_patient_barcode %in%
    zero_day_cases$patient_id,
  c(
    "bcr_patient_barcode",
    "vital_status",
    "tumor_status",
    "last_contact_days_to",
    "death_days_to",
    "new_tumor_event_type",
    "new_tumor_event_dx_days_to",
    "PFI",
    "PFI.time"
  ),
  drop = FALSE
]

print(zero_day_source)

write.csv(
  zero_day_source,
  file.path(
    results_dir,
    "TCGA_KIRC_zero_day_PFI_audit.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 5. CORRECT REVERSE KAPLAN-MEIER FOLLOW-UP
# ==========================================================

reverse_km <- survfit(
  Surv(
    PFI_time_days,
    1 - PFI_event
  ) ~ 1,
  data = survival_final
)

reverse_km_summary <- summary(reverse_km)$table

median_followup_days <- as.numeric(
  reverse_km_summary["median"]
)

median_followup_years <- median_followup_days / 365.25

cat("\nREVERSE KAPLAN-MEIER SUMMARY\n")
print(reverse_km_summary)

cat(
  "\nMedian follow-up in days:",
  median_followup_days,
  "\n"
)

cat(
  "\nMedian follow-up in years:",
  round(median_followup_years, 2),
  "\n"
)

# ==========================================================
# 6. VERIFY ALL MODALITY ALIGNMENTS
# ==========================================================

clinical_alignment <- identical(
  as.character(
    clinical_survival$bcr_patient_barcode
  ),
  patient_ids
)

sample_map_alignment <- identical(
  as.character(sample_map_survival$patient_id),
  patient_ids
)

rna_files <- c(
  counts = "TCGA_KIRC_RNA_counts_survival_cohort.rds",
  TPM = "TCGA_KIRC_RNA_TPM_survival_cohort.rds",
  log2TPM = "TCGA_KIRC_RNA_log2TPM_survival_cohort.rds"
)

rna_audit <- data.frame()

for (modality in names(rna_files)) {
  
  rna_matrix <- readRDS(
    file.path(
      processed_dir,
      rna_files[[modality]]
    )
  )
  
  rna_ids <- substr(
    colnames(rna_matrix),
    1,
    12
  )
  
  audit_row <- data.frame(
    modality = modality,
    features = nrow(rna_matrix),
    patients = ncol(rna_matrix),
    alignment = identical(rna_ids, patient_ids),
    duplicated_patients = sum(duplicated(rna_ids)),
    duplicated_features = sum(duplicated(rownames(rna_matrix))),
    nonfinite_values = sum(!is.finite(rna_matrix)),
    negative_values = sum(rna_matrix < 0, na.rm = TRUE)
  )
  
  rna_audit <- rbind(
    rna_audit,
    audit_row
  )
  
  rm(rna_matrix)
  gc()
}

print(rna_audit)

stopifnot(
  clinical_alignment,
  sample_map_alignment,
  all(rna_audit$alignment),
  all(rna_audit$duplicated_patients == 0),
  all(rna_audit$duplicated_features == 0),
  all(rna_audit$nonfinite_values == 0),
  all(rna_audit$negative_values == 0)
)

# ==========================================================
# 7. ZERO-DAY SENSITIVITY ANALYSIS
# ==========================================================

positive_time_cohort <- subset(
  survival_final,
  PFI_time_days > 0
)

km_full <- survfit(
  Surv(PFI_time_days, PFI_event) ~ 1,
  data = survival_final
)

km_positive <- survfit(
  Surv(PFI_time_days, PFI_event) ~ 1,
  data = positive_time_cohort
)

evaluation_times <- c(1, 3, 5) * 365.25

full_summary <- summary(
  km_full,
  times = evaluation_times
)

positive_summary <- summary(
  km_positive,
  times = evaluation_times
)

sensitivity_table <- data.frame(
  year = c(1, 3, 5),
  full_cohort = full_summary$surv,
  positive_time_cohort = positive_summary$surv,
  absolute_difference = abs(
    full_summary$surv -
      positive_summary$surv
  )
)

print(sensitivity_table)

# ==========================================================
# 8. SAVE QUALITY CONTROL RESULTS
# ==========================================================

write.csv(
  rna_audit,
  file.path(
    results_dir,
    "TCGA_KIRC_RNA_quality_control.csv"
  ),
  row.names = FALSE
)

write.csv(
  sensitivity_table,
  file.path(
    results_dir,
    "TCGA_KIRC_zero_day_sensitivity.csv"
  ),
  row.names = FALSE
)

qc_summary <- data.frame(
  patients = nrow(survival_final),
  events = sum(survival_final$PFI_event == 1),
  censored = sum(survival_final$PFI_event == 0),
  endpoint_verified = endpoint_verified,
  clinical_alignment = clinical_alignment,
  sample_map_alignment = sample_map_alignment,
  all_RNA_aligned = all(rna_audit$alignment),
  zero_day_cases = nrow(zero_day_cases),
  median_followup_days = median_followup_days,
  median_followup_years = median_followup_years
)

write.csv(
  qc_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_final_quality_control.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 9. FINAL SUMMARY
# ==========================================================

cat("\n============================================\n")
cat("FINAL QUALITY CONTROL SUMMARY\n")
cat("============================================\n")

print(qc_summary)

cat("\nRNA QUALITY CONTROL\n")
print(rna_audit)

cat("\nZERO-DAY SENSITIVITY ANALYSIS\n")
print(sensitivity_table)

cat("\nQuality control reports saved to:\n")
cat(results_dir, "\n")

cat("\n============================================\n")
cat("QUALITY CONTROL SCRIPT COMPLETE\n")
cat("============================================\n")



