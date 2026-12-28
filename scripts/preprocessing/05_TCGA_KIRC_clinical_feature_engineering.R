############################################################
# TCGA-KIRC MULTIMODAL TRANSFORMER PROJECT
#
# SCRIPT 05
# CLINICAL FEATURE ENGINEERING
# AND ANALYTICAL COHORT PREPARATION
############################################################

library(readxl)
library(survival)

# ==========================================================
# 1. PROJECT DIRECTORIES
# ==========================================================

project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

raw_dir <- file.path(
  project_dir, "data", "raw"
)

processed_dir <- file.path(
  project_dir, "data", "processed"
)

results_dir <- file.path(
  project_dir, "results"
)

analysis_dir <- file.path(
  project_dir, "data", "analysis"
)

dir.create(
  analysis_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

setwd(project_dir)

# ==========================================================
# 2. LOAD VERIFIED SURVIVAL COHORT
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
  nrow(survival_final) == 531,
  !anyDuplicated(patient_ids),
  !anyNA(patient_ids),
  identical(
    patient_ids,
    as.character(
      clinical_survival$bcr_patient_barcode
    )
  ),
  identical(
    patient_ids,
    as.character(
      sample_map_survival$patient_id
    )
  )
)

# ==========================================================
# 3. LOAD OFFICIAL TCGA-CDR CLINICAL INFORMATION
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

cdr_all <- as.data.frame(
  read_excel(
    cdr_file,
    sheet = "TCGA-CDR",
    col_types = "text",
    .name_repair = "unique"
  )
)

cdr_kirc <- subset(
  cdr_all,
  type == "KIRC"
)

cdr_kirc$bcr_patient_barcode <- toupper(
  trimws(
    cdr_kirc$bcr_patient_barcode
  )
)

stopifnot(
  !anyDuplicated(
    cdr_kirc$bcr_patient_barcode
  )
)

# ==========================================================
# 4. MATCH CLINICAL VARIABLES TO VERIFIED COHORT
# ==========================================================

cdr_index <- match(
  patient_ids,
  cdr_kirc$bcr_patient_barcode
)

stopifnot(
  !anyNA(cdr_index)
)

cdr_matched <- cdr_kirc[
  cdr_index,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    cdr_matched$bcr_patient_barcode,
    patient_ids
  )
)

# ==========================================================
# 5. DEFINE CLINICAL PREDICTORS
# ==========================================================

selected_variables <- c(
  "age_at_initial_pathologic_diagnosis",
  "gender",
  "ajcc_pathologic_tumor_stage",
  "histological_grade"
)

missing_variables <- setdiff(
  selected_variables,
  names(cdr_matched)
)

if (length(missing_variables) > 0) {
  
  stop(
    paste(
      "Missing required variables:",
      paste(
        missing_variables,
        collapse = ", "
      )
    )
  )
}

cat("\nSelected clinical predictors:\n")

print(selected_variables)

# ==========================================================
# 6. AUDIT ORIGINAL CLINICAL VARIABLES
# ==========================================================

cat("\nOriginal age distribution:\n")

print(
  summary(
    suppressWarnings(
      as.numeric(
        cdr_matched$age_at_initial_pathologic_diagnosis
      )
    )
  )
)

cat("\nOriginal gender distribution:\n")

print(
  table(
    cdr_matched$gender,
    useNA = "ifany"
  )
)

cat("\nOriginal pathological stage distribution:\n")

print(
  table(
    cdr_matched$ajcc_pathologic_tumor_stage,
    useNA = "ifany"
  )
)

cat("\nOriginal histological grade distribution:\n")

print(
  table(
    cdr_matched$histological_grade,
    useNA = "ifany"
  )
)

# ==========================================================
# 7. STANDARDIZE MISSING VALUES
# ==========================================================

clean_text <- function(x) {
  
  x <- toupper(
    trimws(
      as.character(x)
    )
  )
  
  missing_codes <- c(
    "",
    "NA",
    "N/A",
    "NULL",
    "UNKNOWN",
    "NOT REPORTED",
    "NOT AVAILABLE",
    "NOT APPLICABLE",
    "[NOT AVAILABLE]",
    "[NOT APPLICABLE]",
    "[UNKNOWN]",
    "[DISCREPANCY]",
    "--"
  )
  
  x[x %in% missing_codes] <- NA_character_
  
  return(x)
}

# ==========================================================
# 8. STANDARDIZE AGE
# ==========================================================

age_original <- clean_text(
  cdr_matched$age_at_initial_pathologic_diagnosis
)

age <- suppressWarnings(
  as.numeric(age_original)
)

invalid_age <- !is.na(age) & (
  age <= 0 | age > 120
)

age[invalid_age] <- NA_real_

cat("\nInvalid age values:", sum(invalid_age), "\n")

# ==========================================================
# 9. STANDARDIZE GENDER
# ==========================================================

gender_original <- clean_text(
  cdr_matched$gender
)

gender <- rep(
  NA_character_,
  length(gender_original)
)

gender[gender_original %in% c(
  "MALE", "M"
)] <- "Male"

gender[gender_original %in% c(
  "FEMALE", "F"
)] <- "Female"

gender <- factor(
  gender,
  levels = c(
    "Female",
    "Male"
  )
)

# ==========================================================
# 10. STANDARDIZE PATHOLOGICAL STAGE
# ==========================================================

stage_original <- clean_text(
  cdr_matched$ajcc_pathologic_tumor_stage
)

stage_clean <- gsub(
  "^STAGE[[:space:]]*",
  "",
  stage_original
)

stage_clean <- gsub(
  "[[:space:]]+",
  "",
  stage_clean
)

stage <- rep(
  NA_character_,
  length(stage_clean)
)

stage[
  grepl(
    "^(IV|4)[ABC]?$",
    stage_clean
  )
] <- "IV"

stage[
  grepl(
    "^(III|3)[ABC]?$",
    stage_clean
  )
] <- "III"

stage[
  grepl(
    "^(II|2)[ABC]?$",
    stage_clean
  )
] <- "II"

stage[
  grepl(
    "^(I|1)[ABC]?$",
    stage_clean
  )
] <- "I"

stage <- factor(
  stage,
  levels = c(
    "I",
    "II",
    "III",
    "IV"
  ),
  ordered = TRUE
)

# ==========================================================
# 11. STANDARDIZE HISTOLOGICAL GRADE
# ==========================================================

grade_original <- clean_text(
  cdr_matched$histological_grade
)

grade_clean <- gsub(
  "^GRADE[[:space:]]*",
  "",
  grade_original
)

grade_clean <- gsub(
  "[[:space:]]+",
  "",
  grade_clean
)

grade <- rep(
  NA_character_,
  length(grade_clean)
)

grade[
  grade_clean %in% c("G1", "1")
] <- "G1"

grade[
  grade_clean %in% c("G2", "2")
] <- "G2"

grade[
  grade_clean %in% c("G3", "3")
] <- "G3"

grade[
  grade_clean %in% c("G4", "4")
] <- "G4"

grade <- factor(
  grade,
  levels = c(
    "G1",
    "G2",
    "G3",
    "G4"
  ),
  ordered = TRUE
)

# ==========================================================
# 12. CREATE CLINICAL PREDICTOR DATASET
# ==========================================================

clinical_features <- data.frame(
  patient_id = patient_ids,
  age = age,
  gender = gender,
  pathological_stage = stage,
  histological_grade = grade,
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(clinical_features) == 531,
  !anyDuplicated(
    clinical_features$patient_id
  )
)

cat("\nClinical predictor dataset dimensions:\n")

print(
  dim(clinical_features)
)

cat("\nClinical predictor dataset structure:\n")

str(clinical_features)

# ==========================================================
# 13. AUDIT CLINICAL VALUE TRANSFORMATIONS
# ==========================================================

clinical_mapping_audit <- data.frame(
  patient_id = patient_ids,
  age_original = age_original,
  age_standardized = age,
  gender_original = gender_original,
  gender_standardized = as.character(gender),
  stage_original = stage_original,
  stage_standardized = as.character(stage),
  grade_original = grade_original,
  grade_standardized = as.character(grade),
  stringsAsFactors = FALSE
)

write.csv(
  clinical_mapping_audit,
  file.path(
    results_dir,
    "TCGA_KIRC_clinical_mapping_audit.csv"
  ),
  row.names = FALSE
)

# Identify values that could not be mapped

unmapped_values <- data.frame(
  variable = c(
    "age",
    "gender",
    "pathological_stage",
    "histological_grade"
  ),
  unmapped_nonmissing = c(
    sum(
      !is.na(age_original) &
        is.na(age)
    ),
    sum(
      !is.na(gender_original) &
        is.na(gender)
    ),
    sum(
      !is.na(stage_original) &
        is.na(stage)
    ),
    sum(
      !is.na(grade_original) &
        is.na(grade)
    )
  )
)

cat("\nUnmapped clinical values:\n")

print(unmapped_values)

write.csv(
  unmapped_values,
  file.path(
    results_dir,
    "TCGA_KIRC_unmapped_clinical_values.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 14. CLINICAL MISSINGNESS ANALYSIS
# ==========================================================

predictor_names <- c(
  "age",
  "gender",
  "pathological_stage",
  "histological_grade"
)

missingness_summary <- function(data) {
  
  missing_counts <- sapply(
    data[, predictor_names, drop = FALSE],
    function(x) sum(is.na(x))
  )
  
  data.frame(
    variable = names(missing_counts),
    total_patients = nrow(data),
    missing_count = as.integer(missing_counts),
    observed_count = nrow(data) -
      as.integer(missing_counts),
    missing_percentage = round(
      100 * missing_counts / nrow(data),
      4
    ),
    row.names = NULL
  )
}

missingness_master <- missingness_summary(
  clinical_features
)

cat("\nMASTER COHORT MISSINGNESS\n")

print(missingness_master)

write.csv(
  missingness_master,
  file.path(
    results_dir,
    "TCGA_KIRC_master_clinical_missingness.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 15. DEFINE PRIMARY MODELING COHORT
# ==========================================================

modeling_eligible <- (
  survival_final$PFI_time_days > 0 &
    is.finite(survival_final$PFI_time_days) &
    survival_final$PFI_event %in% c(0, 1)
)

excluded_patients <- survival_final[
  !modeling_eligible,
  ,
  drop = FALSE
]

excluded_patients$exclusion_reason <-
  rep(
    "Zero-day PFI follow-up",
    nrow(excluded_patients)
  )

clinical_modeling <- clinical_features[
  modeling_eligible,
  ,
  drop = FALSE
]

survival_modeling <- survival_final[
  modeling_eligible,
  ,
  drop = FALSE
]

sample_map_modeling <- sample_map_survival[
  modeling_eligible,
  ,
  drop = FALSE
]

rownames(clinical_modeling) <- NULL
rownames(survival_modeling) <- NULL
rownames(sample_map_modeling) <- NULL

modeling_ids <- as.character(
  survival_modeling$patient_id
)

stopifnot(
  nrow(clinical_modeling) == 529,
  nrow(survival_modeling) == 529,
  sum(survival_modeling$PFI_event == 1) == 159,
  sum(survival_modeling$PFI_event == 0) == 370,
  identical(
    clinical_modeling$patient_id,
    modeling_ids
  ),
  identical(
    sample_map_modeling$patient_id,
    modeling_ids
  )
)

# ==========================================================
# 16. MODELING COHORT MISSINGNESS
# ==========================================================

missingness_modeling <- missingness_summary(
  clinical_modeling
)

cat("\nMODELING COHORT MISSINGNESS\n")

print(missingness_modeling)

write.csv(
  missingness_modeling,
  file.path(
    results_dir,
    "TCGA_KIRC_modeling_clinical_missingness.csv"
  ),
  row.names = FALSE
)

complete_clinical_cases <- complete.cases(
  clinical_modeling[
    ,
    predictor_names,
    drop = FALSE
  ]
)

cat(
  "\nComplete clinical cases:",
  sum(complete_clinical_cases),
  "\n"
)

cat(
  "\nPatients with at least one missing predictor:",
  sum(!complete_clinical_cases),
  "\n"
)

# Do not remove incomplete clinical cases.
# Imputation will be fitted inside training partitions.

# ==========================================================
# 17. DESCRIPTIVE CLINICAL STATISTICS
# ==========================================================

age_summary <- data.frame(
  observed = sum(
    !is.na(clinical_modeling$age)
  ),
  missing = sum(
    is.na(clinical_modeling$age)
  ),
  mean = mean(
    clinical_modeling$age,
    na.rm = TRUE
  ),
  sd = sd(
    clinical_modeling$age,
    na.rm = TRUE
  ),
  median = median(
    clinical_modeling$age,
    na.rm = TRUE
  ),
  Q1 = unname(
    quantile(
      clinical_modeling$age,
      0.25,
      na.rm = TRUE
    )
  ),
  Q3 = unname(
    quantile(
      clinical_modeling$age,
      0.75,
      na.rm = TRUE
    )
  ),
  minimum = min(
    clinical_modeling$age,
    na.rm = TRUE
  ),
  maximum = max(
    clinical_modeling$age,
    na.rm = TRUE
  )
)

cat("\nAGE SUMMARY\n")

print(age_summary)

categorical_variables <- c(
  "gender",
  "pathological_stage",
  "histological_grade"
)

categorical_summary <- do.call(
  rbind,
  lapply(
    categorical_variables,
    function(variable) {
      
      distribution <- table(
        clinical_modeling[[variable]],
        useNA = "always"
      )
      
      data.frame(
        variable = variable,
        category = names(distribution),
        count = as.integer(distribution),
        percentage = round(
          100 * as.integer(distribution) /
            nrow(clinical_modeling),
          2
        ),
        stringsAsFactors = FALSE
      )
    }
  )
)

cat("\nCATEGORICAL CLINICAL SUMMARY\n")

print(categorical_summary)

write.csv(
  age_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_age_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  categorical_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_categorical_summary.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 18. ALIGN RNA MATRICES TO MODELING COHORT
# ==========================================================

rna_files <- c(
  counts =
    "TCGA_KIRC_RNA_counts_survival_cohort.rds",
  
  TPM =
    "TCGA_KIRC_RNA_TPM_survival_cohort.rds",
  
  log2TPM =
    "TCGA_KIRC_RNA_log2TPM_survival_cohort.rds"
)

rna_output_files <- c(
  counts =
    "TCGA_KIRC_RNA_counts_modeling_529.rds",
  
  TPM =
    "TCGA_KIRC_RNA_TPM_modeling_529.rds",
  
  log2TPM =
    "TCGA_KIRC_RNA_log2TPM_modeling_529.rds"
)

rna_modeling_audit <- data.frame()

reference_gene_ids <- NULL

for (modality in names(rna_files)) {
  
  cat(
    "\nProcessing RNA modality:",
    modality,
    "\n"
  )
  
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
  
  stopifnot(
    !anyDuplicated(rna_ids),
    identical(
      rna_ids,
      patient_ids
    ),
    !is.null(rownames(rna_matrix)),
    !anyNA(rownames(rna_matrix)),
    !anyDuplicated(rownames(rna_matrix))
  )
  
  if (is.null(reference_gene_ids)) {
    
    reference_gene_ids <- rownames(
      rna_matrix
    )
    
  } else {
    
    stopifnot(
      identical(
        reference_gene_ids,
        rownames(rna_matrix)
      )
    )
  }
  
  modeling_index <- match(
    modeling_ids,
    rna_ids
  )
  
  stopifnot(
    !anyNA(modeling_index)
  )
  
  rna_modeling <- rna_matrix[
    ,
    modeling_index,
    drop = FALSE
  ]
  
  final_rna_ids <- substr(
    colnames(rna_modeling),
    1,
    12
  )
  
  alignment <- identical(
    final_rna_ids,
    modeling_ids
  )
  
  stopifnot(
    alignment,
    ncol(rna_modeling) == 529,
    nrow(rna_modeling) == 60660,
    all(is.finite(rna_modeling)),
    all(rna_modeling >= 0)
  )
  
  saveRDS(
    rna_modeling,
    file.path(
      analysis_dir,
      rna_output_files[[modality]]
    ),
    compress = TRUE
  )
  
  rna_modeling_audit <- rbind(
    rna_modeling_audit,
    data.frame(
      modality = modality,
      features = nrow(rna_modeling),
      patients = ncol(rna_modeling),
      patient_alignment = alignment,
      duplicated_patients = sum(
        duplicated(final_rna_ids)
      ),
      duplicated_features = sum(
        duplicated(
          rownames(rna_modeling)
        )
      ),
      nonfinite_values = sum(
        !is.finite(rna_modeling)
      )
    )
  )
  
  rm(
    rna_matrix,
    rna_modeling
  )
  
  gc()
}

cat("\nFINAL RNA MODELING AUDIT\n")

print(rna_modeling_audit)

write.csv(
  rna_modeling_audit,
  file.path(
    results_dir,
    "TCGA_KIRC_RNA_modeling_audit.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 19. CONSTRUCT FEATURE DICTIONARY
# ==========================================================

feature_dictionary <- data.frame(
  variable = c(
    "patient_id",
    "age",
    "gender",
    "pathological_stage",
    "histological_grade",
    "PFI_time_days",
    "PFI_event"
  ),
  
  source = c(
    "TCGA patient barcode",
    "TCGA-CDR",
    "TCGA-CDR",
    "TCGA-CDR",
    "TCGA-CDR",
    "TCGA-CDR",
    "TCGA-CDR"
  ),
  
  data_type = c(
    "Identifier",
    "Continuous",
    "Categorical",
    "Ordinal",
    "Ordinal",
    "Continuous",
    "Binary"
  ),
  
  role = c(
    "Alignment only",
    "Predictor",
    "Predictor",
    "Predictor",
    "Predictor",
    "Survival outcome",
    "Survival outcome"
  ),
  
  description = c(
    "Unique patient identifier",
    "Age at initial pathological diagnosis",
    "Recorded gender",
    "AJCC pathological tumor stage",
    "Histological tumor grade",
    "Progression-free interval in days",
    "PFI event: 1=event, 0=censored"
  ),
  
  stringsAsFactors = FALSE
)

write.csv(
  feature_dictionary,
  file.path(
    analysis_dir,
    "TCGA_KIRC_feature_dictionary.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 20. VERIFY PREDICTOR WHITELIST
# ==========================================================

expected_columns <- c(
  "patient_id",
  predictor_names
)

stopifnot(
  identical(
    names(clinical_modeling),
    expected_columns
  )
)

# Outcomes are stored separately from predictors.

# ==========================================================
# 21. SAVE MASTER CLINICAL FEATURES
# ==========================================================

saveRDS(
  clinical_features,
  file.path(
    analysis_dir,
    "TCGA_KIRC_clinical_features_master_531.rds"
  )
)

write.csv(
  clinical_features,
  file.path(
    analysis_dir,
    "TCGA_KIRC_clinical_features_master_531.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 22. SAVE PRIMARY MODELING OBJECTS
# ==========================================================

saveRDS(
  clinical_modeling,
  file.path(
    analysis_dir,
    "TCGA_KIRC_clinical_modeling_529.rds"
  )
)

write.csv(
  clinical_modeling,
  file.path(
    analysis_dir,
    "TCGA_KIRC_clinical_modeling_529.csv"
  ),
  row.names = FALSE
)

saveRDS(
  survival_modeling,
  file.path(
    analysis_dir,
    "TCGA_KIRC_survival_modeling_529.rds"
  )
)

write.csv(
  survival_modeling,
  file.path(
    analysis_dir,
    "TCGA_KIRC_survival_modeling_529.csv"
  ),
  row.names = FALSE
)

write.csv(
  sample_map_modeling,
  file.path(
    analysis_dir,
    "TCGA_KIRC_sample_map_modeling_529.csv"
  ),
  row.names = FALSE
)

write.csv(
  excluded_patients,
  file.path(
    results_dir,
    "TCGA_KIRC_modeling_excluded_patients.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 23. SAVE PATIENT AND GENE IDENTIFIERS
# ==========================================================

write.csv(
  data.frame(
    patient_id = modeling_ids
  ),
  file.path(
    analysis_dir,
    "TCGA_KIRC_modeling_patient_ids.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    gene_id = reference_gene_ids
  ),
  file.path(
    analysis_dir,
    "TCGA_KIRC_modeling_gene_ids.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 24. PRIMARY COHORT FOLLOW-UP SUMMARY
# ==========================================================

reverse_km_modeling <- survfit(
  Surv(
    PFI_time_days,
    1 - PFI_event
  ) ~ 1,
  data = survival_modeling
)

followup_summary <- summary(
  reverse_km_modeling
)$table

followup_days <- as.numeric(
  followup_summary["median"]
)

# ==========================================================
# 25. FINAL ANALYTICAL COHORT SUMMARY
# ==========================================================

analysis_summary <- data.frame(
  master_patients = nrow(clinical_features),
  
  modeling_patients = nrow(clinical_modeling),
  
  excluded_zero_day_patients =
    nrow(excluded_patients),
  
  clinical_predictors =
    length(predictor_names),
  
  RNA_features =
    length(reference_gene_ids),
  
  PFI_events =
    sum(survival_modeling$PFI_event == 1),
  
  PFI_censored =
    sum(survival_modeling$PFI_event == 0),
  
  event_rate =
    mean(survival_modeling$PFI_event),
  
  complete_clinical_cases =
    sum(complete_clinical_cases),
  
  incomplete_clinical_cases =
    sum(!complete_clinical_cases),
  
  median_followup_days =
    followup_days,
  
  median_followup_years =
    followup_days / 365.25,
  
  clinical_alignment =
    identical(
      clinical_modeling$patient_id,
      modeling_ids
    ),
  
  all_RNA_aligned =
    all(
      rna_modeling_audit$patient_alignment
    )
)

write.csv(
  analysis_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_analytical_cohort_summary.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 26. SAVE REPRODUCIBILITY INFORMATION
# ==========================================================

capture.output(
  sessionInfo(),
  file = file.path(
    results_dir,
    "sessionInfo_clinical_feature_engineering.txt"
  )
)

# ==========================================================
# 27. FINAL SCREEN REPORT
# ==========================================================

cat("\n")

cat("====================================================\n")
cat("CLINICAL FEATURE ENGINEERING COMPLETE\n")
cat("====================================================\n")

print(
  analysis_summary
)

cat("\nCLINICAL MISSINGNESS\n")

print(
  missingness_modeling
)

cat("\nUNMAPPED CLINICAL VALUES\n")

print(
  unmapped_values
)

cat("\nAGE SUMMARY\n")

print(
  age_summary
)

cat("\nCATEGORICAL SUMMARY\n")

print(
  categorical_summary
)

cat("\nRNA MODELING AUDIT\n")

print(
  rna_modeling_audit
)

cat("\nFEATURE DICTIONARY\n")

print(
  feature_dictionary
)

cat("\nAnalytical files saved to:\n")

cat(
  analysis_dir,
  "\n"
)

cat("\n====================================================\n")
cat("SCRIPT 05 COMPLETE\n")
cat("====================================================\n")





