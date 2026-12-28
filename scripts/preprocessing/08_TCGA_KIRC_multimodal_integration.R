############################################################
# TCGA-KIRC MULTIMODAL TRANSFORMER PROJECT
#
# SCRIPT 08
# CLINICAL PREPROCESSING
# AND MULTIMODAL DATA INTEGRATION
############################################################


# ==========================================================
# 1. PROJECT DIRECTORIES
# ==========================================================

project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

analysis_dir <- file.path(
  project_dir, "data", "analysis"
)

design_dir <- file.path(
  project_dir, "data", "experimental_design"
)

genomic_dir <- file.path(
  project_dir, "data", "genomic_preprocessing"
)

multimodal_dir <- file.path(
  project_dir, "data", "multimodal_modeling"
)

results_dir <- file.path(
  project_dir, "results"
)

dir.create(
  multimodal_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

setwd(project_dir)

pipeline_start_time <- Sys.time()


# ==========================================================
# 2. CLINICAL PREPROCESSING CONFIGURATION
# ==========================================================

config <- list(
  
  seed = 2027L,
  
  clinical_predictors = c(
    "age",
    "gender",
    "pathological_stage",
    "histological_grade"
  ),
  
  gender_levels = c(
    "Female", "Male"
  ),
  
  stage_levels = c(
    "I", "II", "III", "IV"
  ),
  
  grade_levels = c(
    "G1", "G2", "G3", "G4"
  ),
  
  age_imputation = "Training median",
  
  categorical_imputation = "Training mode",
  
  age_scaling = "Training mean and SD",
  
  categorical_encoding = "Reference dummy encoding",
  
  transformer_encoding = "Zero-based categorical indices",
  
  preprocessing_policy = "Training partitions only",
  
  export_python_csv = TRUE
)

saveRDS(
  config,
  file.path(
    multimodal_dir,
    "TCGA_KIRC_clinical_preprocessing_config.rds"
  )
)

set.seed(config$seed)


# ==========================================================
# 3. LOAD CLINICAL AND SURVIVAL DATA
# ==========================================================

clinical_data <- readRDS(
  file.path(
    analysis_dir,
    "TCGA_KIRC_clinical_modeling_529.rds"
  )
)

survival_data <- readRDS(
  file.path(
    analysis_dir,
    "TCGA_KIRC_survival_modeling_529.rds"
  )
)

nested_cv <- readRDS(
  file.path(
    design_dir,
    "TCGA_KIRC_nested_cv_partitions.rds"
  )
)

genomic_summary <- read.csv(
  file.path(
    results_dir,
    "TCGA_KIRC_genomic_preprocessing_summary.csv"
  ),
  stringsAsFactors = FALSE
)

patient_ids <- as.character(
  clinical_data$patient_id
)


# ==========================================================
# 4. VERIFY ANALYTICAL DATA INTEGRITY
# ==========================================================

stopifnot(
  
  nrow(clinical_data) == 529,
  
  nrow(survival_data) == 529,
  
  !anyNA(patient_ids),
  
  !anyDuplicated(patient_ids),
  
  identical(
    patient_ids,
    as.character(survival_data$patient_id)
  ),
  
  all(
    config$clinical_predictors %in%
      names(clinical_data)
  ),
  
  all(
    survival_data$PFI_event %in% c(0, 1)
  ),
  
  all(
    is.finite(survival_data$PFI_time_days)
  ),
  
  all(
    survival_data$PFI_time_days > 0
  ),
  
  sum(survival_data$PFI_event) == 159,
  
  length(nested_cv) == 5,
  
  nrow(genomic_summary) == 30,
  
  all(genomic_summary$patient_overlap == 0),
  
  all(genomic_summary$selected_genes == 2000),
  
  all(genomic_summary$PCA_components == 50)
)

cat("\nAnalytical data integrity verified.\n")


# ==========================================================
# 5. STANDARDIZE CLINICAL CATEGORY LABELS
# ==========================================================

# This is deterministic label harmonization.
# No statistical parameters are estimated here.

clean_category <- function(x) {
  
  x <- toupper(trimws(as.character(x)))
  
  x[x %in% c(
    "", "NA", "N/A", "UNKNOWN",
    "NOT REPORTED", "NOT AVAILABLE",
    "[NOT AVAILABLE]", "GX"
  )] <- NA_character_
  
  x
}

gender_raw <- clean_category(
  clinical_data$gender
)

stage_raw <- clean_category(
  clinical_data$pathological_stage
)

grade_raw <- clean_category(
  clinical_data$histological_grade
)

gender_raw[gender_raw == "F"] <- "FEMALE"
gender_raw[gender_raw == "M"] <- "MALE"

stage_raw <- sub(
  "^STAGE\\s*",
  "",
  stage_raw
)

stage_map <- c(
  "1" = "I",
  "2" = "II",
  "3" = "III",
  "4" = "IV"
)

stage_index <- stage_raw %in% names(stage_map)

stage_raw[stage_index] <- unname(
  stage_map[stage_raw[stage_index]]
)

grade_raw <- sub(
  "^GRADE\\s*",
  "",
  grade_raw
)

grade_index <- grade_raw %in% as.character(1:4)

grade_raw[grade_index] <- paste0(
  "G",
  grade_raw[grade_index]
)

stopifnot(
  
  all(
    is.na(gender_raw) |
      gender_raw %in% c("FEMALE", "MALE")
  ),
  
  all(
    is.na(stage_raw) |
      stage_raw %in% config$stage_levels
  ),
  
  all(
    is.na(grade_raw) |
      grade_raw %in% config$grade_levels
  )
)

clinical_data$gender <- ifelse(
  is.na(gender_raw),
  NA_character_,
  ifelse(
    gender_raw == "MALE",
    "Male",
    "Female"
  )
)

clinical_data$pathological_stage <- stage_raw

clinical_data$histological_grade <- grade_raw

clinical_data$age <- suppressWarnings(
  as.numeric(as.character(clinical_data$age))
)

stopifnot(
  all(
    is.na(clinical_data$age) |
      (
        is.finite(clinical_data$age) &
          clinical_data$age > 0 &
          clinical_data$age <= 120
      )
  )
)


# ==========================================================
# 6. VERIFY CLINICAL MISSINGNESS
# ==========================================================

missingness_summary <- data.frame(
  
  variable = config$clinical_predictors,
  
  missing_count = sapply(
    clinical_data[, config$clinical_predictors],
    function(x) sum(is.na(x))
  ),
  
  missing_percentage = sapply(
    clinical_data[, config$clinical_predictors],
    function(x) 100 * mean(is.na(x))
  ),
  
  row.names = NULL
)

stopifnot(
  identical(
    as.integer(missingness_summary$missing_count),
    c(0L, 0L, 3L, 8L)
  )
)

write.csv(
  missingness_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_clinical_preprocessing_missingness.csv"
  ),
  row.names = FALSE
)

cat("\nCLINICAL MISSINGNESS\n")

print(missingness_summary)


# ==========================================================
# 7. FUNCTION: EXTRACT CLINICAL PATIENTS
# ==========================================================

extract_clinical_data <- function(ids) {
  
  ids <- as.character(ids)
  
  stopifnot(
    !anyNA(ids),
    !anyDuplicated(ids)
  )
  
  index <- match(
    ids,
    clinical_data$patient_id
  )
  
  stopifnot(!anyNA(index))
  
  output <- clinical_data[
    index,
    c(
      "patient_id",
      config$clinical_predictors
    ),
    drop = FALSE
  ]
  
  rownames(output) <- NULL
  
  stopifnot(
    identical(
      as.character(output$patient_id),
      ids
    )
  )
  
  output
}


# ==========================================================
# 8. FUNCTION: EXTRACT SURVIVAL OUTCOMES
# ==========================================================

extract_survival_data <- function(ids) {
  
  ids <- as.character(ids)
  
  index <- match(
    ids,
    survival_data$patient_id
  )
  
  stopifnot(!anyNA(index))
  
  output <- survival_data[
    index,
    c(
      "patient_id",
      "PFI_time_days",
      "PFI_event"
    ),
    drop = FALSE
  ]
  
  rownames(output) <- NULL
  
  stopifnot(
    identical(
      as.character(output$patient_id),
      ids
    )
  )
  
  output
}


# ==========================================================
# 9. FUNCTION: TRAINING MODE
# ==========================================================

calculate_mode <- function(x, allowed_levels) {
  
  observed <- x[!is.na(x)]
  
  if (length(observed) == 0) {
    
    stop("Cannot estimate mode: all values missing.")
  }
  
  frequencies <- table(
    factor(
      observed,
      levels = allowed_levels
    )
  )
  
  # Ties are resolved by the predefined category order.
  
  names(frequencies)[which.max(frequencies)]
}


# ==========================================================
# 10. FUNCTION: FIT CLINICAL PREPROCESSOR
#
# Only training data are supplied to this function.
# ==========================================================

fit_clinical_preprocessor <- function(
    training_data
) {
  
  stopifnot(
    nrow(training_data) > 1,
    !anyDuplicated(training_data$patient_id)
  )
  
  if (all(is.na(training_data$age))) {
    
    stop("All training ages are missing.")
  }
  
  
  # --------------------------------------------------------
  # 10.1 ESTIMATE TRAINING IMPUTATION PARAMETERS
  # --------------------------------------------------------
  
  age_median <- median(
    training_data$age,
    na.rm = TRUE
  )
  
  gender_mode <- calculate_mode(
    training_data$gender,
    config$gender_levels
  )
  
  stage_mode <- calculate_mode(
    training_data$pathological_stage,
    config$stage_levels
  )
  
  grade_mode <- calculate_mode(
    training_data$histological_grade,
    config$grade_levels
  )
  
  
  # --------------------------------------------------------
  # 10.2 IMPUTE TRAINING AGE
  # --------------------------------------------------------
  
  imputed_age <- training_data$age
  
  imputed_age[is.na(imputed_age)] <-
    age_median
  
  
  # --------------------------------------------------------
  # 10.3 ESTIMATE TRAINING SCALING PARAMETERS
  # --------------------------------------------------------
  
  age_mean <- mean(imputed_age)
  
  age_sd <- sd(imputed_age)
  
  stopifnot(
    is.finite(age_mean),
    is.finite(age_sd),
    age_sd > 0
  )
  
  
  # --------------------------------------------------------
  # 10.4 SAVE FITTED PARAMETERS
  # --------------------------------------------------------
  
  preprocessor <- list(
    
    training_patient_ids =
      as.character(training_data$patient_id),
    
    age_median = age_median,
    
    age_mean = age_mean,
    
    age_sd = age_sd,
    
    gender_mode = gender_mode,
    
    stage_mode = stage_mode,
    
    grade_mode = grade_mode,
    
    gender_levels =
      config$gender_levels,
    
    stage_levels =
      config$stage_levels,
    
    grade_levels =
      config$grade_levels,
    
    feature_names = c(
      "age_z",
      "gender_Male",
      "stage_II",
      "stage_III",
      "stage_IV",
      "grade_G2",
      "grade_G3",
      "grade_G4"
    )
  )
  
  preprocessor
}


# ==========================================================
# 11. FUNCTION: APPLY CLINICAL PREPROCESSOR
#
# No statistical parameters are estimated here.
# ==========================================================

apply_clinical_preprocessor <- function(
    data,
    preprocessor
) {
  
  ids <- as.character(data$patient_id)
  
  stopifnot(
    !anyNA(ids),
    !anyDuplicated(ids)
  )
  
  processed <- data
  
  missing_before <- colSums(
    is.na(
      processed[, config$clinical_predictors]
    )
  )
  
  
  # --------------------------------------------------------
  # 11.1 APPLY FITTED IMPUTATION PARAMETERS
  # --------------------------------------------------------
  
  processed$age[
    is.na(processed$age)
  ] <- preprocessor$age_median
  
  processed$gender[
    is.na(processed$gender)
  ] <- preprocessor$gender_mode
  
  processed$pathological_stage[
    is.na(processed$pathological_stage)
  ] <- preprocessor$stage_mode
  
  processed$histological_grade[
    is.na(processed$histological_grade)
  ] <- preprocessor$grade_mode
  
  stopifnot(
    !anyNA(
      processed[, config$clinical_predictors]
    )
  )
  
  
  # --------------------------------------------------------
  # 11.2 STANDARDIZE AGE
  # --------------------------------------------------------
  
  age_z <- (
    processed$age -
      preprocessor$age_mean
  ) / preprocessor$age_sd
  
  
  # --------------------------------------------------------
  # 11.3 REFERENCE-CATEGORY DUMMY ENCODING
  # --------------------------------------------------------
  
  clinical_matrix <- cbind(
    
    age_z = age_z,
    
    gender_Male = as.integer(
      processed$gender == "Male"
    ),
    
    stage_II = as.integer(
      processed$pathological_stage == "II"
    ),
    
    stage_III = as.integer(
      processed$pathological_stage == "III"
    ),
    
    stage_IV = as.integer(
      processed$pathological_stage == "IV"
    ),
    
    grade_G2 = as.integer(
      processed$histological_grade == "G2"
    ),
    
    grade_G3 = as.integer(
      processed$histological_grade == "G3"
    ),
    
    grade_G4 = as.integer(
      processed$histological_grade == "G4"
    )
  )
  
  storage.mode(clinical_matrix) <- "double"
  
  rownames(clinical_matrix) <- ids
  
  stopifnot(
    
    ncol(clinical_matrix) == 8,
    
    all(is.finite(clinical_matrix)),
    
    identical(
      colnames(clinical_matrix),
      preprocessor$feature_names
    )
  )
  
  
  # --------------------------------------------------------
  # 11.4 TRANSFORMER CONTINUOUS INPUT
  # --------------------------------------------------------
  
  transformer_continuous <- matrix(
    
    age_z,
    
    ncol = 1,
    
    dimnames = list(
      ids,
      "age_z"
    )
  )
  
  
  # --------------------------------------------------------
  # 11.5 TRANSFORMER CATEGORICAL INPUT
  #
  # Zero-based indices are compatible with
  # Python embedding layers.
  # --------------------------------------------------------
  
  transformer_categorical <- cbind(
    
    gender = match(
      processed$gender,
      preprocessor$gender_levels
    ) - 1L,
    
    stage = match(
      processed$pathological_stage,
      preprocessor$stage_levels
    ) - 1L,
    
    grade = match(
      processed$histological_grade,
      preprocessor$grade_levels
    ) - 1L
  )
  
  storage.mode(
    transformer_categorical
  ) <- "integer"
  
  rownames(
    transformer_categorical
  ) <- ids
  
  stopifnot(
    
    !anyNA(transformer_categorical),
    
    all(
      transformer_categorical[, "gender"] %in% 0:1
    ),
    
    all(
      transformer_categorical[, "stage"] %in% 0:3
    ),
    
    all(
      transformer_categorical[, "grade"] %in% 0:3
    )
  )
  
  
  # --------------------------------------------------------
  # 11.6 RETURN PROCESSED CLINICAL REPRESENTATIONS
  # --------------------------------------------------------
  
  list(
    
    patient_ids = ids,
    
    clinical_matrix =
      clinical_matrix,
    
    transformer_continuous =
      transformer_continuous,
    
    transformer_categorical =
      transformer_categorical,
    
    imputed_clinical_data =
      processed,
    
    missing_before =
      missing_before,
    
    missing_after = colSums(
      is.na(
        processed[, config$clinical_predictors]
      )
    )
  )
}


# ==========================================================
# 12. FUNCTION: LOAD AND VERIFY GENOMIC REPRESENTATION
# ==========================================================

load_genomic_representation <- function(
    filename,
    expected_ids
) {
  
  genomic <- readRDS(filename)
  
  expected_ids <- as.character(expected_ids)
  
  stopifnot(
    
    identical(
      as.character(genomic$patient_ids),
      expected_ids
    ),
    
    identical(
      rownames(genomic$genes),
      expected_ids
    ),
    
    identical(
      rownames(genomic$PCA),
      expected_ids
    ),
    
    ncol(genomic$genes) == 2000,
    
    ncol(genomic$PCA) == 50,
    
    nrow(genomic$genes) ==
      length(expected_ids),
    
    nrow(genomic$PCA) ==
      length(expected_ids),
    
    !anyDuplicated(
      colnames(genomic$genes)
    ),
    
    all(is.finite(genomic$genes)),
    
    all(is.finite(genomic$PCA))
  )
  
  genomic
}


# ==========================================================
# 13. FUNCTION: INTEGRATE CLINICAL AND GENOMIC DATA
# ==========================================================

integrate_modalities <- function(
    clinical,
    genomic
) {
  
  ids <- clinical$patient_ids
  
  stopifnot(
    
    identical(
      ids,
      as.character(genomic$patient_ids)
    ),
    
    identical(
      rownames(clinical$clinical_matrix),
      ids
    ),
    
    identical(
      rownames(genomic$genes),
      ids
    ),
    
    identical(
      rownames(genomic$PCA),
      ids
    )
  )
  
  clinical_matrix <-
    clinical$clinical_matrix
  
  gene_matrix <-
    genomic$genes
  
  PCA_matrix <-
    genomic$PCA
  
  multimodal_genes <- cbind(
    clinical_matrix,
    gene_matrix
  )
  
  multimodal_PCA <- cbind(
    clinical_matrix,
    PCA_matrix
  )
  
  stopifnot(
    
    ncol(clinical_matrix) == 8,
    
    ncol(gene_matrix) == 2000,
    
    ncol(PCA_matrix) == 50,
    
    ncol(multimodal_genes) == 2008,
    
    ncol(multimodal_PCA) == 58,
    
    !anyDuplicated(
      colnames(multimodal_genes)
    ),
    
    !anyDuplicated(
      colnames(multimodal_PCA)
    ),
    
    all(is.finite(multimodal_genes)),
    
    all(is.finite(multimodal_PCA)),
    
    identical(
      rownames(multimodal_genes),
      ids
    ),
    
    identical(
      rownames(multimodal_PCA),
      ids
    )
  )
  
  list(
    
    patient_ids = ids,
    
    clinical = clinical_matrix,
    
    genomic_genes = gene_matrix,
    
    genomic_PCA = PCA_matrix,
    
    multimodal_genes = multimodal_genes,
    
    multimodal_PCA = multimodal_PCA,
    
    transformer = list(
      
      clinical_continuous =
        clinical$transformer_continuous,
      
      clinical_categorical =
        clinical$transformer_categorical,
      
      genomic_genes =
        gene_matrix,
      
      genomic_PCA =
        PCA_matrix
    )
  )
}


# ==========================================================
# 14. FUNCTION: EXPORT MATRIX TO CSV
# ==========================================================

export_matrix <- function(
    matrix_data,
    filename
) {
  
  stopifnot(
    !is.null(rownames(matrix_data)),
    !anyDuplicated(rownames(matrix_data))
  )
  
  output <- data.frame(
    
    patient_id = rownames(matrix_data),
    
    as.data.frame(
      matrix_data,
      check.names = FALSE
    ),
    
    check.names = FALSE,
    
    row.names = NULL
  )
  
  write.csv(
    output,
    filename,
    row.names = FALSE
  )
}


# ==========================================================
# 15. FUNCTION: SAVE CROSS-PLATFORM MODELING DATA
# ==========================================================

export_modeling_data <- function(
    integrated,
    outcomes,
    output_dir
) {
  
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  stopifnot(
    identical(
      integrated$patient_ids,
      as.character(outcomes$patient_id)
    )
  )
  
  
  # --------------------------------------------------------
  # 15.1 SAVE R MODELING OBJECTS
  # --------------------------------------------------------
  
  saveRDS(
    integrated,
    file.path(
      output_dir,
      "modeling_predictors.rds"
    ),
    compress = TRUE
  )
  
  saveRDS(
    outcomes,
    file.path(
      output_dir,
      "survival_outcomes.rds"
    )
  )
  
  
  # --------------------------------------------------------
  # 15.2 SAVE PYTHON-COMPATIBLE DATA
  # --------------------------------------------------------
  
  if (config$export_python_csv) {
    
    export_matrix(
      integrated$clinical,
      file.path(
        output_dir,
        "clinical_features.csv"
      )
    )
    
    export_matrix(
      integrated$genomic_genes,
      file.path(
        output_dir,
        "genomic_gene_features.csv"
      )
    )
    
    export_matrix(
      integrated$genomic_PCA,
      file.path(
        output_dir,
        "genomic_PCA_features.csv"
      )
    )
    
    export_matrix(
      integrated$transformer$clinical_continuous,
      file.path(
        output_dir,
        "transformer_clinical_continuous.csv"
      )
    )
    
    export_matrix(
      integrated$transformer$clinical_categorical,
      file.path(
        output_dir,
        "transformer_clinical_categorical.csv"
      )
    )
    
    write.csv(
      outcomes,
      file.path(
        output_dir,
        "survival_outcomes.csv"
      ),
      row.names = FALSE
    )
  }
  
  invisible(TRUE)
}


# ==========================================================
# 16. FUNCTION: PROCESS ONE EXPERIMENTAL PARTITION
# ==========================================================

process_partition <- function(
    
  training_ids,
  
  evaluation_ids,
  
  outer_test_ids,
  
  outer_fold,
  
  inner_fold = NA_integer_,
  
  partition_type,
  
  genomic_partition_dir,
  
  output_dir
) {
  
  training_ids <- as.character(training_ids)
  
  evaluation_ids <- as.character(evaluation_ids)
  
  outer_test_ids <- as.character(outer_test_ids)
  
  cat("\n============================================\n")
  
  cat("Partition:", partition_type, "\n")
  
  cat("Outer fold:", outer_fold, "\n")
  
  cat("Inner fold:", inner_fold, "\n")
  
  cat("Training patients:", length(training_ids), "\n")
  
  cat("Evaluation patients:", length(evaluation_ids), "\n")
  
  
  # --------------------------------------------------------
  # 16.1 VERIFY PATIENT INDEPENDENCE
  # --------------------------------------------------------
  
  patient_overlap <- length(
    intersect(training_ids, evaluation_ids)
  )
  
  stopifnot(
    
    patient_overlap == 0,
    
    !anyDuplicated(training_ids),
    
    !anyDuplicated(evaluation_ids),
    
    length(
      intersect(training_ids, outer_test_ids)
    ) == 0
  )
  
  if (partition_type == "inner_training_validation") {
    
    stopifnot(
      length(
        intersect(evaluation_ids, outer_test_ids)
      ) == 0
    )
    
  } else {
    
    stopifnot(
      setequal(evaluation_ids, outer_test_ids)
    )
  }
  
  
  # --------------------------------------------------------
  # 16.2 EXTRACT CLINICAL DATA
  # --------------------------------------------------------
  
  training_clinical <- extract_clinical_data(
    training_ids
  )
  
  evaluation_clinical <- extract_clinical_data(
    evaluation_ids
  )
  
  
  # --------------------------------------------------------
  # 16.3 FIT TRAINING-ONLY CLINICAL PREPROCESSOR
  # --------------------------------------------------------
  
  clinical_preprocessor <-
    fit_clinical_preprocessor(
      training_clinical
    )
  
  stopifnot(
    
    identical(
      clinical_preprocessor$training_patient_ids,
      training_ids
    ),
    
    length(
      intersect(
        clinical_preprocessor$training_patient_ids,
        evaluation_ids
      )
    ) == 0
  )
  
  
  # --------------------------------------------------------
  # 16.4 APPLY FITTED CLINICAL TRANSFORMATIONS
  # --------------------------------------------------------
  
  training_clinical_processed <-
    apply_clinical_preprocessor(
      
      training_clinical,
      
      clinical_preprocessor
    )
  
  evaluation_clinical_processed <-
    apply_clinical_preprocessor(
      
      evaluation_clinical,
      
      clinical_preprocessor
    )
  
  
  # --------------------------------------------------------
  # 16.5 VERIFY CLINICAL STANDARDIZATION
  # --------------------------------------------------------
  
  training_age_z <-
    training_clinical_processed$
    clinical_matrix[, "age_z"]
  
  age_mean_error <- abs(
    mean(training_age_z)
  )
  
  age_sd_error <- abs(
    sd(training_age_z) - 1
  )
  
  stopifnot(
    
    age_mean_error < 1e-8,
    
    age_sd_error < 1e-8,
    
    sum(
      training_clinical_processed$missing_after
    ) == 0,
    
    sum(
      evaluation_clinical_processed$missing_after
    ) == 0
  )
  
  
  # --------------------------------------------------------
  # 16.6 VERIFY PATIENT-SPECIFIC TRANSFORMATION
  # --------------------------------------------------------
  
  single_patient <- apply_clinical_preprocessor(
    
    evaluation_clinical[1, , drop = FALSE],
    
    clinical_preprocessor
  )
  
  clinical_invariance <- isTRUE(
    all.equal(
      
      single_patient$clinical_matrix,
      
      evaluation_clinical_processed$
        clinical_matrix[1, , drop = FALSE],
      
      tolerance = 1e-8
    )
  )
  
  categorical_invariance <- identical(
    
    single_patient$transformer_categorical,
    
    evaluation_clinical_processed$
      transformer_categorical[1, , drop = FALSE]
  )
  
  stopifnot(
    clinical_invariance,
    categorical_invariance
  )
  
  
  # --------------------------------------------------------
  # 16.7 LOAD FITTED GENOMIC PREPROCESSOR
  # --------------------------------------------------------
  
  genomic_preprocessor <- readRDS(
    file.path(
      genomic_partition_dir,
      "genomic_preprocessor.rds"
    )
  )
  
  stopifnot(
    
    identical(
      as.character(
        genomic_preprocessor$training_patient_ids
      ),
      training_ids
    ),
    
    length(
      intersect(
        genomic_preprocessor$training_patient_ids,
        evaluation_ids
      )
    ) == 0,
    
    all(
      is.finite(genomic_preprocessor$gene_means)
    ),
    
    all(
      is.finite(genomic_preprocessor$gene_sds)
    ),
    
    all(
      genomic_preprocessor$gene_sds > 0
    )
  )
  
  
  # --------------------------------------------------------
  # 16.8 LOAD GENOMIC REPRESENTATIONS
  # --------------------------------------------------------
  
  training_genomic <-
    load_genomic_representation(
      
      file.path(
        genomic_partition_dir,
        "training_genomic_representation.rds"
      ),
      
      training_ids
    )
  
  evaluation_genomic <-
    load_genomic_representation(
      
      file.path(
        genomic_partition_dir,
        "evaluation_genomic_representation.rds"
      ),
      
      evaluation_ids
    )
  
  stopifnot(
    
    identical(
      colnames(training_genomic$genes),
      colnames(evaluation_genomic$genes)
    ),
    
    identical(
      colnames(training_genomic$genes),
      genomic_preprocessor$selected_genes
    ),
    
    identical(
      colnames(training_genomic$PCA),
      colnames(evaluation_genomic$PCA)
    )
  )
  
  
  # --------------------------------------------------------
  # 16.9 VERIFY SAVED PCA LOADINGS AND SCORES
  # --------------------------------------------------------
  
  rotation <- genomic_preprocessor$pca_rotation
  
  stopifnot(
    
    nrow(rotation) == 2000,
    
    ncol(rotation) == 50,
    
    all(is.finite(rotation)),
    
    identical(
      rownames(rotation),
      colnames(training_genomic$genes)
    )
  )
  
  orthogonality_error <- max(
    abs(
      crossprod(rotation) - diag(ncol(rotation))
    )
  )
  
  training_PCA_error <- max(
    abs(
      training_genomic$genes %*% rotation -
        training_genomic$PCA
    )
  )
  
  evaluation_PCA_error <- max(
    abs(
      evaluation_genomic$genes %*% rotation -
        evaluation_genomic$PCA
    )
  )
  
  stopifnot(
    
    orthogonality_error < 1e-6,
    
    training_PCA_error < 1e-8,
    
    evaluation_PCA_error < 1e-8
  )
  
  
  # --------------------------------------------------------
  # 16.10 INTEGRATE CLINICAL AND GENOMIC MODALITIES
  # --------------------------------------------------------
  
  training_integrated <- integrate_modalities(
    
    training_clinical_processed,
    
    training_genomic
  )
  
  evaluation_integrated <- integrate_modalities(
    
    evaluation_clinical_processed,
    
    evaluation_genomic
  )
  
  stopifnot(
    
    identical(
      colnames(training_integrated$clinical),
      colnames(evaluation_integrated$clinical)
    ),
    
    identical(
      colnames(training_integrated$multimodal_genes),
      colnames(evaluation_integrated$multimodal_genes)
    ),
    
    identical(
      colnames(training_integrated$multimodal_PCA),
      colnames(evaluation_integrated$multimodal_PCA)
    )
  )
  
  
  # --------------------------------------------------------
  # 16.11 EXTRACT SURVIVAL OUTCOMES
  # --------------------------------------------------------
  
  training_outcomes <- extract_survival_data(
    training_ids
  )
  
  evaluation_outcomes <- extract_survival_data(
    evaluation_ids
  )
  
  
  # --------------------------------------------------------
  # 16.12 VERIFY OUTCOMES ARE NOT PREDICTORS
  # --------------------------------------------------------
  
  forbidden_predictors <- c(
    
    "patient_id",
    
    "PFI_event",
    
    "PFI_time_days",
    
    "PFI_time_years",
    
    "OS_event",
    
    "OS_time_days"
  )
  
  stopifnot(
    
    !any(
      forbidden_predictors %in%
        colnames(
          training_integrated$multimodal_genes
        )
    ),
    
    !any(
      forbidden_predictors %in%
        colnames(
          training_integrated$multimodal_PCA
        )
    )
  )
  
  
  # --------------------------------------------------------
  # 16.13 CREATE PARTITION OUTPUT DIRECTORY
  # --------------------------------------------------------
  
  dir.create(
    
    output_dir,
    
    recursive = TRUE,
    
    showWarnings = FALSE
  )
  
  
  # --------------------------------------------------------
  # 16.14 SAVE FITTED CLINICAL PREPROCESSOR
  # --------------------------------------------------------
  
  saveRDS(
    
    clinical_preprocessor,
    
    file.path(
      output_dir,
      "clinical_preprocessor.rds"
    )
  )
  
  
  # --------------------------------------------------------
  # 16.15 SAVE CLINICAL IMPUTATION PARAMETERS
  # --------------------------------------------------------
  
  parameter_table <- data.frame(
    
    parameter = c(
      
      "age_median",
      
      "age_mean",
      
      "age_sd",
      
      "gender_mode",
      
      "stage_mode",
      
      "grade_mode"
    ),
    
    value = as.character(c(
      
      clinical_preprocessor$age_median,
      
      clinical_preprocessor$age_mean,
      
      clinical_preprocessor$age_sd,
      
      clinical_preprocessor$gender_mode,
      
      clinical_preprocessor$stage_mode,
      
      clinical_preprocessor$grade_mode
    ))
  )
  
  write.csv(
    
    parameter_table,
    
    file.path(
      output_dir,
      "clinical_preprocessing_parameters.csv"
    ),
    
    row.names = FALSE
  )
  
  
  # --------------------------------------------------------
  # 16.16 SAVE TRAINING DATA
  # --------------------------------------------------------
  
  export_modeling_data(
    
    training_integrated,
    
    training_outcomes,
    
    file.path(
      output_dir,
      "training"
    )
  )
  
  
  # --------------------------------------------------------
  # 16.17 SAVE HELD-OUT DATA
  # --------------------------------------------------------
  
  export_modeling_data(
    
    evaluation_integrated,
    
    evaluation_outcomes,
    
    file.path(
      output_dir,
      "evaluation"
    )
  )
  
  
  # --------------------------------------------------------
  # 16.18 CONSTRUCT IMPUTATION AUDIT
  # --------------------------------------------------------
  
  imputation_audit <- data.frame(
    
    outer_fold = outer_fold,
    
    inner_fold = inner_fold,
    
    variable = config$clinical_predictors,
    
    training_missing_before =
      as.integer(
        training_clinical_processed$missing_before
      ),
    
    training_missing_after =
      as.integer(
        training_clinical_processed$missing_after
      ),
    
    evaluation_missing_before =
      as.integer(
        evaluation_clinical_processed$missing_before
      ),
    
    evaluation_missing_after =
      as.integer(
        evaluation_clinical_processed$missing_after
      )
  )
  
  write.csv(
    
    imputation_audit,
    
    file.path(
      output_dir,
      "clinical_imputation_audit.csv"
    ),
    
    row.names = FALSE
  )
  
  
  # --------------------------------------------------------
  # 16.19 CONSTRUCT PARTITION SUMMARY
  # --------------------------------------------------------
  
  partition_summary <- data.frame(
    
    partition_type = partition_type,
    
    outer_fold = outer_fold,
    
    inner_fold = inner_fold,
    
    training_patients =
      length(training_ids),
    
    evaluation_patients =
      length(evaluation_ids),
    
    training_events =
      sum(training_outcomes$PFI_event),
    
    evaluation_events =
      sum(evaluation_outcomes$PFI_event),
    
    clinical_features =
      ncol(training_integrated$clinical),
    
    genomic_features =
      ncol(training_integrated$genomic_genes),
    
    PCA_features =
      ncol(training_integrated$genomic_PCA),
    
    multimodal_gene_features =
      ncol(training_integrated$multimodal_genes),
    
    multimodal_PCA_features =
      ncol(training_integrated$multimodal_PCA),
    
    training_missing_before =
      sum(
        training_clinical_processed$missing_before
      ),
    
    evaluation_missing_before =
      sum(
        evaluation_clinical_processed$missing_before
      ),
    
    training_missing_after =
      sum(
        training_clinical_processed$missing_after
      ),
    
    evaluation_missing_after =
      sum(
        evaluation_clinical_processed$missing_after
      ),
    
    training_age_mean_error =
      age_mean_error,
    
    training_age_sd_error =
      age_sd_error,
    
    PCA_orthogonality_error =
      orthogonality_error,
    
    training_PCA_reconstruction_error =
      training_PCA_error,
    
    evaluation_PCA_reconstruction_error =
      evaluation_PCA_error,
    
    patient_overlap =
      patient_overlap,
    
    clinical_invariance =
      clinical_invariance,
    
    categorical_invariance =
      categorical_invariance,
    
    patient_alignment = TRUE,
    
    stringsAsFactors = FALSE
  )
  
  write.csv(
    
    partition_summary,
    
    file.path(
      output_dir,
      "multimodal_partition_summary.csv"
    ),
    
    row.names = FALSE
  )
  
  cat("\nClinical features: 8\n")
  
  cat("Genomic features: 2000\n")
  
  cat("Multimodal gene features: 2008\n")
  
  cat("Multimodal PCA features: 58\n")
  
  cat(
    "Missing training values after imputation:",
    partition_summary$training_missing_after,
    "\n"
  )
  
  cat(
    "Missing evaluation values after imputation:",
    partition_summary$evaluation_missing_after,
    "\n"
  )
  
  cat(
    "Patient overlap:",
    patient_overlap,
    "\n"
  )
  
  cat("Partition integration completed.\n")
  
  list(
    
    summary = partition_summary,
    
    imputation = imputation_audit,
    
    parameters = data.frame(
      
      outer_fold = outer_fold,
      
      inner_fold = inner_fold,
      
      age_median =
        clinical_preprocessor$age_median,
      
      age_mean =
        clinical_preprocessor$age_mean,
      
      age_sd =
        clinical_preprocessor$age_sd,
      
      gender_mode =
        clinical_preprocessor$gender_mode,
      
      stage_mode =
        clinical_preprocessor$stage_mode,
      
      grade_mode =
        clinical_preprocessor$grade_mode
    )
  )
}


# ==========================================================
# 17. INITIALIZE EXPERIMENTAL RESULTS
# ==========================================================

summary_list <- list()

imputation_list <- list()

parameter_list <- list()

counter <- 1L


# ==========================================================
# 18. PROCESS ALL 30 EXPERIMENTAL PARTITIONS
# ==========================================================

for (outer_k in seq_len(5)) {
  
  current_outer <- nested_cv[[outer_k]]
  
  stopifnot(
    length(current_outer$inner_partitions) == 5
  )
  
  
  # --------------------------------------------------------
  # 18.1 PROCESS INNER TRAINING-VALIDATION PARTITIONS
  # --------------------------------------------------------
  
  for (inner_k in seq_len(5)) {
    
    current_inner <-
      current_outer$inner_partitions[[inner_k]]
    
    genomic_partition_dir <- file.path(
      
      genomic_dir,
      
      paste0("outer_fold_", outer_k),
      
      paste0("inner_fold_", inner_k)
    )
    
    output_dir <- file.path(
      
      multimodal_dir,
      
      paste0("outer_fold_", outer_k),
      
      paste0("inner_fold_", inner_k)
    )
    
    result <- process_partition(
      
      training_ids =
        current_inner$train_ids,
      
      evaluation_ids =
        current_inner$validation_ids,
      
      outer_test_ids =
        current_outer$test_ids,
      
      outer_fold =
        outer_k,
      
      inner_fold =
        inner_k,
      
      partition_type =
        "inner_training_validation",
      
      genomic_partition_dir =
        genomic_partition_dir,
      
      output_dir =
        output_dir
    )
    
    summary_list[[counter]] <-
      result$summary
    
    imputation_list[[counter]] <-
      result$imputation
    
    parameter_list[[counter]] <-
      result$parameters
    
    counter <- counter + 1L
    
    invisible(gc())
  }
  
  
  # --------------------------------------------------------
  # 18.2 PROCESS OUTER DEVELOPMENT-TEST PARTITION
  # --------------------------------------------------------
  
  genomic_partition_dir <- file.path(
    
    genomic_dir,
    
    paste0("outer_fold_", outer_k),
    
    "outer_refit"
  )
  
  output_dir <- file.path(
    
    multimodal_dir,
    
    paste0("outer_fold_", outer_k),
    
    "outer_refit"
  )
  
  result <- process_partition(
    
    training_ids =
      current_outer$development_ids,
    
    evaluation_ids =
      current_outer$test_ids,
    
    outer_test_ids =
      current_outer$test_ids,
    
    outer_fold =
      outer_k,
    
    inner_fold =
      NA_integer_,
    
    partition_type =
      "outer_development_test",
    
    genomic_partition_dir =
      genomic_partition_dir,
    
    output_dir =
      output_dir
  )
  
  summary_list[[counter]] <-
    result$summary
  
  imputation_list[[counter]] <-
    result$imputation
  
  parameter_list[[counter]] <-
    result$parameters
  
  counter <- counter + 1L
  
  invisible(gc())
}


# ==========================================================
# 19. COMBINE ALL PARTITION RESULTS
# ==========================================================

multimodal_summary <- do.call(
  rbind,
  summary_list
)

imputation_summary <- do.call(
  rbind,
  imputation_list
)

clinical_parameter_summary <- do.call(
  rbind,
  parameter_list
)

rownames(multimodal_summary) <- NULL

rownames(imputation_summary) <- NULL

rownames(clinical_parameter_summary) <- NULL


# ==========================================================
# 20. FINAL MULTIMODAL QUALITY CONTROL
# ==========================================================

stopifnot(
  
  nrow(multimodal_summary) == 30,
  
  nrow(imputation_summary) == 120,
  
  sum(
    multimodal_summary$partition_type ==
      "inner_training_validation"
  ) == 25,
  
  sum(
    multimodal_summary$partition_type ==
      "outer_development_test"
  ) == 5,
  
  all(
    multimodal_summary$clinical_features == 8
  ),
  
  all(
    multimodal_summary$genomic_features == 2000
  ),
  
  all(
    multimodal_summary$PCA_features == 50
  ),
  
  all(
    multimodal_summary$multimodal_gene_features ==
      2008
  ),
  
  all(
    multimodal_summary$multimodal_PCA_features ==
      58
  ),
  
  all(
    multimodal_summary$training_missing_after == 0
  ),
  
  all(
    multimodal_summary$evaluation_missing_after == 0
  ),
  
  all(
    multimodal_summary$patient_overlap == 0
  ),
  
  all(
    multimodal_summary$clinical_invariance
  ),
  
  all(
    multimodal_summary$categorical_invariance
  ),
  
  all(
    multimodal_summary$patient_alignment
  ),
  
  all(
    multimodal_summary$PCA_orthogonality_error <
      1e-6
  ),
  
  all(
    multimodal_summary$training_PCA_reconstruction_error <
      1e-8
  ),
  
  all(
    multimodal_summary$evaluation_PCA_reconstruction_error <
      1e-8
  )
)

cat("\nALL MULTIMODAL QUALITY CONTROL CHECKS PASSED.\n")


# ==========================================================
# 21. SAVE FEATURE DICTIONARY
# ==========================================================

feature_dictionary <- data.frame(
  
  feature = c(
    
    "age_z",
    
    "gender_Male",
    
    "stage_II",
    
    "stage_III",
    
    "stage_IV",
    
    "grade_G2",
    
    "grade_G3",
    
    "grade_G4"
  ),
  
  original_variable = c(
    
    "age",
    
    "gender",
    
    rep("pathological_stage", 3),
    
    rep("histological_grade", 3)
  ),
  
  encoding = c(
    
    "Training-standardized continuous",
    
    rep("Binary indicator", 7)
  ),
  
  reference_category = c(
    
    NA,
    
    "Female",
    
    rep("Stage I", 3),
    
    rep("Grade G1", 3)
  )
)

write.csv(
  
  feature_dictionary,
  
  file.path(
    multimodal_dir,
    "TCGA_KIRC_clinical_feature_dictionary.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 22. SAVE TRANSFORMER CATEGORY DICTIONARY
# ==========================================================

transformer_dictionary <- rbind(
  
  data.frame(
    
    variable = "gender",
    
    category = config$gender_levels,
    
    embedding_index = 0:1,
    
    cardinality = 2
  ),
  
  data.frame(
    
    variable = "stage",
    
    category = config$stage_levels,
    
    embedding_index = 0:3,
    
    cardinality = 4
  ),
  
  data.frame(
    
    variable = "grade",
    
    category = config$grade_levels,
    
    embedding_index = 0:3,
    
    cardinality = 4
  )
)

write.csv(
  
  transformer_dictionary,
  
  file.path(
    multimodal_dir,
    "TCGA_KIRC_transformer_category_dictionary.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 23. SAVE MULTIMODAL QUALITY CONTROL REPORTS
# ==========================================================

write.csv(
  
  multimodal_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_multimodal_integration_summary.csv"
  ),
  
  row.names = FALSE
)

write.csv(
  
  imputation_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_clinical_imputation_audit.csv"
  ),
  
  row.names = FALSE
)

write.csv(
  
  clinical_parameter_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_clinical_preprocessing_parameters.csv"
  ),
  
  row.names = FALSE
)

saveRDS(
  
  multimodal_summary,
  
  file.path(
    multimodal_dir,
    "TCGA_KIRC_multimodal_integration_summary.rds"
  )
)


# ==========================================================
# 24. SAVE CLINICAL IMPUTATION FIGURE
# ==========================================================

pdf(
  
  file.path(
    results_dir,
    "TCGA_KIRC_clinical_missingness.pdf"
  ),
  
  width = 9,
  
  height = 6
)

missingness_plot <- rbind(
  
  Before = missingness_summary$missing_count,
  
  After = rep(0, 4)
)

colnames(missingness_plot) <- c(
  
  "Age",
  
  "Gender",
  
  "Stage",
  
  "Grade"
)

barplot(
  
  missingness_plot,
  
  beside = TRUE,
  
  col = c(
    "#D97706",
    "#0D9488"
  ),
  
  ylim = c(
    0,
    max(missingness_plot) + 3
  ),
  
  main = "Clinical Missingness Before and After Imputation",
  
  ylab = "Number of missing values",
  
  legend.text = c(
    "Original cohort",
    "Processed partitions"
  ),
  
  args.legend = list(
    x = "topleft",
    bty = "n"
  )
)

dev.off()


# ==========================================================
# 25. SAVE MULTIMODAL DIMENSIONALITY FIGURE
# ==========================================================

representation_dimensions <- c(
  
  Clinical = 8,
  
  Genomic_PCA = 50,
  
  Multimodal_PCA = 58,
  
  Genomic_genes = 2000,
  
  Multimodal_genes = 2008
)

pdf(
  
  file.path(
    results_dir,
    "TCGA_KIRC_modeling_representation_dimensions.pdf"
  ),
  
  width = 10,
  
  height = 7
)

par(
  mar = c(8, 5, 4, 2)
)

bar_positions <- barplot(
  
  representation_dimensions,
  
  col = c(
    "#2563EB",
    "#0D9488",
    "#7C3AED",
    "#0D9488",
    "#7C3AED"
  ),
  
  ylim = c(0, 2300),
  
  las = 2,
  
  main = "Multimodal Modeling Representations",
  
  ylab = "Number of predictor features"
)

text(
  
  x = bar_positions,
  
  y = representation_dimensions + 55,
  
  labels = representation_dimensions,
  
  cex = 0.9
)

dev.off()


# ==========================================================
# 26. CONSTRUCT FINAL SUMMARY
# ==========================================================

pipeline_end_time <- Sys.time()

runtime_minutes <- as.numeric(
  difftime(
    pipeline_end_time,
    pipeline_start_time,
    units = "mins"
  )
)

final_summary <- data.frame(
  
  total_patients = 529,
  
  total_events = 159,
  
  total_censored = 370,
  
  processed_partitions =
    nrow(multimodal_summary),
  
  inner_partitions = sum(
    multimodal_summary$partition_type ==
      "inner_training_validation"
  ),
  
  outer_partitions = sum(
    multimodal_summary$partition_type ==
      "outer_development_test"
  ),
  
  clinical_features = 8,
  
  genomic_features = 2000,
  
  PCA_features = 50,
  
  multimodal_gene_features = 2008,
  
  multimodal_PCA_features = 58,
  
  original_missing_clinical_values =
    sum(missingness_summary$missing_count),
  
  total_remaining_missing_values =
    sum(multimodal_summary$training_missing_after) +
    sum(multimodal_summary$evaluation_missing_after),
  
  total_patient_overlap =
    sum(multimodal_summary$patient_overlap),
  
  maximum_age_mean_error =
    max(multimodal_summary$training_age_mean_error),
  
  maximum_age_sd_error =
    max(multimodal_summary$training_age_sd_error),
  
  maximum_PCA_orthogonality_error =
    max(multimodal_summary$PCA_orthogonality_error),
  
  maximum_PCA_score_error = max(
    
    multimodal_summary$
      training_PCA_reconstruction_error,
    
    multimodal_summary$
      evaluation_PCA_reconstruction_error
  ),
  
  all_clinical_invariance_checks_passed =
    all(multimodal_summary$clinical_invariance),
  
  all_categorical_invariance_checks_passed =
    all(multimodal_summary$categorical_invariance),
  
  all_patient_alignment_checks_passed =
    all(multimodal_summary$patient_alignment),
  
  runtime_minutes = runtime_minutes
)

write.csv(
  
  final_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_final_multimodal_integration_summary.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 27. SAVE REPRODUCIBILITY INFORMATION
# ==========================================================

capture.output(
  
  sessionInfo(),
  
  file = file.path(
    results_dir,
    "sessionInfo_multimodal_integration.txt"
  )
)


# ==========================================================
# 28. FINAL CONSOLE REPORT
# ==========================================================

cat("\n====================================================\n")

cat("CLINICAL PREPROCESSING AND MULTIMODAL INTEGRATION\n")

cat("====================================================\n")

cat("\nFINAL MULTIMODAL SUMMARY\n")

print(
  t(final_summary)
)

cat("\nOUTER FOLD INTEGRATION RESULTS\n")

outer_summary <- subset(
  
  multimodal_summary,
  
  partition_type == "outer_development_test"
)

print(
  
  outer_summary[
    ,
    c(
      
      "outer_fold",
      
      "training_patients",
      
      "evaluation_patients",
      
      "clinical_features",
      
      "genomic_features",
      
      "PCA_features",
      
      "multimodal_gene_features",
      
      "multimodal_PCA_features",
      
      "patient_overlap"
    )
  ]
)

cat("\nCLINICAL IMPUTATION PARAMETERS\n")

print(
  
  subset(
    clinical_parameter_summary,
    is.na(inner_fold)
  )
)

cat("\nOriginal clinical missing values:\n")

print(
  missingness_summary
)

cat("\nRemaining missing values:\n")

print(
  final_summary$total_remaining_missing_values
)

cat("\nMaximum PCA orthogonality error:\n")

print(
  final_summary$maximum_PCA_orthogonality_error
)

cat("\nMaximum PCA score reconstruction error:\n")

print(
  final_summary$maximum_PCA_score_error
)

cat("\nModeling datasets saved to:\n")

cat(multimodal_dir, "\n")

cat("\nResults saved to:\n")

cat(results_dir, "\n")

cat("\nRuntime in minutes:\n")

print(
  round(runtime_minutes, 2)
)

cat("\n====================================================\n")

cat("SCRIPT 08 COMPLETE\n")

cat("====================================================\n")






