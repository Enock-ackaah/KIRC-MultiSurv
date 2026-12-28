############################################################
# TCGA-KIRC MULTIMODAL TRANSFORMER PROJECT
#
# SCRIPT 07
# LEAKAGE-SAFE GENOMIC PREPROCESSING
# AND FEATURE ENGINEERING
############################################################


# ==========================================================
# 1. REQUIRED PACKAGES
# ==========================================================

required_packages <- c(
  "matrixStats",
  "irlba"
)

for (pkg in required_packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    
    stop("Missing dependency: ", pkg, ". Run scripts/tools/install_dependencies.R before analysis.")
  }
}

library(matrixStats)
library(irlba)


# ==========================================================
# 2. PROJECT DIRECTORIES
# ==========================================================

project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

analysis_dir <- file.path(
  project_dir, "data", "analysis"
)

design_dir <- file.path(
  project_dir, "data", "experimental_design"
)

preprocessing_dir <- file.path(
  project_dir, "data", "genomic_preprocessing"
)

results_dir <- file.path(
  project_dir, "results"
)

dir.create(
  preprocessing_dir,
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
# 3. PREPROCESSING CONFIGURATION
# ==========================================================

config <- list(
  
  seed = 2027L,
  
  minimum_TPM = 1,
  
  minimum_prevalence = 0.20,
  
  minimum_variance = 1e-6,
  
  maximum_genes = 2000L,
  
  maximum_PCA_components = 50L,
  
  expression_transformation = "log2(TPM + 1)",
  
  feature_selection = "Training variance",
  
  scaling = "Training mean and standard deviation",
  
  preprocessing_policy = "Training partitions only"
)

saveRDS(
  config,
  file.path(
    preprocessing_dir,
    "TCGA_KIRC_genomic_preprocessing_config.rds"
  )
)

RNGkind(
  kind = "Mersenne-Twister",
  normal.kind = "Inversion",
  sample.kind = "Rejection"
)

set.seed(config$seed)


# ==========================================================
# 4. LOAD ANALYTICAL DATA
# ==========================================================

cat("\nLoading analytical cohort...\n")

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

rna_log2 <- readRDS(
  file.path(
    analysis_dir,
    "TCGA_KIRC_RNA_log2TPM_modeling_529.rds"
  )
)

rna_log2 <- as.matrix(rna_log2)

storage.mode(rna_log2) <- "double"

patient_ids <- as.character(
  survival_data$patient_id
)

rna_patient_ids <- substr(
  colnames(rna_log2),
  1,
  12
)

gene_ids <- rownames(rna_log2)


# ==========================================================
# 5. VERIFY ANALYTICAL DATA INTEGRITY
# ==========================================================

stopifnot(
  
  nrow(rna_log2) == 60660,
  
  ncol(rna_log2) == 529,
  
  nrow(clinical_data) == 529,
  
  nrow(survival_data) == 529,
  
  !is.null(gene_ids),
  
  !anyNA(gene_ids),
  
  !anyDuplicated(gene_ids),
  
  !anyDuplicated(patient_ids),
  
  identical(
    patient_ids,
    rna_patient_ids
  ),
  
  identical(
    patient_ids,
    as.character(clinical_data$patient_id)
  ),
  
  all(is.finite(rna_log2)),
  
  all(rna_log2 >= 0),
  
  all(survival_data$PFI_time_days > 0),
  
  all(survival_data$PFI_event %in% c(0, 1))
)

# Standardize matrix column names to patient IDs.

colnames(rna_log2) <- patient_ids

cat("\nOriginal RNA dimensions:\n")

print(dim(rna_log2))

cat("\nPatient and genomic alignment verified.\n")


# ==========================================================
# 6. LOAD FROZEN EXPERIMENTAL DESIGN
# ==========================================================

nested_cv <- readRDS(
  file.path(
    design_dir,
    "TCGA_KIRC_nested_cv_partitions.rds"
  )
)

experiment_config <- readRDS(
  file.path(
    design_dir,
    "TCGA_KIRC_experiment_config.rds"
  )
)

outer_assignment_rds <- readRDS(
  file.path(
    design_dir,
    "TCGA_KIRC_outer_fold_assignment.rds"
  )
)

outer_assignment <- read.csv(
  file.path(
    design_dir,
    "TCGA_KIRC_outer_fold_assignment.csv"
  ),
  stringsAsFactors = FALSE
)

outer_manifest <- read.csv(
  file.path(
    design_dir,
    "TCGA_KIRC_outer_partition_manifest.csv"
  ),
  stringsAsFactors = FALSE
)

inner_manifest <- read.csv(
  file.path(
    design_dir,
    "TCGA_KIRC_inner_partition_manifest.csv"
  ),
  stringsAsFactors = FALSE
)

stopifnot(
  
  length(nested_cv) == 5,
  
  experiment_config$outer_folds == 5,
  
  experiment_config$inner_folds == 5,
  
  nrow(outer_assignment) == 529,
  
  nrow(outer_manifest) == 2645,
  
  nrow(inner_manifest) == 2116,
  
  !anyDuplicated(outer_assignment$patient_id),
  
  setequal(
    outer_assignment$patient_id,
    patient_ids
  )
)


# ==========================================================
# 7. VERIFY CSV AND RDS CONSISTENCY
# ==========================================================

assignment_index <- match(
  outer_assignment$patient_id,
  outer_assignment_rds$patient_id
)

outcome_index <- match(
  outer_assignment$patient_id,
  survival_data$patient_id
)

stopifnot(
  
  !anyNA(assignment_index),
  
  !anyNA(outcome_index),
  
  all(
    outer_assignment$outer_fold ==
      outer_assignment_rds$outer_fold[
        assignment_index
      ]
  ),
  
  all(
    outer_assignment$PFI_event ==
      survival_data$PFI_event[
        outcome_index
      ]
  ),
  
  all(
    outer_assignment$PFI_time_days ==
      survival_data$PFI_time_days[
        outcome_index
      ]
  )
)

all_outer_test_ids <- character()

for (outer_k in seq_len(5)) {
  
  current_outer <- nested_cv[[outer_k]]
  
  development_ids <- as.character(
    current_outer$development_ids
  )
  
  test_ids <- as.character(
    current_outer$test_ids
  )
  
  csv_test_ids <- outer_assignment$patient_id[
    outer_assignment$outer_fold == outer_k
  ]
  
  csv_development_ids <- outer_manifest$patient_id[
    outer_manifest$outer_fold == outer_k &
      outer_manifest$partition == "development"
  ]
  
  csv_manifest_test_ids <- outer_manifest$patient_id[
    outer_manifest$outer_fold == outer_k &
      outer_manifest$partition == "test"
  ]
  
  stopifnot(
    
    !anyDuplicated(development_ids),
    
    !anyDuplicated(test_ids),
    
    length(
      intersect(development_ids, test_ids)
    ) == 0,
    
    setequal(
      c(development_ids, test_ids),
      patient_ids
    ),
    
    setequal(test_ids, csv_test_ids),
    
    setequal(test_ids, csv_manifest_test_ids),
    
    setequal(
      development_ids,
      csv_development_ids
    ),
    
    length(current_outer$inner_partitions) == 5
  )
  
  all_outer_test_ids <- c(
    all_outer_test_ids,
    test_ids
  )
  
  all_inner_validation_ids <- character()
  
  for (inner_k in seq_len(5)) {
    
    current_inner <-
      current_outer$inner_partitions[[inner_k]]
    
    train_ids <- as.character(
      current_inner$train_ids
    )
    
    validation_ids <- as.character(
      current_inner$validation_ids
    )
    
    csv_validation_ids <- inner_manifest$patient_id[
      inner_manifest$outer_fold == outer_k &
        inner_manifest$inner_fold == inner_k
    ]
    
    stopifnot(
      
      !anyDuplicated(train_ids),
      
      !anyDuplicated(validation_ids),
      
      length(
        intersect(train_ids, validation_ids)
      ) == 0,
      
      length(
        intersect(train_ids, test_ids)
      ) == 0,
      
      length(
        intersect(validation_ids, test_ids)
      ) == 0,
      
      setequal(
        c(train_ids, validation_ids),
        development_ids
      ),
      
      setequal(
        validation_ids,
        csv_validation_ids
      )
    )
    
    all_inner_validation_ids <- c(
      all_inner_validation_ids,
      validation_ids
    )
  }
  
  stopifnot(
    
    !anyDuplicated(all_inner_validation_ids),
    
    setequal(
      all_inner_validation_ids,
      development_ids
    )
  )
}

stopifnot(
  
  length(all_outer_test_ids) == 529,
  
  !anyDuplicated(all_outer_test_ids),
  
  setequal(
    all_outer_test_ids,
    patient_ids
  )
)

cat("\nFrozen experimental design verified.\n")
cat("CSV and RDS partition assignments agree.\n")


# ==========================================================
# 8. FUNCTION: EXTRACT PATIENT MATRIX
# ==========================================================

extract_patient_matrix <- function(
    expression_matrix,
    ids
) {
  
  ids <- as.character(ids)
  
  stopifnot(
    !anyNA(ids),
    !anyDuplicated(ids)
  )
  
  index <- match(
    ids,
    colnames(expression_matrix)
  )
  
  stopifnot(!anyNA(index))
  
  output <- expression_matrix[
    ,
    index,
    drop = FALSE
  ]
  
  stopifnot(
    identical(
      colnames(output),
      ids
    )
  )
  
  return(output)
}


# ==========================================================
# 9. FUNCTION: FIT GENOMIC PREPROCESSING
#
# This function receives TRAINING DATA ONLY.
# No validation data, test data or survival outcomes
# are used to estimate preprocessing parameters.
# ==========================================================

fit_genomic_preprocessor <- function(
    training_matrix,
    config,
    seed
) {
  
  stopifnot(
    
    is.matrix(training_matrix),
    
    ncol(training_matrix) > 1,
    
    all(is.finite(training_matrix)),
    
    !anyDuplicated(
      rownames(training_matrix)
    )
  )
  
  original_gene_count <- nrow(
    training_matrix
  )
  
  training_patient_count <- ncol(
    training_matrix
  )
  
  
  # --------------------------------------------------------
  # 9.1 LOW-EXPRESSION FILTERING
  # --------------------------------------------------------
  
  # TPM >= 1 corresponds to log2(TPM + 1) >= 1.
  
  expression_threshold <- log2(
    config$minimum_TPM + 1
  )
  
  minimum_expressed_patients <- ceiling(
    config$minimum_prevalence *
      training_patient_count
  )
  
  expressed_patient_count <- rowSums(
    training_matrix >= expression_threshold
  )
  
  expression_keep <- (
    expressed_patient_count >=
      minimum_expressed_patients
  )
  
  expression_filtered <- training_matrix[
    expression_keep,
    ,
    drop = FALSE
  ]
  
  expression_gene_count <- nrow(
    expression_filtered
  )
  
  if (expression_gene_count < 2) {
    
    stop("Too few genes after expression filtering.")
  }
  
  
  # --------------------------------------------------------
  # 9.2 VARIANCE FILTERING
  # --------------------------------------------------------
  
  gene_variances <- matrixStats::rowVars(
    expression_filtered
  )
  
  variance_keep <- (
    
    is.finite(gene_variances) &
      
      gene_variances >
      config$minimum_variance
  )
  
  variance_filtered <- expression_filtered[
    variance_keep,
    ,
    drop = FALSE
  ]
  
  retained_variances <- gene_variances[
    variance_keep
  ]
  
  variance_gene_count <- nrow(
    variance_filtered
  )
  
  if (variance_gene_count < 2) {
    
    stop("Too few genes after variance filtering.")
  }
  
  
  # --------------------------------------------------------
  # 9.3 VARIANCE-BASED FEATURE SELECTION
  # --------------------------------------------------------
  
  # Rank by decreasing variance.
  # Gene ID provides deterministic tie-breaking.
  
  gene_ranking <- order(
    -retained_variances,
    rownames(variance_filtered),
    method = "radix"
  )
  
  selected_gene_count <- min(
    config$maximum_genes,
    variance_gene_count
  )
  
  selected_index <- gene_ranking[
    seq_len(selected_gene_count)
  ]
  
  selected_matrix <- variance_filtered[
    selected_index,
    ,
    drop = FALSE
  ]
  
  selected_genes <- rownames(
    selected_matrix
  )
  
  selected_variances <- retained_variances[
    selected_index
  ]
  
  
  # --------------------------------------------------------
  # 9.4 ESTIMATE TRAINING SCALING PARAMETERS
  # --------------------------------------------------------
  
  gene_means <- rowMeans(
    selected_matrix
  )
  
  gene_sds <- matrixStats::rowSds(
    selected_matrix
  )
  
  names(gene_means) <- selected_genes
  
  names(gene_sds) <- selected_genes
  
  stopifnot(
    
    all(is.finite(gene_means)),
    
    all(is.finite(gene_sds)),
    
    all(gene_sds > 0)
  )
  
  
  # --------------------------------------------------------
  # 9.5 STANDARDIZE TRAINING MATRIX
  # --------------------------------------------------------
  
  standardized_training <- sweep(
    selected_matrix,
    MARGIN = 1,
    STATS = gene_means,
    FUN = "-"
  )
  
  standardized_training <- sweep(
    standardized_training,
    MARGIN = 1,
    STATS = gene_sds,
    FUN = "/"
  )
  
  # Convert from gene-by-patient to patient-by-gene.
  
  standardized_training <- t(
    standardized_training
  )
  
  stopifnot(
    all(is.finite(standardized_training))
  )
  
  
  # --------------------------------------------------------
  # 9.6 VERIFY STANDARDIZATION
  # --------------------------------------------------------
  
  maximum_mean_error <- max(
    abs(
      colMeans(standardized_training)
    )
  )
  
  maximum_sd_error <- max(
    abs(
      matrixStats::colSds(
        standardized_training
      ) - 1
    )
  )
  
  stopifnot(
    
    maximum_mean_error < 1e-8,
    
    maximum_sd_error < 1e-8
  )
  
  
  # --------------------------------------------------------
  # 9.7 TRAINING-ONLY PCA
  # --------------------------------------------------------
  
  n_components <- min(
    
    config$maximum_PCA_components,
    
    nrow(standardized_training) - 1L,
    
    ncol(standardized_training) - 1L
  )
  
  stopifnot(n_components >= 1)
  
  set.seed(seed)
  
  pca_fit <- irlba::prcomp_irlba(
    
    standardized_training,
    
    n = n_components,
    
    center = FALSE,
    
    scale. = FALSE,
    
    maxit = 2000,
    
    tol = 1e-6
  )
  
  pca_rotation <- pca_fit$rotation
  
  rownames(pca_rotation) <- selected_genes
  
  colnames(pca_rotation) <- paste0(
    "PC",
    seq_len(n_components)
  )
  
  stopifnot(
    all(is.finite(pca_rotation))
  )
  
  
  # --------------------------------------------------------
  # 9.8 PCA EXPLAINED VARIANCE
  # --------------------------------------------------------
  
  total_variance <- sum(
    matrixStats::colVars(
      standardized_training
    )
  )
  
  explained_variance <- (
    pca_fit$sdev^2 /
      total_variance
  )
  
  pca_variance_table <- data.frame(
    
    component = paste0(
      "PC",
      seq_len(n_components)
    ),
    
    explained_variance =
      explained_variance,
    
    cumulative_explained_variance =
      cumsum(explained_variance)
  )
  
  
  # --------------------------------------------------------
  # 9.9 FEATURE FILTERING AUDIT
  # --------------------------------------------------------
  
  filtering_audit <- data.frame(
    
    stage = c(
      "Original genes",
      "After expression filtering",
      "After variance filtering",
      "Selected genes"
    ),
    
    genes = c(
      original_gene_count,
      expression_gene_count,
      variance_gene_count,
      selected_gene_count
    )
  )
  
  selected_gene_table <- data.frame(
    
    gene_id = selected_genes,
    
    rank = seq_len(
      selected_gene_count
    ),
    
    training_variance =
      selected_variances,
    
    training_mean =
      as.numeric(gene_means),
    
    training_sd =
      as.numeric(gene_sds)
  )
  
  
  # --------------------------------------------------------
  # 9.10 RETURN FITTED PREPROCESSING OBJECT
  # --------------------------------------------------------
  
  preprocessor <- list(
    
    config = config,
    
    seed = seed,
    
    training_patient_ids =
      colnames(training_matrix),
    
    original_gene_count =
      original_gene_count,
    
    expression_gene_count =
      expression_gene_count,
    
    variance_gene_count =
      variance_gene_count,
    
    selected_gene_count =
      selected_gene_count,
    
    expression_retained_genes =
      rownames(expression_filtered),
    
    variance_retained_genes =
      rownames(variance_filtered),
    
    selected_genes =
      selected_genes,
    
    gene_means =
      gene_means,
    
    gene_sds =
      gene_sds,
    
    pca_rotation =
      pca_rotation,
    
    pca_sdev =
      pca_fit$sdev,
    
    pca_variance_table =
      pca_variance_table,
    
    selected_gene_table =
      selected_gene_table,
    
    filtering_audit =
      filtering_audit,
    
    maximum_mean_error =
      maximum_mean_error,
    
    maximum_sd_error =
      maximum_sd_error
  )
  
  return(preprocessor)
}


# ==========================================================
# 10. FUNCTION: APPLY FITTED PREPROCESSOR
#
# No new feature selection, scaling or PCA fitting
# occurs inside this function.
# ==========================================================

apply_genomic_preprocessor <- function(
    expression_matrix,
    preprocessor
) {
  
  selected_genes <- preprocessor$selected_genes
  
  selected_index <- match(
    selected_genes,
    rownames(expression_matrix)
  )
  
  if (anyNA(selected_index)) {
    
    stop("Required genomic features are missing.")
  }
  
  selected_matrix <- expression_matrix[
    selected_index,
    ,
    drop = FALSE
  ]
  
  stopifnot(
    identical(
      rownames(selected_matrix),
      selected_genes
    )
  )
  
  standardized_matrix <- sweep(
    
    selected_matrix,
    
    MARGIN = 1,
    
    STATS = preprocessor$gene_means,
    
    FUN = "-"
  )
  
  standardized_matrix <- sweep(
    
    standardized_matrix,
    
    MARGIN = 1,
    
    STATS = preprocessor$gene_sds,
    
    FUN = "/"
  )
  
  # Patient-by-gene representation.
  
  gene_representation <- t(
    standardized_matrix
  )
  
  # Apply previously fitted PCA loadings.
  
  pca_representation <-
    gene_representation %*%
    preprocessor$pca_rotation
  
  stopifnot(
    
    all(is.finite(gene_representation)),
    
    all(is.finite(pca_representation)),
    
    identical(
      colnames(gene_representation),
      selected_genes
    ),
    
    identical(
      rownames(gene_representation),
      colnames(expression_matrix)
    ),
    
    identical(
      rownames(pca_representation),
      colnames(expression_matrix)
    )
  )
  
  return(
    list(
      
      patient_ids =
        colnames(expression_matrix),
      
      genes =
        gene_representation,
      
      PCA =
        pca_representation
    )
  )
}


# ==========================================================
# 11. FUNCTION: PROCESS ONE EXPERIMENTAL PARTITION
# ==========================================================

process_partition <- function(
    
  training_ids,
  
  evaluation_ids,
  
  outer_fold,
  
  inner_fold = NA_integer_,
  
  partition_type,
  
  seed,
  
  output_dir
) {
  
  cat("\n============================================\n")
  
  cat("Partition type:", partition_type, "\n")
  
  cat("Outer fold:", outer_fold, "\n")
  
  cat("Inner fold:", inner_fold, "\n")
  
  cat("Training patients:", length(training_ids), "\n")
  
  cat("Evaluation patients:", length(evaluation_ids), "\n")
  
  cat("============================================\n")
  
  
  # --------------------------------------------------------
  # 11.1 VERIFY PATIENT INDEPENDENCE
  # --------------------------------------------------------
  
  training_ids <- as.character(training_ids)
  
  evaluation_ids <- as.character(evaluation_ids)
  
  patient_overlap <- length(
    intersect(
      training_ids,
      evaluation_ids
    )
  )
  
  stopifnot(
    
    patient_overlap == 0,
    
    !anyDuplicated(training_ids),
    
    !anyDuplicated(evaluation_ids)
  )
  
  
  # --------------------------------------------------------
  # 11.2 EXTRACT TRAINING AND EVALUATION DATA
  # --------------------------------------------------------
  
  training_matrix <- extract_patient_matrix(
    rna_log2,
    training_ids
  )
  
  evaluation_matrix <- extract_patient_matrix(
    rna_log2,
    evaluation_ids
  )
  
  
  # --------------------------------------------------------
  # 11.3 FIT PREPROCESSING USING TRAINING DATA
  # --------------------------------------------------------
  
  preprocessor <- fit_genomic_preprocessor(
    
    training_matrix = training_matrix,
    
    config = config,
    
    seed = seed
  )
  
  stopifnot(
    
    identical(
      preprocessor$training_patient_ids,
      training_ids
    ),
    
    length(
      intersect(
        preprocessor$training_patient_ids,
        evaluation_ids
      )
    ) == 0
  )
  
  
  # --------------------------------------------------------
  # 11.4 TRANSFORM TRAINING DATA
  # --------------------------------------------------------
  
  training_processed <-
    apply_genomic_preprocessor(
      
      expression_matrix = training_matrix,
      
      preprocessor = preprocessor
    )
  
  
  # --------------------------------------------------------
  # 11.5 TRANSFORM HELD-OUT DATA
  # --------------------------------------------------------
  
  evaluation_processed <-
    apply_genomic_preprocessor(
      
      expression_matrix = evaluation_matrix,
      
      preprocessor = preprocessor
    )
  
  
  # --------------------------------------------------------
  # 11.6 VERIFY TRANSFORMED MATRICES
  # --------------------------------------------------------
  
  stopifnot(
    
    identical(
      training_processed$patient_ids,
      training_ids
    ),
    
    identical(
      evaluation_processed$patient_ids,
      evaluation_ids
    ),
    
    identical(
      colnames(training_processed$genes),
      colnames(evaluation_processed$genes)
    ),
    
    identical(
      colnames(training_processed$PCA),
      colnames(evaluation_processed$PCA)
    ),
    
    nrow(training_processed$genes) ==
      length(training_ids),
    
    nrow(evaluation_processed$genes) ==
      length(evaluation_ids),
    
    ncol(training_processed$genes) ==
      preprocessor$selected_gene_count,
    
    ncol(training_processed$PCA) ==
      ncol(preprocessor$pca_rotation)
  )
  
  
  # --------------------------------------------------------
  # 11.7 VERIFY PATIENT-SPECIFIC TRANSFORMATION
  # --------------------------------------------------------
  
  # A held-out patient's representation must be identical
  # whether transformed alone or together with other
  # evaluation patients.
  
  first_evaluation_patient <- evaluation_matrix[
    ,
    1,
    drop = FALSE
  ]
  
  single_patient_processed <-
    apply_genomic_preprocessor(
      
      expression_matrix =
        first_evaluation_patient,
      
      preprocessor =
        preprocessor
    )
  
  gene_invariance <- isTRUE(
    all.equal(
      
      as.numeric(
        single_patient_processed$genes
      ),
      
      as.numeric(
        evaluation_processed$genes[1, ]
      ),
      
      tolerance = 1e-8
    )
  )
  
  PCA_invariance <- isTRUE(
    all.equal(
      
      as.numeric(
        single_patient_processed$PCA
      ),
      
      as.numeric(
        evaluation_processed$PCA[1, ]
      ),
      
      tolerance = 1e-8
    )
  )
  
  stopifnot(
    gene_invariance,
    PCA_invariance
  )
  
  
  # --------------------------------------------------------
  # 11.8 CREATE OUTPUT DIRECTORY
  # --------------------------------------------------------
  
  dir.create(
    
    output_dir,
    
    recursive = TRUE,
    
    showWarnings = FALSE
  )
  
  
  # --------------------------------------------------------
  # 11.9 SAVE FITTED PREPROCESSOR
  # --------------------------------------------------------
  
  saveRDS(
    
    preprocessor,
    
    file.path(
      output_dir,
      "genomic_preprocessor.rds"
    ),
    
    compress = TRUE
  )
  
  
  # --------------------------------------------------------
  # 11.10 SAVE TRAINING AND EVALUATION REPRESENTATIONS
  # --------------------------------------------------------
  
  saveRDS(
    
    training_processed,
    
    file.path(
      output_dir,
      "training_genomic_representation.rds"
    ),
    
    compress = TRUE
  )
  
  saveRDS(
    
    evaluation_processed,
    
    file.path(
      output_dir,
      "evaluation_genomic_representation.rds"
    ),
    
    compress = TRUE
  )
  
  
  # --------------------------------------------------------
  # 11.11 SAVE FEATURE ENGINEERING REPORTS
  # --------------------------------------------------------
  
  write.csv(
    
    preprocessor$selected_gene_table,
    
    file.path(
      output_dir,
      "selected_genes.csv"
    ),
    
    row.names = FALSE
  )
  
  write.csv(
    
    preprocessor$filtering_audit,
    
    file.path(
      output_dir,
      "gene_filtering_audit.csv"
    ),
    
    row.names = FALSE
  )
  
  write.csv(
    
    preprocessor$pca_variance_table,
    
    file.path(
      output_dir,
      "PCA_explained_variance.csv"
    ),
    
    row.names = FALSE
  )
  
  
  # --------------------------------------------------------
  # 11.12 CONSTRUCT PARTITION SUMMARY
  # --------------------------------------------------------
  
  training_outcomes <- survival_data[
    match(
      training_ids,
      survival_data$patient_id
    ),
    ,
    drop = FALSE
  ]
  
  evaluation_outcomes <- survival_data[
    match(
      evaluation_ids,
      survival_data$patient_id
    ),
    ,
    drop = FALSE
  ]
  
  partition_summary <- data.frame(
    
    partition_type =
      partition_type,
    
    outer_fold =
      outer_fold,
    
    inner_fold =
      inner_fold,
    
    training_patients =
      length(training_ids),
    
    evaluation_patients =
      length(evaluation_ids),
    
    training_events =
      sum(training_outcomes$PFI_event),
    
    evaluation_events =
      sum(evaluation_outcomes$PFI_event),
    
    original_genes =
      preprocessor$original_gene_count,
    
    expression_filtered_genes =
      preprocessor$expression_gene_count,
    
    variance_filtered_genes =
      preprocessor$variance_gene_count,
    
    selected_genes =
      preprocessor$selected_gene_count,
    
    PCA_components =
      ncol(preprocessor$pca_rotation),
    
    cumulative_PCA_variance =
      sum(
        preprocessor$pca_variance_table$
          explained_variance
      ),
    
    maximum_mean_error =
      preprocessor$maximum_mean_error,
    
    maximum_sd_error =
      preprocessor$maximum_sd_error,
    
    patient_overlap =
      patient_overlap,
    
    gene_transformation_invariance =
      gene_invariance,
    
    PCA_transformation_invariance =
      PCA_invariance,
    
    stringsAsFactors = FALSE
  )
  
  write.csv(
    
    partition_summary,
    
    file.path(
      output_dir,
      "partition_preprocessing_summary.csv"
    ),
    
    row.names = FALSE
  )
  
  cat("\nGene filtering results:\n")
  
  print(preprocessor$filtering_audit)
  
  cat(
    "\nSelected genes:",
    preprocessor$selected_gene_count,
    "\n"
  )
  
  cat(
    "\nPCA components:",
    ncol(preprocessor$pca_rotation),
    "\n"
  )
  
  cat(
    "\nCumulative PCA variance:",
    round(
      100 *
        partition_summary$cumulative_PCA_variance,
      2
    ),
    "%\n"
  )
  
  cat(
    "\nPatient overlap:",
    patient_overlap,
    "\n"
  )
  
  cat("\nPartition preprocessing completed.\n")
  
  rm(
    training_matrix,
    evaluation_matrix,
    training_processed,
    evaluation_processed,
    preprocessor
  )
  
  invisible(gc())
  
  return(partition_summary)
}


# ==========================================================
# 12. INITIALIZE PREPROCESSING RESULTS
# ==========================================================

preprocessing_summary_list <- list()

counter <- 1L

pipeline_start_time <- Sys.time()


# ==========================================================
# 13. PROCESS ALL NESTED CV PARTITIONS
# ==========================================================

for (outer_k in seq_len(5)) {
  
  current_outer <- nested_cv[[outer_k]]
  
  outer_dir <- file.path(
    
    preprocessing_dir,
    
    paste0("outer_fold_", outer_k)
  )
  
  dir.create(
    
    outer_dir,
    
    recursive = TRUE,
    
    showWarnings = FALSE
  )
  
  
  # --------------------------------------------------------
  # 13.1 PROCESS INNER TRAINING-VALIDATION PARTITIONS
  # --------------------------------------------------------
  
  for (inner_k in seq_len(5)) {
    
    current_inner <-
      current_outer$inner_partitions[[inner_k]]
    
    inner_dir <- file.path(
      
      outer_dir,
      
      paste0("inner_fold_", inner_k)
    )
    
    current_seed <- config$seed +
      1000L * outer_k +
      inner_k
    
    preprocessing_summary_list[[counter]] <-
      process_partition(
        
        training_ids =
          current_inner$train_ids,
        
        evaluation_ids =
          current_inner$validation_ids,
        
        outer_fold =
          outer_k,
        
        inner_fold =
          inner_k,
        
        partition_type =
          "inner_training_validation",
        
        seed =
          current_seed,
        
        output_dir =
          inner_dir
      )
    
    counter <- counter + 1L
  }
  
  
  # --------------------------------------------------------
  # 13.2 PROCESS OUTER DEVELOPMENT-TEST PARTITION
  # --------------------------------------------------------
  
  outer_refit_dir <- file.path(
    
    outer_dir,
    
    "outer_refit"
  )
  
  current_seed <- config$seed +
    1000L * outer_k +
    100L
  
  preprocessing_summary_list[[counter]] <-
    process_partition(
      
      training_ids =
        current_outer$development_ids,
      
      evaluation_ids =
        current_outer$test_ids,
      
      outer_fold =
        outer_k,
      
      inner_fold =
        NA_integer_,
      
      partition_type =
        "outer_development_test",
      
      seed =
        current_seed,
      
      output_dir =
        outer_refit_dir
    )
  
  counter <- counter + 1L
}


# ==========================================================
# 14. COMBINE PREPROCESSING AUDITS
# ==========================================================

preprocessing_summary <- do.call(
  
  rbind,
  
  preprocessing_summary_list
)

rownames(preprocessing_summary) <- NULL

stopifnot(
  
  nrow(preprocessing_summary) == 30,
  
  sum(
    preprocessing_summary$partition_type ==
      "inner_training_validation"
  ) == 25,
  
  sum(
    preprocessing_summary$partition_type ==
      "outer_development_test"
  ) == 5,
  
  all(
    preprocessing_summary$patient_overlap == 0
  ),
  
  all(
    preprocessing_summary$
      gene_transformation_invariance
  ),
  
  all(
    preprocessing_summary$
      PCA_transformation_invariance
  ),
  
  all(
    preprocessing_summary$maximum_mean_error < 1e-8
  ),
  
  all(
    preprocessing_summary$maximum_sd_error < 1e-8
  ),
  
  all(
    preprocessing_summary$selected_genes <=
      config$maximum_genes
  ),
  
  all(
    preprocessing_summary$PCA_components <=
      config$maximum_PCA_components
  )
)

write.csv(
  
  preprocessing_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_genomic_preprocessing_summary.csv"
  ),
  
  row.names = FALSE
)

saveRDS(
  
  preprocessing_summary,
  
  file.path(
    preprocessing_dir,
    "TCGA_KIRC_genomic_preprocessing_summary.rds"
  )
)


# ==========================================================
# 15. OUTER-FOLD GENE SELECTION STABILITY
# ==========================================================

outer_selected_genes <- vector(
  "list",
  length = 5
)

names(outer_selected_genes) <- paste0(
  "outer_fold_",
  seq_len(5)
)

for (outer_k in seq_len(5)) {
  
  selected_gene_file <- file.path(
    
    preprocessing_dir,
    
    paste0("outer_fold_", outer_k),
    
    "outer_refit",
    
    "selected_genes.csv"
  )
  
  selected_gene_data <- read.csv(
    
    selected_gene_file,
    
    stringsAsFactors = FALSE
  )
  
  outer_selected_genes[[outer_k]] <-
    selected_gene_data$gene_id
}


# ==========================================================
# 16. JACCARD SIMILARITY FUNCTION
# ==========================================================

jaccard_similarity <- function(
    genes_A,
    genes_B
) {
  
  intersection_size <- length(
    intersect(genes_A, genes_B)
  )
  
  union_size <- length(
    union(genes_A, genes_B)
  )
  
  if (union_size == 0) {
    
    return(NA_real_)
  }
  
  return(
    intersection_size / union_size
  )
}


# ==========================================================
# 17. COMPUTE GENE SELECTION STABILITY MATRIX
# ==========================================================

jaccard_matrix <- matrix(
  
  NA_real_,
  
  nrow = 5,
  
  ncol = 5,
  
  dimnames = list(
    
    names(outer_selected_genes),
    
    names(outer_selected_genes)
  )
)

for (i in seq_len(5)) {
  
  for (j in seq_len(5)) {
    
    jaccard_matrix[i, j] <-
      jaccard_similarity(
        
        outer_selected_genes[[i]],
        
        outer_selected_genes[[j]]
      )
  }
}

mean_pairwise_jaccard <- mean(
  jaccard_matrix[upper.tri(jaccard_matrix)]
)

cat("\nGENE SELECTION JACCARD SIMILARITY\n")

print(
  round(jaccard_matrix, 4)
)

cat(
  "\nMean pairwise Jaccard similarity:",
  round(mean_pairwise_jaccard, 4),
  "\n"
)

write.csv(
  
  jaccard_matrix,
  
  file.path(
    results_dir,
    "TCGA_KIRC_outer_gene_selection_Jaccard.csv"
  ),
  
  row.names = TRUE
)


# ==========================================================
# 18. GENE SELECTION FREQUENCY
# ==========================================================

all_selected_genes <- unlist(
  
  outer_selected_genes,
  
  use.names = FALSE
)

gene_frequency <- sort(
  
  table(all_selected_genes),
  
  decreasing = TRUE
)

gene_stability_table <- data.frame(
  
  gene_id =
    names(gene_frequency),
  
  selection_count =
    as.integer(gene_frequency),
  
  selection_frequency =
    as.integer(gene_frequency) / 5
)

write.csv(
  
  gene_stability_table,
  
  file.path(
    results_dir,
    "TCGA_KIRC_gene_selection_frequency.csv"
  ),
  
  row.names = FALSE
)

genes_selected_all_folds <- sum(
  gene_stability_table$selection_count == 5
)

cat(
  "\nGenes selected in all five outer folds:",
  genes_selected_all_folds,
  "\n"
)

# IMPORTANT:
# This is a descriptive stability analysis only.
# Do not use this cross-fold consensus gene list
# as a predictor selection rule for outer testing.


# ==========================================================
# 19. SAVE GENE FILTERING PLOT
# ==========================================================

outer_summary <- subset(
  
  preprocessing_summary,
  
  partition_type == "outer_development_test"
)

outer_summary <- outer_summary[
  order(outer_summary$outer_fold),
  ,
  drop = FALSE
]

filtering_matrix <- t(
  
  as.matrix(
    
    outer_summary[
      ,
      c(
        "original_genes",
        "expression_filtered_genes",
        "variance_filtered_genes",
        "selected_genes"
      )
    ]
  )
)

rownames(filtering_matrix) <- c(
  
  "Original",
  
  "Expression filtered",
  
  "Variance filtered",
  
  "Selected"
)

colnames(filtering_matrix) <- paste0(
  
  "Fold ",
  
  outer_summary$outer_fold
)

pdf(
  
  file.path(
    results_dir,
    "TCGA_KIRC_genomic_filtering.pdf"
  ),
  
  width = 10,
  
  height = 7
)

barplot(
  
  filtering_matrix,
  
  beside = TRUE,
  
  col = c(
    "#64748B",
    "#2563EB",
    "#0D9488",
    "#D97706"
  ),
  
  main = "Training-Specific Genomic Feature Filtering",
  
  ylab = "Number of genomic features",
  
  xlab = "Outer cross-validation fold",
  
  ylim = c(
    0,
    max(filtering_matrix) * 1.25
  ),
  
  legend.text = rownames(filtering_matrix),
  
  args.legend = list(
    x = "topright",
    bty = "n"
  )
)

dev.off()


# ==========================================================
# 20. SAVE PCA EXPLAINED VARIANCE PLOT
# ==========================================================

pdf(
  
  file.path(
    results_dir,
    "TCGA_KIRC_outer_PCA_explained_variance.pdf"
  ),
  
  width = 9,
  
  height = 7
)

plot(
  
  NA,
  
  xlim = c(
    1,
    config$maximum_PCA_components
  ),
  
  ylim = c(0, 1),
  
  xlab = "Number of principal components",
  
  ylab = "Cumulative explained variance",
  
  main = "Training-Specific PCA Explained Variance"
)

plot_colors <- c(
  
  "#2563EB",
  
  "#0D9488",
  
  "#D97706",
  
  "#7C3AED",
  
  "#DC2626"
)

for (outer_k in seq_len(5)) {
  
  pca_variance <- read.csv(
    
    file.path(
      
      preprocessing_dir,
      
      paste0("outer_fold_", outer_k),
      
      "outer_refit",
      
      "PCA_explained_variance.csv"
    )
  )
  
  lines(
    
    seq_len(nrow(pca_variance)),
    
    pca_variance$cumulative_explained_variance,
    
    col = plot_colors[outer_k],
    
    lwd = 2
  )
}

legend(
  
  "bottomright",
  
  legend = paste(
    "Outer fold",
    seq_len(5)
  ),
  
  col = plot_colors,
  
  lwd = 2,
  
  bty = "n"
)

grid()

dev.off()


# ==========================================================
# 21. SAVE GENE SELECTION STABILITY PLOT
# ==========================================================

pdf(
  
  file.path(
    results_dir,
    "TCGA_KIRC_gene_selection_stability.pdf"
  ),
  
  width = 8,
  
  height = 7
)

stability_counts <- table(
  
  factor(
    
    gene_stability_table$selection_count,
    
    levels = seq_len(5)
  )
)

barplot(
  
  stability_counts,
  
  col = "#0D9488",
  
  xlab = "Number of outer folds selecting a gene",
  
  ylab = "Number of genes",
  
  main = "Genomic Feature Selection Stability"
)

dev.off()


# ==========================================================
# 22. FINAL PREPROCESSING SUMMARY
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
  
  total_patients =
    length(patient_ids),
  
  original_genes =
    nrow(rna_log2),
  
  fitted_preprocessing_pipelines =
    nrow(preprocessing_summary),
  
  inner_pipelines =
    sum(
      preprocessing_summary$partition_type ==
        "inner_training_validation"
    ),
  
  outer_pipelines =
    sum(
      preprocessing_summary$partition_type ==
        "outer_development_test"
    ),
  
  minimum_expression_filtered_genes =
    min(
      preprocessing_summary$expression_filtered_genes
    ),
  
  maximum_expression_filtered_genes =
    max(
      preprocessing_summary$expression_filtered_genes
    ),
  
  minimum_variance_filtered_genes =
    min(
      preprocessing_summary$variance_filtered_genes
    ),
  
  maximum_variance_filtered_genes =
    max(
      preprocessing_summary$variance_filtered_genes
    ),
  
  minimum_selected_genes =
    min(preprocessing_summary$selected_genes),
  
  maximum_selected_genes =
    max(preprocessing_summary$selected_genes),
  
  minimum_PCA_components =
    min(preprocessing_summary$PCA_components),
  
  maximum_PCA_components =
    max(preprocessing_summary$PCA_components),
  
  mean_cumulative_PCA_variance =
    mean(
      preprocessing_summary$cumulative_PCA_variance
    ),
  
  mean_outer_gene_Jaccard =
    mean_pairwise_jaccard,
  
  genes_selected_in_all_outer_folds =
    genes_selected_all_folds,
  
  total_patient_overlap =
    sum(preprocessing_summary$patient_overlap),
  
  all_gene_invariance_checks_passed =
    all(
      preprocessing_summary$
        gene_transformation_invariance
    ),
  
  all_PCA_invariance_checks_passed =
    all(
      preprocessing_summary$
        PCA_transformation_invariance
    ),
  
  runtime_minutes =
    runtime_minutes
)

write.csv(
  
  final_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_final_genomic_preprocessing_summary.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 23. SAVE REPRODUCIBILITY INFORMATION
# ==========================================================

capture.output(
  
  sessionInfo(),
  
  file = file.path(
    
    results_dir,
    
    "sessionInfo_genomic_preprocessing.txt"
  )
)


# ==========================================================
# 24. FINAL CONSOLE REPORT
# ==========================================================

cat("\n")

cat("====================================================\n")

cat("GENOMIC PREPROCESSING COMPLETE\n")

cat("====================================================\n")

cat("\nFINAL PREPROCESSING SUMMARY\n")

print(
  t(final_summary)
)

cat("\nOUTER FOLD PREPROCESSING RESULTS\n")

print(
  
  outer_summary[
    ,
    c(
      
      "outer_fold",
      
      "training_patients",
      
      "evaluation_patients",
      
      "original_genes",
      
      "expression_filtered_genes",
      
      "variance_filtered_genes",
      
      "selected_genes",
      
      "PCA_components",
      
      "cumulative_PCA_variance"
    )
  ]
)

cat("\nGENE SELECTION STABILITY\n")

print(
  round(jaccard_matrix, 4)
)

cat("\nMean pairwise Jaccard similarity:\n")

print(mean_pairwise_jaccard)

cat("\nGenes selected in all outer folds:\n")

print(genes_selected_all_folds)

cat("\nTotal patient overlap:\n")

print(
  sum(preprocessing_summary$patient_overlap)
)

cat("\nPreprocessing files saved to:\n")

cat(preprocessing_dir, "\n")

cat("\nResults saved to:\n")

cat(results_dir, "\n")

cat("\nRuntime in minutes:\n")

print(
  round(runtime_minutes, 2)
)

cat("\n====================================================\n")

cat("SCRIPT 07 COMPLETE\n")

cat("====================================================\n")











