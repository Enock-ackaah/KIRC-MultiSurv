############################################################
# TCGA-KIRC MULTIMODAL TRANSFORMER PROJECT
#
# SCRIPT 06
# PATIENT-LEVEL EXPERIMENTAL DESIGN
# NESTED CROSS-VALIDATION
############################################################

library(survival)

# ==========================================================
# 1. PROJECT DIRECTORIES
# ==========================================================

project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

analysis_dir <- file.path(
  project_dir, "data", "analysis"
)

results_dir <- file.path(
  project_dir, "results"
)

design_dir <- file.path(
  project_dir, "data", "experimental_design"
)

dir.create(
  design_dir,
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
# 2. EXPERIMENTAL CONFIGURATION
# ==========================================================

master_seed <- 2027L

n_outer_folds <- 5L
n_inner_folds <- 5L

evaluation_years <- c(1, 3, 5)

evaluation_days <- evaluation_years * 365.25

RNGkind(
  kind = "Mersenne-Twister",
  normal.kind = "Inversion",
  sample.kind = "Rejection"
)

set.seed(master_seed)

# ==========================================================
# 3. LOAD ANALYTICAL COHORT
# ==========================================================

clinical_modeling <- readRDS(
  file.path(
    analysis_dir,
    "TCGA_KIRC_clinical_modeling_529.rds"
  )
)

survival_modeling <- readRDS(
  file.path(
    analysis_dir,
    "TCGA_KIRC_survival_modeling_529.rds"
  )
)

rna_modeling <- readRDS(
  file.path(
    analysis_dir,
    "TCGA_KIRC_RNA_log2TPM_modeling_529.rds"
  )
)

patient_ids <- as.character(
  survival_modeling$patient_id
)

rna_patient_ids <- substr(
  colnames(rna_modeling),
  1,
  12
)

# ==========================================================
# 4. VERIFY ANALYTICAL COHORT
# ==========================================================

stopifnot(
  length(patient_ids) == 529,
  !anyNA(patient_ids),
  !anyDuplicated(patient_ids),
  
  nrow(clinical_modeling) == 529,
  ncol(rna_modeling) == 529,
  nrow(rna_modeling) == 60660,
  
  identical(
    clinical_modeling$patient_id,
    patient_ids
  ),
  
  identical(
    rna_patient_ids,
    patient_ids
  ),
  
  all(
    survival_modeling$PFI_event %in% c(0, 1)
  ),
  
  all(
    is.finite(
      survival_modeling$PFI_time_days
    )
  ),
  
  all(
    survival_modeling$PFI_time_days > 0
  ),
  
  sum(
    survival_modeling$PFI_event == 1
  ) == 159,
  
  sum(
    survival_modeling$PFI_event == 0
  ) == 370
)

cat("\nAnalytical cohort verified successfully.\n")

# RNA data are not required for fold construction.

rm(rna_modeling)
gc()

# ==========================================================
# 5. CONSTRUCT EXPERIMENTAL DESIGN DATASET
# ==========================================================

design_data <- data.frame(
  patient_id = patient_ids,
  
  PFI_time_days =
    survival_modeling$PFI_time_days,
  
  PFI_event =
    survival_modeling$PFI_event,
  
  age =
    clinical_modeling$age,
  
  gender =
    clinical_modeling$gender,
  
  pathological_stage =
    clinical_modeling$pathological_stage,
  
  histological_grade =
    clinical_modeling$histological_grade,
  
  stringsAsFactors = FALSE
)

# Stable ordering improves reproducibility.

design_data <- design_data[
  order(design_data$patient_id),
  ,
  drop = FALSE
]

rownames(design_data) <- NULL

# ==========================================================
# 6. EVENT-STRATIFIED FOLD GENERATION FUNCTION
# ==========================================================

create_stratified_folds <- function(
    event,
    k,
    seed
) {
  
  stopifnot(
    !anyNA(event),
    all(event %in% c(0, 1)),
    k >= 2,
    all(table(event) >= k)
  )
  
  set.seed(seed)
  
  fold_id <- integer(length(event))
  
  strata <- sort(unique(event))
  
  for (s in strata) {
    
    stratum_index <- which(
      event == s
    )
    
    shuffled_index <- sample(
      stratum_index,
      length(stratum_index),
      replace = FALSE
    )
    
    fold_order <- sample.int(k)
    
    fold_id[shuffled_index] <- rep(
      fold_order,
      length.out = length(shuffled_index)
    )
  }
  
  stopifnot(
    all(fold_id %in% seq_len(k))
  )
  
  return(fold_id)
}

# ==========================================================
# 7. GENERATE OUTER CROSS-VALIDATION FOLDS
# ==========================================================

design_data$outer_fold <- create_stratified_folds(
  event = design_data$PFI_event,
  k = n_outer_folds,
  seed = master_seed
)

outer_assignment <- design_data[
  ,
  c(
    "patient_id",
    "outer_fold",
    "PFI_event",
    "PFI_time_days"
  )
]

cat("\nOUTER FOLD EVENT DISTRIBUTION\n")

print(
  table(
    outer_assignment$outer_fold,
    outer_assignment$PFI_event
  )
)

# ==========================================================
# 8. PARTITION SUMMARY FUNCTION
# ==========================================================

summarize_partition <- function(
    data,
    outer_fold,
    partition,
    inner_fold = NA_integer_
) {
  
  followup_fit <- survfit(
    Surv(
      PFI_time_days,
      1 - PFI_event
    ) ~ 1,
    data = data
  )
  
  followup_table <- summary(
    followup_fit
  )$table
  
  followup_median <- as.numeric(
    followup_table["median"]
  )
  
  predictor_names <- c(
    "age",
    "gender",
    "pathological_stage",
    "histological_grade"
  )
  
  data.frame(
    outer_fold = outer_fold,
    inner_fold = inner_fold,
    partition = partition,
    
    patients = nrow(data),
    
    events = sum(
      data$PFI_event == 1
    ),
    
    censored = sum(
      data$PFI_event == 0
    ),
    
    event_percentage = round(
      100 * mean(data$PFI_event),
      4
    ),
    
    median_followup_days =
      followup_median,
    
    median_followup_years =
      followup_median / 365.25,
    
    mean_age = mean(
      data$age,
      na.rm = TRUE
    ),
    
    missing_stage = sum(
      is.na(data$pathological_stage)
    ),
    
    missing_grade = sum(
      is.na(data$histological_grade)
    ),
    
    incomplete_clinical = sum(
      !complete.cases(
        data[, predictor_names, drop = FALSE]
      )
    ),
    
    stringsAsFactors = FALSE
  )
}

# ==========================================================
# 9. INITIALIZE EXPERIMENTAL DESIGN OBJECTS
# ==========================================================

nested_cv <- vector(
  mode = "list",
  length = n_outer_folds
)

names(nested_cv) <- paste0(
  "outer_fold_",
  seq_len(n_outer_folds)
)

outer_manifest_list <- list()

inner_manifest_list <- list()

outer_summary_list <- list()

inner_summary_list <- list()

validation_audit_list <- list()

# ==========================================================
# 10. CONSTRUCT NESTED CROSS-VALIDATION
# ==========================================================

for (outer_k in seq_len(n_outer_folds)) {
  
  cat(
    "\nConstructing outer fold:",
    outer_k,
    "\n"
  )
  
  outer_train <- design_data[
    design_data$outer_fold != outer_k,
    ,
    drop = FALSE
  ]
  
  outer_test <- design_data[
    design_data$outer_fold == outer_k,
    ,
    drop = FALSE
  ]
  
  outer_train_ids <- outer_train$patient_id
  
  outer_test_ids <- outer_test$patient_id
  
  # --------------------------------------------------------
  # 10.1 Verify outer partition independence
  # --------------------------------------------------------
  
  stopifnot(
    length(
      intersect(
        outer_train_ids,
        outer_test_ids
      )
    ) == 0,
    
    setequal(
      union(
        outer_train_ids,
        outer_test_ids
      ),
      patient_ids
    ),
    
    !anyDuplicated(outer_train_ids),
    
    !anyDuplicated(outer_test_ids),
    
    length(unique(outer_train$PFI_event)) == 2,
    
    length(unique(outer_test$PFI_event)) == 2
  )
  
  # --------------------------------------------------------
  # 10.2 Save outer partition assignments
  # --------------------------------------------------------
  
  outer_manifest_list[[outer_k]] <- rbind(
    
    data.frame(
      outer_fold = outer_k,
      patient_id = outer_train_ids,
      partition = "development",
      stringsAsFactors = FALSE
    ),
    
    data.frame(
      outer_fold = outer_k,
      patient_id = outer_test_ids,
      partition = "test",
      stringsAsFactors = FALSE
    )
  )
  
  outer_summary_list[[outer_k]] <- rbind(
    
    summarize_partition(
      outer_train,
      outer_fold = outer_k,
      partition = "development"
    ),
    
    summarize_partition(
      outer_test,
      outer_fold = outer_k,
      partition = "test"
    )
  )
  
  # --------------------------------------------------------
  # 10.3 Generate inner folds
  # --------------------------------------------------------
  
  inner_seed <- master_seed +
    1000L * outer_k
  
  outer_train$inner_fold <-
    create_stratified_folds(
      event = outer_train$PFI_event,
      k = n_inner_folds,
      seed = inner_seed
    )
  
  inner_manifest_list[[outer_k]] <- data.frame(
    outer_fold = outer_k,
    
    patient_id =
      outer_train$patient_id,
    
    inner_fold =
      outer_train$inner_fold,
    
    PFI_event =
      outer_train$PFI_event,
    
    PFI_time_days =
      outer_train$PFI_time_days,
    
    stringsAsFactors = FALSE
  )
  
  inner_partitions <- vector(
    mode = "list",
    length = n_inner_folds
  )
  
  names(inner_partitions) <- paste0(
    "inner_fold_",
    seq_len(n_inner_folds)
  )
  
  # --------------------------------------------------------
  # 10.4 Construct inner training and validation partitions
  # --------------------------------------------------------
  
  for (inner_k in seq_len(n_inner_folds)) {
    
    inner_train <- outer_train[
      outer_train$inner_fold != inner_k,
      ,
      drop = FALSE
    ]
    
    inner_validation <- outer_train[
      outer_train$inner_fold == inner_k,
      ,
      drop = FALSE
    ]
    
    inner_train_ids <-
      inner_train$patient_id
    
    inner_validation_ids <-
      inner_validation$patient_id
    
    # ------------------------------------------------------
    # 10.5 Verify absence of patient overlap
    # ------------------------------------------------------
    
    train_validation_overlap <- length(
      intersect(
        inner_train_ids,
        inner_validation_ids
      )
    )
    
    train_test_overlap <- length(
      intersect(
        inner_train_ids,
        outer_test_ids
      )
    )
    
    validation_test_overlap <- length(
      intersect(
        inner_validation_ids,
        outer_test_ids
      )
    )
    
    complete_outer_coverage <- setequal(
      union(
        inner_train_ids,
        inner_validation_ids
      ),
      outer_train_ids
    )
    
    stopifnot(
      train_validation_overlap == 0,
      train_test_overlap == 0,
      validation_test_overlap == 0,
      complete_outer_coverage,
      !anyDuplicated(inner_train_ids),
      !anyDuplicated(inner_validation_ids),
      
      length(
        unique(inner_train$PFI_event)
      ) == 2,
      
      length(
        unique(inner_validation$PFI_event)
      ) == 2
    )
    
    # ------------------------------------------------------
    # 10.6 Store inner partition identifiers
    # ------------------------------------------------------
    
    inner_partitions[[inner_k]] <- list(
      
      inner_fold = inner_k,
      
      train_ids =
        inner_train_ids,
      
      validation_ids =
        inner_validation_ids
    )
    
    list_index <- paste(
      outer_k,
      inner_k,
      sep = "_"
    )
    
    inner_summary_list[[list_index]] <- rbind(
      
      summarize_partition(
        inner_train,
        outer_fold = outer_k,
        inner_fold = inner_k,
        partition = "training"
      ),
      
      summarize_partition(
        inner_validation,
        outer_fold = outer_k,
        inner_fold = inner_k,
        partition = "validation"
      )
    )
    
    validation_audit_list[[list_index]] <-
      data.frame(
        
        outer_fold = outer_k,
        
        inner_fold = inner_k,
        
        train_validation_overlap =
          train_validation_overlap,
        
        train_test_overlap =
          train_test_overlap,
        
        validation_test_overlap =
          validation_test_overlap,
        
        complete_outer_coverage =
          complete_outer_coverage
      )
  }
  
  # --------------------------------------------------------
  # 10.7 Verify inner validation coverage
  # --------------------------------------------------------
  
  all_inner_validation_ids <- unlist(
    lapply(
      inner_partitions,
      function(x) x$validation_ids
    ),
    use.names = FALSE
  )
  
  stopifnot(
    !anyDuplicated(
      all_inner_validation_ids
    ),
    
    setequal(
      all_inner_validation_ids,
      outer_train_ids
    )
  )
  
  # --------------------------------------------------------
  # 10.8 Store complete outer fold
  # --------------------------------------------------------
  
  nested_cv[[outer_k]] <- list(
    
    outer_fold = outer_k,
    
    development_ids =
      outer_train_ids,
    
    test_ids =
      outer_test_ids,
    
    inner_seed =
      inner_seed,
    
    inner_partitions =
      inner_partitions
  )
}

# ==========================================================
# 11. VERIFY GLOBAL OUTER TEST COVERAGE
# ==========================================================

all_outer_test_ids <- unlist(
  lapply(
    nested_cv,
    function(x) x$test_ids
  ),
  use.names = FALSE
)

stopifnot(
  length(all_outer_test_ids) == 529,
  
  !anyDuplicated(
    all_outer_test_ids
  ),
  
  setequal(
    all_outer_test_ids,
    patient_ids
  )
)

cat(
  "\nEvery patient appears exactly once",
  "in an outer test partition.\n"
)

# ==========================================================
# 12. COMBINE EXPERIMENTAL MANIFESTS
# ==========================================================

outer_manifest <- do.call(
  rbind,
  outer_manifest_list
)

inner_manifest <- do.call(
  rbind,
  inner_manifest_list
)

outer_summary <- do.call(
  rbind,
  outer_summary_list
)

inner_summary <- do.call(
  rbind,
  inner_summary_list
)

validation_audit <- do.call(
  rbind,
  validation_audit_list
)

rownames(outer_manifest) <- NULL
rownames(inner_manifest) <- NULL
rownames(outer_summary) <- NULL
rownames(inner_summary) <- NULL
rownames(validation_audit) <- NULL

# ==========================================================
# 13. FINAL LEAKAGE AUDIT
# ==========================================================

stopifnot(
  all(
    validation_audit$train_validation_overlap == 0
  ),
  
  all(
    validation_audit$train_test_overlap == 0
  ),
  
  all(
    validation_audit$validation_test_overlap == 0
  ),
  
  all(
    validation_audit$complete_outer_coverage
  ),
  
  nrow(validation_audit) ==
    n_outer_folds * n_inner_folds
)

cat("\nPATIENT PARTITION LEAKAGE AUDIT PASSED.\n")

# ==========================================================
# 14. EVALUATION TIME-HORIZON SUPPORT
# ==========================================================

# A patient is known to have experienced an event by t
# if an observed event occurred at or before t.
#
# A patient is known to be event-free beyond t
# if observed follow-up extends beyond t.
#
# Patients censored at or before t have unknown
# event status beyond their censoring time.

summarize_horizon <- function(
    data,
    outer_fold,
    partition,
    horizon_days
) {
  
  observed_events <- sum(
    data$PFI_event == 1 &
      data$PFI_time_days <= horizon_days
  )
  
  event_free <- sum(
    data$PFI_time_days > horizon_days
  )
  
  censored_early <- sum(
    data$PFI_event == 0 &
      data$PFI_time_days <= horizon_days
  )
  
  stopifnot(
    observed_events +
      event_free +
      censored_early == nrow(data)
  )
  
  censoring_fit <- survfit(
    Surv(
      PFI_time_days,
      1 - PFI_event
    ) ~ 1,
    data = data
  )
  
  within_followup <- horizon_days <
    max(data$PFI_time_days)
  
  censoring_survival <- if (within_followup) {
    
    summary(
      censoring_fit,
      times = horizon_days,
      extend = TRUE
    )$surv
    
  } else {
    
    NA_real_
  }
  
  data.frame(
    outer_fold = outer_fold,
    
    partition = partition,
    
    horizon_years =
      horizon_days / 365.25,
    
    horizon_days =
      horizon_days,
    
    patients =
      nrow(data),
    
    observed_events_by_horizon =
      observed_events,
    
    observed_event_free_beyond_horizon =
      event_free,
    
    censored_at_or_before_horizon =
      censored_early,
    
    censoring_survival =
      censoring_survival,
    
    within_observed_followup =
      within_followup,
    
    stringsAsFactors = FALSE
  )
}

horizon_summary_list <- list()

counter <- 1L

for (outer_k in seq_len(n_outer_folds)) {
  
  outer_train <- design_data[
    design_data$outer_fold != outer_k,
    ,
    drop = FALSE
  ]
  
  outer_test <- design_data[
    design_data$outer_fold == outer_k,
    ,
    drop = FALSE
  ]
  
  for (horizon in evaluation_days) {
    
    horizon_summary_list[[counter]] <- rbind(
      
      summarize_horizon(
        outer_train,
        outer_fold = outer_k,
        partition = "development",
        horizon_days = horizon
      ),
      
      summarize_horizon(
        outer_test,
        outer_fold = outer_k,
        partition = "test",
        horizon_days = horizon
      )
    )
    
    counter <- counter + 1L
  }
}

horizon_summary <- do.call(
  rbind,
  horizon_summary_list
)

rownames(horizon_summary) <- NULL

# ==========================================================
# 15. CHECK CLINICAL CATEGORY REPRESENTATION
# ==========================================================

category_summary_list <- list()

counter <- 1L

categorical_predictors <- c(
  "gender",
  "pathological_stage",
  "histological_grade"
)

for (outer_k in seq_len(n_outer_folds)) {
  
  partition_data <- list(
    
    development = design_data[
      design_data$outer_fold != outer_k,
      ,
      drop = FALSE
    ],
    
    test = design_data[
      design_data$outer_fold == outer_k,
      ,
      drop = FALSE
    ]
  )
  
  for (partition_name in names(partition_data)) {
    
    current_data <-
      partition_data[[partition_name]]
    
    for (variable in categorical_predictors) {
      
      category_table <- table(
        current_data[[variable]],
        useNA = "always"
      )
      
      category_summary_list[[counter]] <-
        data.frame(
          
          outer_fold = outer_k,
          
          partition =
            partition_name,
          
          variable =
            variable,
          
          category =
            names(category_table),
          
          count =
            as.integer(category_table),
          
          percentage = round(
            100 * as.integer(category_table) /
              nrow(current_data),
            4
          ),
          
          stringsAsFactors = FALSE
        )
      
      counter <- counter + 1L
    }
  }
}

category_summary <- do.call(
  rbind,
  category_summary_list
)

rownames(category_summary) <- NULL

# ==========================================================
# 16. VERIFY REPRODUCIBILITY
# ==========================================================

reproduced_outer_folds <-
  create_stratified_folds(
    
    event = design_data$PFI_event,
    
    k = n_outer_folds,
    
    seed = master_seed
  )

outer_reproducible <- identical(
  design_data$outer_fold,
  reproduced_outer_folds
)

inner_reproducible <- logical(
  n_outer_folds
)

for (outer_k in seq_len(n_outer_folds)) {
  
  development_data <- design_data[
    design_data$outer_fold != outer_k,
    ,
    drop = FALSE
  ]
  
  reproduced_inner_folds <-
    create_stratified_folds(
      
      event =
        development_data$PFI_event,
      
      k =
        n_inner_folds,
      
      seed =
        master_seed + 1000L * outer_k
    )
  
  original_inner_manifest <-
    inner_manifest[
      inner_manifest$outer_fold == outer_k,
      ,
      drop = FALSE
    ]
  
  stopifnot(
    identical(
      development_data$patient_id,
      original_inner_manifest$patient_id
    )
  )
  
  inner_reproducible[outer_k] <- identical(
    reproduced_inner_folds,
    original_inner_manifest$inner_fold
  )
}

stopifnot(
  outer_reproducible,
  all(inner_reproducible)
)

# ==========================================================
# 17. EXPERIMENTAL CONFIGURATION OBJECT
# ==========================================================

experiment_config <- list(
  
  project =
    "TCGA-KIRC Multimodal Transformer",
  
  endpoint =
    "Progression-Free Interval",
  
  time_unit =
    "days",
  
  patients =
    529L,
  
  observed_events =
    159L,
  
  censored_patients =
    370L,
  
  master_seed =
    master_seed,
  
  outer_folds =
    n_outer_folds,
  
  inner_folds =
    n_inner_folds,
  
  stratification =
    "PFI event indicator",
  
  evaluation_years =
    evaluation_years,
  
  evaluation_days =
    evaluation_days,
  
  clinical_predictors = c(
    "age",
    "gender",
    "pathological_stage",
    "histological_grade"
  ),
  
  genomic_input =
    "log2TPM",
  
  patient_id_role =
    "Alignment only",
  
  preprocessing_policy =
    "Fit preprocessing using training partitions only",
  
  outer_test_policy =
    "No model tuning or feature selection using outer test data",
  
  reproducible_outer_folds =
    outer_reproducible,
  
  reproducible_inner_folds =
    all(inner_reproducible)
)

# ==========================================================
# 18. SAVE EXPERIMENTAL DESIGN OBJECTS
# ==========================================================

saveRDS(
  nested_cv,
  file.path(
    design_dir,
    "TCGA_KIRC_nested_cv_partitions.rds"
  )
)

saveRDS(
  experiment_config,
  file.path(
    design_dir,
    "TCGA_KIRC_experiment_config.rds"
  )
)

saveRDS(
  outer_assignment,
  file.path(
    design_dir,
    "TCGA_KIRC_outer_fold_assignment.rds"
  )
)

# ==========================================================
# 19. EXPORT CROSS-PLATFORM CSV MANIFESTS
# ==========================================================

write.csv(
  outer_assignment,
  file.path(
    design_dir,
    "TCGA_KIRC_outer_fold_assignment.csv"
  ),
  row.names = FALSE
)

write.csv(
  outer_manifest,
  file.path(
    design_dir,
    "TCGA_KIRC_outer_partition_manifest.csv"
  ),
  row.names = FALSE
)

write.csv(
  inner_manifest,
  file.path(
    design_dir,
    "TCGA_KIRC_inner_partition_manifest.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 20. SAVE EXPERIMENTAL QUALITY CONTROL REPORTS
# ==========================================================

write.csv(
  outer_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_outer_fold_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  inner_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_inner_fold_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  validation_audit,
  file.path(
    results_dir,
    "TCGA_KIRC_partition_leakage_audit.csv"
  ),
  row.names = FALSE
)

write.csv(
  horizon_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_evaluation_horizon_support.csv"
  ),
  row.names = FALSE
)

write.csv(
  category_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_fold_category_distribution.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 21. FINAL EXPERIMENTAL DESIGN SUMMARY
# ==========================================================

final_design_summary <- data.frame(
  
  patients =
    length(patient_ids),
  
  events =
    sum(design_data$PFI_event == 1),
  
  censored =
    sum(design_data$PFI_event == 0),
  
  outer_folds =
    n_outer_folds,
  
  inner_folds_per_outer =
    n_inner_folds,
  
  total_inner_partitions =
    n_outer_folds * n_inner_folds,
  
  minimum_outer_test_size =
    min(table(design_data$outer_fold)),
  
  maximum_outer_test_size =
    max(table(design_data$outer_fold)),
  
  unique_outer_test_patients =
    length(unique(all_outer_test_ids)),
  
  duplicated_outer_test_patients =
    sum(duplicated(all_outer_test_ids)),
  
  total_partition_overlap =
    sum(
      validation_audit$train_validation_overlap
    ) +
    sum(
      validation_audit$train_test_overlap
    ) +
    sum(
      validation_audit$validation_test_overlap
    ),
  
  reproducible_outer_folds =
    outer_reproducible,
  
  reproducible_inner_folds =
    all(inner_reproducible)
)

write.csv(
  final_design_summary,
  file.path(
    results_dir,
    "TCGA_KIRC_experimental_design_summary.csv"
  ),
  row.names = FALSE
)

# ==========================================================
# 22. SAVE REPRODUCIBILITY INFORMATION
# ==========================================================

capture.output(
  sessionInfo(),
  file = file.path(
    results_dir,
    "sessionInfo_experimental_design.txt"
  )
)

# ==========================================================
# 23. FINAL SCREEN REPORT
# ==========================================================

cat("\n")
cat("====================================================\n")
cat("PATIENT-LEVEL EXPERIMENTAL DESIGN COMPLETE\n")
cat("====================================================\n")

print(final_design_summary)

cat("\nOUTER FOLD DISTRIBUTION\n")

print(
  table(
    design_data$outer_fold,
    design_data$PFI_event
  )
)

cat("\nOUTER PARTITION SUMMARY\n")

print(outer_summary)

cat("\nINNER PARTITION SUMMARY\n")

print(
  inner_summary[
    ,
    c(
      "outer_fold",
      "inner_fold",
      "partition",
      "patients",
      "events",
      "censored",
      "event_percentage"
    )
  ]
)

cat("\nPATIENT OVERLAP AUDIT\n")

print(validation_audit)

cat("\nEVALUATION HORIZON SUPPORT\n")

print(horizon_summary)

cat("\nExperimental design files saved to:\n")

cat(design_dir, "\n")

cat("\nQuality control reports saved to:\n")

cat(results_dir, "\n")

cat("\n====================================================\n")
cat("SCRIPT 06 COMPLETE\n")
cat("====================================================\n")










