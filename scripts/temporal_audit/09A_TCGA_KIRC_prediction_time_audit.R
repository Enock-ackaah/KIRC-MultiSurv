############################################################
# TCGA-KIRC MULTIMODAL TRANSFORMER PROJECT
#
# SCRIPT 09A
# PREDICTION-TIME AUDIT
# AND TEMPORAL INFORMATION LEAKAGE ASSESSMENT
############################################################


# ==========================================================
# 1. PROJECT ENVIRONMENT
# ==========================================================

library(SummarizedExperiment)

project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

raw_dir <- file.path(
  project_dir, "data", "raw"
)

analysis_dir <- file.path(
  project_dir, "data", "analysis"
)

results_dir <- file.path(
  project_dir, "results"
)

audit_dir <- file.path(
  project_dir, "data", "prediction_time_audit"
)

dir.create(
  audit_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

setwd(project_dir)

start_time <- Sys.time()


# ==========================================================
# 2. LOAD ORIGINAL AND ANALYTICAL DATASETS
# ==========================================================

clinical_raw <- readRDS(
  file.path(
    raw_dir,
    "TCGA_KIRC_clinical_raw.rds"
  )
)

rna_raw <- readRDS(
  file.path(
    raw_dir,
    "TCGA_KIRC_RNAseq_STAR_Counts_raw.rds"
  )
)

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

sample_map <- read.csv(
  file.path(
    analysis_dir,
    "TCGA_KIRC_sample_map_modeling_529.csv"
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

rna_metadata <- as.data.frame(
  SummarizedExperiment::colData(rna_raw)
)

patient_ids <- as.character(
  clinical_modeling$patient_id
)

cat("\nORIGINAL DATA DIMENSIONS\n")

cat(
  "Clinical data:",
  dim(clinical_raw),
  "\n"
)

cat(
  "RNA-seq data:",
  dim(rna_raw),
  "\n"
)

cat(
  "RNA metadata:",
  dim(rna_metadata),
  "\n"
)

cat(
  "Analytical patients:",
  length(patient_ids),
  "\n"
)


# ==========================================================
# 3. VERIFY ANALYTICAL COHORT
# ==========================================================

stopifnot(
  
  length(patient_ids) == 529,
  
  !anyNA(patient_ids),
  
  !anyDuplicated(patient_ids),
  
  identical(
    patient_ids,
    as.character(survival_modeling$patient_id)
  ),
  
  all(
    survival_modeling$PFI_event %in% c(0, 1)
  ),
  
  all(
    is.finite(survival_modeling$PFI_time_days)
  ),
  
  all(
    survival_modeling$PFI_time_days > 0
  ),
  
  sum(survival_modeling$PFI_event) == 159,
  
  sum(survival_modeling$PFI_event == 0) == 370
)

cat("\nAnalytical cohort verified.\n")


# ==========================================================
# 4. INVENTORY ALL AVAILABLE METADATA FIELDS
# ==========================================================

clinical_inventory <- data.frame(
  
  source = "Original clinical data",
  
  field = names(clinical_raw),
  
  stringsAsFactors = FALSE
)

rna_inventory <- data.frame(
  
  source = "RNA-seq sample metadata",
  
  field = names(rna_metadata),
  
  stringsAsFactors = FALSE
)

metadata_inventory <- rbind(
  clinical_inventory,
  rna_inventory
)

write.csv(
  
  metadata_inventory,
  
  file.path(
    results_dir,
    "TCGA_KIRC_metadata_field_inventory.csv"
  ),
  
  row.names = FALSE
)

cat("\nCLINICAL METADATA FIELDS\n")

print(names(clinical_raw))

cat("\nRNA-SEQ METADATA FIELDS\n")

print(names(rna_metadata))

cat("\nSAMPLE MAP FIELDS\n")

print(names(sample_map))


# ==========================================================
# 5. IDENTIFY POTENTIAL TEMPORAL METADATA
# ==========================================================

temporal_pattern <- paste(
  
  c(
    "days_to",
    "date",
    "time",
    "diagnos",
    "collect",
    "procur",
    "surg",
    "resect",
    "treat",
    "therapy",
    "sample_type",
    "specimen",
    "patholog",
    "preserv",
    "prior",
    "follow",
    "progress",
    "recurr",
    "year",
    "interval"
  ),
  
  collapse = "|"
)

clinical_temporal_fields <- grep(
  
  temporal_pattern,
  
  names(clinical_raw),
  
  ignore.case = TRUE,
  
  value = TRUE
)

rna_temporal_fields <- grep(
  
  temporal_pattern,
  
  names(rna_metadata),
  
  ignore.case = TRUE,
  
  value = TRUE
)

cat("\nPOTENTIAL CLINICAL TEMPORAL FIELDS\n")

print(clinical_temporal_fields)

cat("\nPOTENTIAL RNA TEMPORAL FIELDS\n")

print(rna_temporal_fields)


# ==========================================================
# 6. MATCH ORIGINAL CLINICAL RECORDS
# ==========================================================

stopifnot(
  "bcr_patient_barcode" %in% names(clinical_raw)
)

clinical_raw_ids <- as.character(
  clinical_raw$bcr_patient_barcode
)

stopifnot(
  !anyDuplicated(clinical_raw_ids)
)

clinical_index <- match(
  patient_ids,
  clinical_raw_ids
)

stopifnot(
  !anyNA(clinical_index)
)

clinical_matched <- clinical_raw[
  clinical_index,
  ,
  drop = FALSE
]

stopifnot(
  
  identical(
    as.character(
      clinical_matched$bcr_patient_barcode
    ),
    patient_ids
  )
)


# ==========================================================
# 7. MATCH SELECTED RNA-SEQ SAMPLES
# ==========================================================

stopifnot(
  "patient_id" %in% names(sample_map)
)

sample_map$patient_id <- as.character(
  sample_map$patient_id
)

stopifnot(
  !anyDuplicated(sample_map$patient_id)
)

map_index <- match(
  patient_ids,
  sample_map$patient_id
)

stopifnot(
  !anyNA(map_index)
)

sample_map <- sample_map[
  map_index,
  ,
  drop = FALSE
]

sample_id_candidates <- c(
  
  "selected_rna_sample",
  
  "selected_sample",
  
  "rna_sample",
  
  "sample_barcode",
  
  "sample_id",
  
  "barcode"
)

available_sample_columns <- intersect(
  
  sample_id_candidates,
  
  names(sample_map)
)

if (length(available_sample_columns) == 0) {
  
  stop(
    paste(
      "Selected RNA sample column not found.",
      "Available columns:",
      paste(names(sample_map), collapse = ", ")
    )
  )
}

sample_id_column <- available_sample_columns[1]

selected_samples <- as.character(
  sample_map[[sample_id_column]]
)

stopifnot(
  
  !anyNA(selected_samples),
  
  !anyDuplicated(selected_samples),
  
  identical(
    substr(selected_samples, 1, 12),
    patient_ids
  )
)

rna_sample_ids <- colnames(rna_raw)

stopifnot(
  
  length(rna_sample_ids) == nrow(rna_metadata),
  
  !anyDuplicated(rna_sample_ids)
)

rna_index <- match(
  selected_samples,
  rna_sample_ids
)

stopifnot(
  !anyNA(rna_index)
)

rna_matched <- rna_metadata[
  rna_index,
  ,
  drop = FALSE
]

stopifnot(
  
  identical(
    rna_sample_ids[rna_index],
    selected_samples
  )
)

cat("\nPATIENT AND RNA SAMPLE MATCHING\n")

cat(
  "Matched clinical patients:",
  nrow(clinical_matched),
  "\n"
)

cat(
  "Matched RNA samples:",
  nrow(rna_matched),
  "\n"
)

cat(
  "Selected sample identifier column:",
  sample_id_column,
  "\n"
)


# ==========================================================
# 8. FUNCTIONS FOR METADATA CLEANING
# ==========================================================

clean_metadata <- function(x) {
  
  if (is.list(x)) {
    
    x <- vapply(
      
      x,
      
      function(z) {
        
        if (length(z) == 0 || all(is.na(z))) {
          
          return(NA_character_)
        }
        
        paste(
          as.character(z),
          collapse = ";"
        )
      },
      
      FUN.VALUE = character(1)
    )
  }
  
  x <- trimws(as.character(x))
  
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
    
    "--"
  )
  
  x[toupper(x) %in% missing_codes] <-
    NA_character_
  
  x
}


# ==========================================================
# 9. SUMMARIZE TEMPORAL METADATA AVAILABILITY
# ==========================================================

summarize_metadata <- function(
    
  data,
  
  fields,
  
  source_name
) {
  
  if (length(fields) == 0) {
    
    return(
      
      data.frame(
        
        source = character(),
        
        field = character(),
        
        total_records = integer(),
        
        available_records = integer(),
        
        missing_records = integer(),
        
        available_percentage = numeric(),
        
        unique_observed_values = integer(),
        
        numeric_records = integer(),
        
        minimum_numeric = numeric(),
        
        median_numeric = numeric(),
        
        maximum_numeric = numeric(),
        
        example_values = character()
      )
    )
  }
  
  output <- lapply(
    
    fields,
    
    function(field) {
      
      x <- clean_metadata(
        data[[field]]
      )
      
      numeric_x <- suppressWarnings(
        as.numeric(x)
      )
      
      valid_numeric <- is.finite(numeric_x)
      
      observed <- unique(
        x[!is.na(x)]
      )
      
      data.frame(
        
        source = source_name,
        
        field = field,
        
        total_records = length(x),
        
        available_records =
          sum(!is.na(x)),
        
        missing_records =
          sum(is.na(x)),
        
        available_percentage =
          100 * mean(!is.na(x)),
        
        unique_observed_values =
          length(observed),
        
        numeric_records =
          sum(valid_numeric),
        
        minimum_numeric =
          if (any(valid_numeric)) {
            min(numeric_x[valid_numeric])
          } else {
            NA_real_
          },
        
        median_numeric =
          if (any(valid_numeric)) {
            median(numeric_x[valid_numeric])
          } else {
            NA_real_
          },
        
        maximum_numeric =
          if (any(valid_numeric)) {
            max(numeric_x[valid_numeric])
          } else {
            NA_real_
          },
        
        example_values = paste(
          head(observed, 5),
          collapse = " | "
        ),
        
        stringsAsFactors = FALSE
      )
    }
  )
  
  do.call(rbind, output)
}

clinical_availability <- summarize_metadata(
  
  clinical_matched,
  
  clinical_temporal_fields,
  
  "Clinical"
)

rna_availability <- summarize_metadata(
  
  rna_matched,
  
  rna_temporal_fields,
  
  "RNA-seq"
)

temporal_availability <- rbind(
  
  clinical_availability,
  
  rna_availability
)

write.csv(
  
  temporal_availability,
  
  file.path(
    results_dir,
    "TCGA_KIRC_temporal_metadata_availability.csv"
  ),
  
  row.names = FALSE
)

cat("\nTEMPORAL METADATA AVAILABILITY\n")

print(
  
  temporal_availability[
    ,
    c(
      "source",
      "field",
      "available_records",
      "missing_records",
      "available_percentage"
    )
  ],
  
  row.names = FALSE
)


# ==========================================================
# 10. CONSTRUCT PATIENT-LEVEL TEMPORAL AUDIT
# ==========================================================

temporal_audit <- data.frame(
  
  patient_id = patient_ids,
  
  selected_rna_sample = selected_samples,
  
  PFI_time_days =
    survival_modeling$PFI_time_days,
  
  PFI_event =
    survival_modeling$PFI_event,
  
  stringsAsFactors = FALSE
)

for (field in clinical_temporal_fields) {
  
  temporal_audit[[
    paste0("clinical__", field)
  ]] <- clean_metadata(
    clinical_matched[[field]]
  )
}

for (field in rna_temporal_fields) {
  
  temporal_audit[[
    paste0("rna__", field)
  ]] <- clean_metadata(
    rna_matched[[field]]
  )
}

write.csv(
  
  temporal_audit,
  
  file.path(
    audit_dir,
    "TCGA_KIRC_patient_temporal_audit_529.csv"
  ),
  
  row.names = FALSE
)

saveRDS(
  
  temporal_audit,
  
  file.path(
    audit_dir,
    "TCGA_KIRC_patient_temporal_audit_529.rds"
  )
)


# ==========================================================
# 11. VERIFY TCGA SAMPLE TYPE
# ==========================================================

# TCGA sample type code 01 denotes primary solid tumor.

sample_type_code <- substr(
  
  selected_samples,
  
  14,
  
  15
)

sample_type_summary <- as.data.frame(
  
  table(sample_type_code),
  
  stringsAsFactors = FALSE
)

names(sample_type_summary) <- c(
  
  "sample_type_code",
  
  "patient_count"
)

sample_type_summary$description <- ifelse(
  
  sample_type_summary$sample_type_code == "01",
  
  "Primary solid tumor",
  
  "Other or unverified sample type"
)

sample_type_summary$percentage <-
  
  100 * sample_type_summary$patient_count /
  length(patient_ids)

write.csv(
  
  sample_type_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_sample_type_audit.csv"
  ),
  
  row.names = FALSE
)

cat("\nRNA SAMPLE TYPE AUDIT\n")

print(sample_type_summary)

all_primary_tumors <- all(
  sample_type_code == "01"
)

if (!all_primary_tumors) {
  
  warning(
    "Non-primary or unverified tumor samples detected."
  )
}


# ==========================================================
# 12. IDENTIFY CANDIDATE TIMING FIELDS
# ==========================================================

# These are candidate fields only.
# Their time origins and meanings must be verified
# against the corresponding data dictionaries.

timing_pattern <- paste(
  
  c(
    "days_to.*collect",
    "days_to.*procur",
    "days_to.*surg",
    "days_to.*resect",
    "days_to.*specimen",
    "days_to.*diagnos",
    "days_to.*patholog",
    "days_to.*sequenc",
    "days_to.*report",
    "days_to.*treat"
  ),
  
  collapse = "|"
)

candidate_timing_fields <- grep(
  
  timing_pattern,
  
  names(temporal_audit),
  
  ignore.case = TRUE,
  
  value = TRUE
)

cat("\nCANDIDATE NUMERIC TIMING FIELDS\n")

print(candidate_timing_fields)


# ==========================================================
# 13. EXPLORATORY TIMING DISTRIBUTIONS
# ==========================================================

# Comparisons against PFI are conditional diagnostics.
# They are not confirmed temporal violations until
# the field definition and time origin are verified.

summarize_timing_field <- function(field) {
  
  raw_values <- temporal_audit[[field]]
  
  values <- suppressWarnings(
    as.numeric(raw_values)
  )
  
  valid <- is.finite(values)
  
  n_valid <- sum(valid)
  
  if (n_valid == 0) {
    
    return(
      
      data.frame(
        
        field = field,
        
        available_numeric = 0L,
        
        missing_or_nonnumeric =
          length(values),
        
        minimum_days = NA_real_,
        
        median_days = NA_real_,
        
        maximum_days = NA_real_,
        
        negative_days = NA_integer_,
        
        zero_days = NA_integer_,
        
        positive_days = NA_integer_,
        
        candidate_time_ge_PFI =
          NA_integer_,
        
        candidate_time_ge_event_PFI =
          NA_integer_,
        
        interpretation =
          "No usable numeric values",
        
        stringsAsFactors = FALSE
      )
    )
  }
  
  data.frame(
    
    field = field,
    
    available_numeric = n_valid,
    
    missing_or_nonnumeric =
      length(values) - n_valid,
    
    minimum_days =
      min(values[valid]),
    
    median_days =
      median(values[valid]),
    
    maximum_days =
      max(values[valid]),
    
    negative_days =
      sum(values[valid] < 0),
    
    zero_days =
      sum(values[valid] == 0),
    
    positive_days =
      sum(values[valid] > 0),
    
    candidate_time_ge_PFI = sum(
      
      values[valid] >=
        temporal_audit$PFI_time_days[valid]
    ),
    
    candidate_time_ge_event_PFI = sum(
      
      values[valid] >=
        temporal_audit$PFI_time_days[valid] &
        
        temporal_audit$PFI_event[valid] == 1
    ),
    
    interpretation = paste(
      
      "Conditional comparison only:",
      
      "time origin and field semantics",
      
      "require independent verification"
    ),
    
    stringsAsFactors = FALSE
  )
}

if (length(candidate_timing_fields) > 0) {
  
  timing_summary <- do.call(
    
    rbind,
    
    lapply(
      candidate_timing_fields,
      summarize_timing_field
    )
  )
  
} else {
  
  timing_summary <- data.frame(
    
    field = character(),
    
    available_numeric = integer(),
    
    missing_or_nonnumeric = integer(),
    
    minimum_days = numeric(),
    
    median_days = numeric(),
    
    maximum_days = numeric(),
    
    negative_days = integer(),
    
    zero_days = integer(),
    
    positive_days = integer(),
    
    candidate_time_ge_PFI = integer(),
    
    candidate_time_ge_event_PFI = integer(),
    
    interpretation = character()
  )
}

write.csv(
  
  timing_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_candidate_timing_summary.csv"
  ),
  
  row.names = FALSE
)

cat("\nCANDIDATE TIMING SUMMARY\n")

print(timing_summary)


# ==========================================================
# 14. IDENTIFY POTENTIAL TIMING CONFLICTS
# ==========================================================

conflict_list <- list()

for (field in candidate_timing_fields) {
  
  values <- suppressWarnings(
    
    as.numeric(
      temporal_audit[[field]]
    )
  )
  
  index <- which(
    
    is.finite(values) &
      
      values >= temporal_audit$PFI_time_days
  )
  
  if (length(index) > 0) {
    
    conflict_list[[field]] <- data.frame(
      
      patient_id =
        patient_ids[index],
      
      timing_field =
        field,
      
      candidate_time_days =
        values[index],
      
      PFI_time_days =
        temporal_audit$PFI_time_days[index],
      
      PFI_event =
        temporal_audit$PFI_event[index],
      
      candidate_time_minus_PFI =
        values[index] -
        temporal_audit$PFI_time_days[index],
      
      interpretation =
        "Potential conflict; time origin unverified",
      
      stringsAsFactors = FALSE
    )
  }
}

if (length(conflict_list) > 0) {
  
  timing_conflicts <- do.call(
    
    rbind,
    
    conflict_list
  )
  
} else {
  
  timing_conflicts <- data.frame(
    
    patient_id = character(),
    
    timing_field = character(),
    
    candidate_time_days = numeric(),
    
    PFI_time_days = numeric(),
    
    PFI_event = integer(),
    
    candidate_time_minus_PFI = numeric(),
    
    interpretation = character()
  )
}

write.csv(
  
  timing_conflicts,
  
  file.path(
    results_dir,
    "TCGA_KIRC_potential_temporal_conflicts.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 15. INVESTIGATE PRIOR TREATMENT METADATA
# ==========================================================

treatment_pattern <- paste(
  
  c(
    "prior_treatment",
    "prior_therapy",
    "neoadjuvant",
    "treatment_prior",
    "therapy_prior",
    "treatment_type",
    "treatment_or_therapy"
  ),
  
  collapse = "|"
)

treatment_fields <- grep(
  
  treatment_pattern,
  
  names(temporal_audit),
  
  ignore.case = TRUE,
  
  value = TRUE
)

treatment_list <- lapply(
  
  treatment_fields,
  
  function(field) {
    
    values <- temporal_audit[[field]]
    
    values[is.na(values)] <- "Missing"
    
    counts <- table(values)
    
    data.frame(
      
      field = field,
      
      category = names(counts),
      
      count = as.integer(counts),
      
      percentage =
        100 * as.integer(counts) /
        length(patient_ids),
      
      stringsAsFactors = FALSE
    )
  }
)

if (length(treatment_list) > 0) {
  
  treatment_summary <- do.call(
    
    rbind,
    
    treatment_list
  )
  
} else {
  
  treatment_summary <- data.frame(
    
    field = character(),
    
    category = character(),
    
    count = integer(),
    
    percentage = numeric()
  )
}

write.csv(
  
  treatment_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_prior_treatment_audit.csv"
  ),
  
  row.names = FALSE
)

cat("\nPRIOR TREATMENT METADATA\n")

print(treatment_summary)


# ==========================================================
# 16. AUDIT AVAILABILITY OF REQUIRED PREDICTORS
# ==========================================================

predictor_availability <- data.frame(
  
  predictor = c(
    
    "Age",
    
    "Gender",
    
    "Pathological stage",
    
    "Histological grade",
    
    "RNA-seq expression"
  ),
  
  modality = c(
    
    rep("Clinical", 4),
    
    "Genomic"
  ),
  
  likely_information_source = c(
    
    "Demographic and diagnosis records",
    
    "Demographic records",
    
    "Pathological assessment",
    
    "Histopathological assessment",
    
    "Tumor tissue and sequencing"
  ),
  
  actual_availability_date_verified =
    rep(FALSE, 5),
  
  diagnosis_time_availability_verified =
    rep(FALSE, 5),
  
  audit_status = c(
    
    "Requires definition verification",
    
    "Requires definition verification",
    
    "Pathology timing requires verification",
    
    "Pathology timing requires verification",
    
    "Collection and assay availability require verification"
  ),
  
  stringsAsFactors = FALSE
)

write.csv(
  
  predictor_availability,
  
  file.path(
    results_dir,
    "TCGA_KIRC_predictor_availability_audit.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 17. TEMPORAL METADATA AVAILABILITY FIGURE
# ==========================================================

pdf(
  
  file.path(
    results_dir,
    "TCGA_KIRC_temporal_metadata_availability.pdf"
  ),
  
  width = 12,
  
  height = 9
)

if (nrow(temporal_availability) > 0) {
  
  plot_data <- temporal_availability[
    
    order(
      temporal_availability$available_percentage,
      decreasing = TRUE
    ),
    
    ,
    
    drop = FALSE
  ]
  
  plot_data <- head(
    plot_data,
    25
  )
  
  plot_data <- plot_data[
    rev(seq_len(nrow(plot_data))),
    ,
    drop = FALSE
  ]
  
  plot_labels <- paste(
    
    plot_data$source,
    
    plot_data$field,
    
    sep = ": "
  )
  
  par(
    mar = c(5, 21, 4, 2)
  )
  
  bar_positions <- barplot(
    
    plot_data$available_percentage,
    
    names.arg = plot_labels,
    
    horiz = TRUE,
    
    las = 1,
    
    cex.names = 0.65,
    
    col = ifelse(
      
      plot_data$source == "Clinical",
      
      "#2563EB",
      
      "#0D9488"
    ),
    
    xlim = c(0, 110),
    
    main = "Availability of Candidate Temporal Metadata",
    
    xlab = "Available patient records (%)"
  )
  
  text(
    
    x = plot_data$available_percentage + 2,
    
    y = bar_positions,
    
    labels = paste0(
      
      round(
        plot_data$available_percentage,
        1
      ),
      
      "%"
    ),
    
    cex = 0.65,
    
    pos = 4
  )
  
} else {
  
  plot.new()
  
  title(
    "No candidate temporal metadata identified"
  )
}

dev.off()


# ==========================================================
# 18. CANDIDATE TIMING DISTRIBUTION FIGURES
# ==========================================================

pdf(
  
  file.path(
    results_dir,
    "TCGA_KIRC_candidate_timing_distributions.pdf"
  ),
  
  width = 10,
  
  height = 7
)

plotted_fields <- 0L

for (field in candidate_timing_fields) {
  
  values <- suppressWarnings(
    
    as.numeric(
      temporal_audit[[field]]
    )
  )
  
  valid <- is.finite(values)
  
  if (!any(valid)) {
    
    next
  }
  
  par(
    mar = c(5, 5, 5, 2)
  )
  
  hist(
    
    values[valid],
    
    breaks = "Sturges",
    
    col = "#2563EB",
    
    border = "white",
    
    main = paste(
      "Candidate Timing Field:",
      field,
      sep = "\n"
    ),
    
    xlab = "Recorded numeric timing value (days)"
  )
  
  abline(
    
    v = 0,
    
    col = "#D97706",
    
    lwd = 2,
    
    lty = 2
  )
  
  mtext(
    
    "Exploratory only: time origin requires verification",
    
    side = 3,
    
    line = 0.3,
    
    cex = 0.8
  )
  
  plotted_fields <- plotted_fields + 1L
}

if (plotted_fields == 0) {
  
  plot.new()
  
  title(
    "No usable numeric timing fields identified"
  )
}

dev.off()


# ==========================================================
# 19. DOCUMENT TEMPORAL MODELING DECISION
# ==========================================================

# No automated clearance is granted based solely
# on metadata field names or numeric distributions.

modeling_decision <- data.frame(
  
  analytical_cohort_preserved = TRUE,
  
  cross_validation_partitions_modified = FALSE,
  
  sample_collection_time_origin_verified = FALSE,
  
  pathology_availability_time_verified = FALSE,
  
  RNA_assay_availability_time_verified = FALSE,
  
  PFI_origin_compatibility_verified = FALSE,
  
  prospective_prediction_claim_authorized = FALSE,
  
  temporal_audit_status =
    "Pending metadata definition verification",
  
  recommended_next_action = paste(
    
    "Review candidate timing fields and official",
    
    "data dictionaries before selecting the",
    
    "survival prediction time origin"
  ),
  
  stringsAsFactors = FALSE
)

write.csv(
  
  modeling_decision,
  
  file.path(
    results_dir,
    "TCGA_KIRC_prediction_time_decision.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 20. FINAL QUALITY CONTROL
# ==========================================================

stopifnot(
  
  nrow(temporal_audit) == 529,
  
  !anyDuplicated(
    temporal_audit$patient_id
  ),
  
  identical(
    temporal_audit$patient_id,
    patient_ids
  ),
  
  identical(
    temporal_audit$PFI_time_days,
    survival_modeling$PFI_time_days
  ),
  
  identical(
    temporal_audit$PFI_event,
    survival_modeling$PFI_event
  ),
  
  sum(sample_type_summary$patient_count) == 529
)

cat("\nTemporal audit data integrity verified.\n")


# ==========================================================
# 21. CONSTRUCT FINAL AUDIT SUMMARY
# ==========================================================

runtime_minutes <- as.numeric(
  
  difftime(
    
    Sys.time(),
    
    start_time,
    
    units = "mins"
  )
)

final_summary <- data.frame(
  
  analytical_patients = length(patient_ids),
  
  PFI_events =
    sum(survival_modeling$PFI_event),
  
  PFI_censored =
    sum(survival_modeling$PFI_event == 0),
  
  matched_clinical_records =
    nrow(clinical_matched),
  
  matched_RNA_samples =
    nrow(rna_matched),
  
  primary_tumor_samples =
    sum(sample_type_code == "01"),
  
  all_primary_tumors =
    all_primary_tumors,
  
  clinical_metadata_fields =
    ncol(clinical_raw),
  
  RNA_metadata_fields =
    ncol(rna_metadata),
  
  candidate_clinical_temporal_fields =
    length(clinical_temporal_fields),
  
  candidate_RNA_temporal_fields =
    length(rna_temporal_fields),
  
  candidate_numeric_timing_fields =
    length(candidate_timing_fields),
  
  usable_numeric_timing_fields =
    sum(timing_summary$available_numeric > 0),
  
  potential_temporal_conflict_records =
    nrow(timing_conflicts),
  
  patients_with_potential_conflicts =
    length(unique(timing_conflicts$patient_id)),
  
  treatment_metadata_fields =
    length(treatment_fields),
  
  patients_excluded = 0L,
  
  cohort_modified = FALSE,
  
  prediction_time_verified = FALSE,
  
  audit_status =
    "Metadata inventory complete; interpretation pending",
  
  runtime_minutes =
    runtime_minutes,
  
  stringsAsFactors = FALSE
)

write.csv(
  
  final_summary,
  
  file.path(
    results_dir,
    "TCGA_KIRC_final_prediction_time_audit.csv"
  ),
  
  row.names = FALSE
)

saveRDS(
  
  final_summary,
  
  file.path(
    audit_dir,
    "TCGA_KIRC_final_prediction_time_audit.rds"
  )
)


# ==========================================================
# 22. SAVE REPRODUCIBILITY INFORMATION
# ==========================================================

capture.output(
  
  sessionInfo(),
  
  file = file.path(
    
    results_dir,
    
    "sessionInfo_prediction_time_audit.txt"
  )
)


# ==========================================================
# 23. FINAL CONSOLE REPORT
# ==========================================================

cat("\n====================================================\n")

cat("TCGA-KIRC PREDICTION-TIME AUDIT\n")

cat("====================================================\n")

cat("\nFINAL AUDIT SUMMARY\n")

print(
  t(final_summary)
)

cat("\nSAMPLE TYPE DISTRIBUTION\n")

print(sample_type_summary)

cat("\nAVAILABLE TEMPORAL METADATA\n")

print(
  
  subset(
    
    temporal_availability,
    
    available_records > 0,
    
    select = c(
      
      source,
      
      field,
      
      available_records,
      
      available_percentage
    )
  ),
  
  row.names = FALSE
)

cat("\nCANDIDATE TIMING DISTRIBUTIONS\n")

print(timing_summary)

cat("\nPOTENTIAL TEMPORAL CONFLICTS\n")

print(
  head(timing_conflicts, 20)
)

cat("\nPRIOR TREATMENT INFORMATION\n")

print(treatment_summary)

cat("\nPREDICTION-TIME DECISION\n")

print(
  t(modeling_decision)
)

cat("\nAudit datasets saved to:\n")

cat(audit_dir, "\n")

cat("\nResults saved to:\n")

cat(results_dir, "\n")

cat("\nRuntime in minutes:\n")

print(
  round(runtime_minutes, 2)
)

cat("\n====================================================\n")

cat("SCRIPT 09A COMPLETE\n")

cat("TEMPORAL INTERPRETATION REQUIRED BEFORE MODELING\n")

cat("====================================================\n")





