############################################################
# TCGA-KIRC MULTIMODAL TRANSFORMER PROJECT
#
# SCRIPT 03 - VERSION 2
#
# DOWNLOAD / VERIFY TCGA-CDR
# BUILD STANDARDIZED PFI SURVIVAL COHORT
#
############################################################


# ==========================================================
# 1. REQUIRED PACKAGES
# ==========================================================

required_packages <- c(
  "readxl",
  "survival",
  "curl"
)

for (pkg in required_packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    
    stop("Missing dependency: ", pkg, ". Run scripts/tools/install_dependencies.R before analysis.")
  }
}

library(readxl)
library(survival)
library(curl)


# ==========================================================
# 2. PROJECT DIRECTORIES
# ==========================================================

project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

raw_dir <- file.path(
  project_dir,
  "data",
  "raw"
)

processed_dir <- file.path(
  project_dir,
  "data",
  "processed"
)

results_dir <- file.path(
  project_dir,
  "results"
)

dir.create(
  raw_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  processed_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

setwd(project_dir)


cat("\n")
cat("====================================================\n")
cat("TCGA-KIRC SURVIVAL ENDPOINT PIPELINE V2\n")
cat("====================================================\n\n")


# ==========================================================
# 3. LOAD MATCHED CLINICAL DATA
# ==========================================================

clinical_file <- file.path(
  processed_dir,
  "TCGA_KIRC_clinical_matched_533.rds"
)

if (!file.exists(clinical_file)) {
  
  stop(
    paste(
      "Matched clinical file not found:",
      clinical_file
    )
  )
}

clinical_matched <- readRDS(
  clinical_file
)

clinical_ids <- toupper(
  trimws(
    as.character(
      clinical_matched$bcr_patient_barcode
    )
  )
)

cat("Clinical data dimensions:\n")
print(dim(clinical_matched))

cat("\nUnique clinical patients:\n")
print(length(unique(clinical_ids)))

cat("\nDuplicated clinical IDs:\n")
print(sum(duplicated(clinical_ids)))


# ==========================================================
# 4. LOAD PATIENT / RNA SAMPLE MAP
# ==========================================================

sample_map_file <- file.path(
  processed_dir,
  "TCGA_KIRC_final_patient_sample_map.csv"
)

if (!file.exists(sample_map_file)) {
  
  stop(
    "Final RNA patient/sample map was not found."
  )
}

sample_map <- read.csv(
  sample_map_file,
  stringsAsFactors = FALSE
)

rna_patient_order <- toupper(
  trimws(
    as.character(
      sample_map$patient_id
    )
  )
)

cat("\nRNA sample map dimensions:\n")
print(dim(sample_map))


# ==========================================================
# 5. VERIFY CLINICAL / RNA ALIGNMENT
# ==========================================================

alignment_before_survival <- identical(
  clinical_ids,
  rna_patient_order
)

cat("\nClinical/RNA alignment before endpoint merge:\n")
print(alignment_before_survival)

if (!alignment_before_survival) {
  
  stop(
    "Clinical and RNA patient order does not match."
  )
}


# ==========================================================
# 6. TCGA-CDR FILE INFORMATION
# ==========================================================

cdr_file <- file.path(
  raw_dir,
  "TCGA-CDR-SupplementalTableS1.xlsx"
)

expected_md5 <- "a4591b2dcee39591f59e5e25a6ce75fa"


# Official GDC file identifier

cdr_file_id <- paste0(
  "1b5f413e",
  "-a8d1-4d10",
  "-92eb-7c4ae739ed81"
)


# Construct official GDC address

official_url <- paste0(
  "https",
  "://",
  "api.gdc.cancer.gov",
  "/data/",
  cdr_file_id
)


# ----------------------------------------------------------
# Zenodo fallback
#
# The Zenodo record contains PanCancer_Clinical.xlsx,
# reported with the same MD5 as TCGA-CDR.
# ----------------------------------------------------------

zenodo_record <- "7579405"

zenodo_filename <- "PanCancer_Clinical.xlsx"

fallback_url <- paste0(
  "https",
  "://",
  "zenodo.org",
  "/records/",
  zenodo_record,
  "/files/",
  zenodo_filename,
  "?download=1"
)


# ==========================================================
# 7. FUNCTION: VERIFY TCGA-CDR FILE
# ==========================================================

verify_cdr_file <- function(path) {
  
  if (!file.exists(path)) {
    
    return(FALSE)
  }
  
  file_size <- file.info(path)$size
  
  if (
    is.na(file_size) ||
    file_size < 1000000
  ) {
    
    return(FALSE)
  }
  
  observed_md5 <- unname(
    tools::md5sum(path)
  )
  
  identical(
    tolower(observed_md5),
    tolower(expected_md5)
  )
}


# ==========================================================
# 8. CHECK WHETHER VALID FILE ALREADY EXISTS
# ==========================================================

cdr_valid <- verify_cdr_file(
  cdr_file
)

if (cdr_valid) {
  
  cat(
    "\nValid TCGA-CDR workbook already exists.\n"
  )
  
} else {
  
  if (file.exists(cdr_file)) {
    
    cat(
      "\nExisting TCGA-CDR file failed verification."
    )
    
    cat(
      "\nRemoving incomplete/invalid file.\n"
    )
    
    unlink(
      cdr_file
    )
  }
  
  
  # ========================================================
  # 9. ATTEMPT 1: OFFICIAL GDC USING BASE R
  # ========================================================
  
  cat("\n")
  cat("----------------------------------------------------\n")
  cat("ATTEMPT 1: OFFICIAL GDC API\n")
  cat("----------------------------------------------------\n")
  
  
  attempt1 <- try(
    
    download.file(
      url = official_url,
      destfile = cdr_file,
      mode = "wb",
      method = "libcurl",
      quiet = FALSE
    ),
    
    silent = TRUE
  )
  
  
  cdr_valid <- verify_cdr_file(
    cdr_file
  )
  
  
  if (cdr_valid) {
    
    cat(
      "\nOfficial GDC download succeeded and checksum matches.\n"
    )
    
  } else {
    
    cat(
      "\nOfficial GDC base-R download failed or file did not verify.\n"
    )
    
    
    if (file.exists(cdr_file)) {
      
      unlink(
        cdr_file
      )
    }
    
    
    # ======================================================
    # 10. ATTEMPT 2: OFFICIAL GDC USING CURL
    # ======================================================
    
    cat("\n")
    cat("----------------------------------------------------\n")
    cat("ATTEMPT 2: OFFICIAL GDC USING CURL\n")
    cat("----------------------------------------------------\n")
    
    
    attempt2 <- try(
      
      curl_download(
        url = official_url,
        destfile = cdr_file,
        quiet = FALSE,
        mode = "wb"
      ),
      
      silent = TRUE
    )
    
    
    cdr_valid <- verify_cdr_file(
      cdr_file
    )
    
    
    if (cdr_valid) {
      
      cat(
        "\nOfficial GDC curl download succeeded and checksum matches.\n"
      )
      
    } else {
      
      cat(
        "\nOfficial GDC connection still failed.\n"
      )
      
      
      if (file.exists(cdr_file)) {
        
        unlink(
          cdr_file
        )
      }
      
      
      # ====================================================
      # 11. ATTEMPT 3: CHECKSUM-VERIFIED ZENODO FALLBACK
      # ====================================================
      
      cat("\n")
      cat("----------------------------------------------------\n")
      cat("ATTEMPT 3: CHECKSUM-VERIFIED ZENODO FALLBACK\n")
      cat("----------------------------------------------------\n")
      
      
      attempt3 <- try(
        
        curl_download(
          url = fallback_url,
          destfile = cdr_file,
          quiet = FALSE,
          mode = "wb"
        ),
        
        silent = TRUE
      )
      
      
      cdr_valid <- verify_cdr_file(
        cdr_file
      )
      
      
      if (!cdr_valid) {
        
        stop(
          paste(
            "\nUnable to obtain a checksum-verified",
            "TCGA-CDR workbook."
          )
        )
      }
      
      
      cat(
        "\nFallback download succeeded."
      )
      
      cat(
        "\nMD5 checksum matches official TCGA-CDR.\n"
      )
    }
  }
}


# ==========================================================
# 12. FINAL FILE VERIFICATION
# ==========================================================

observed_md5 <- unname(
  tools::md5sum(
    cdr_file
  )
)

cdr_file_size <- file.info(
  cdr_file
)$size


cat("\n")
cat("====================================================\n")
cat("TCGA-CDR FILE VERIFICATION\n")
cat("====================================================\n")

cat(
  "\nFile:",
  cdr_file
)

cat(
  "\nFile size:",
  cdr_file_size,
  "bytes"
)

cat(
  "\nExpected MD5:",
  expected_md5
)

cat(
  "\nObserved MD5:",
  observed_md5
)

cat(
  "\nChecksum verified:",
  identical(
    tolower(observed_md5),
    tolower(expected_md5)
  ),
  "\n"
)


if (
  !identical(
    tolower(observed_md5),
    tolower(expected_md5)
  )
) {
  
  stop(
    "TCGA-CDR checksum verification failed."
  )
}


# ==========================================================
# 13. INSPECT EXCEL WORKBOOK
# ==========================================================

cdr_sheets <- excel_sheets(
  cdr_file
)

cat("\nWorkbook sheets:\n")
print(cdr_sheets)


if (
  !"TCGA-CDR" %in%
  cdr_sheets
) {
  
  stop(
    "TCGA-CDR sheet not found in workbook."
  )
}


# ==========================================================
# 14. READ TCGA-CDR
# ==========================================================

cdr_all <- read_excel(
  cdr_file,
  sheet = "TCGA-CDR"
)

cdr_all <- as.data.frame(
  cdr_all,
  stringsAsFactors = FALSE
)


cat("\nTCGA-CDR dimensions:\n")
print(dim(cdr_all))

cat("\nTCGA-CDR columns:\n")
print(names(cdr_all))


# ==========================================================
# 15. VERIFY REQUIRED VARIABLES
# ==========================================================

required_columns <- c(
  "type",
  "bcr_patient_barcode",
  "PFI",
  "PFI.time"
)

missing_columns <- setdiff(
  required_columns,
  names(cdr_all)
)

if (
  length(missing_columns) > 0
) {
  
  stop(
    paste(
      "Missing required columns:",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  )
}


# ==========================================================
# 16. FILTER TCGA-CDR TO KIRC
# ==========================================================

cdr_kirc <- cdr_all[
  toupper(
    trimws(
      as.character(
        cdr_all$type
      )
    )
  ) == "KIRC",
  ,
  drop = FALSE
]


cat(
  "\nKIRC records in TCGA-CDR:",
  nrow(cdr_kirc),
  "\n"
)


# ==========================================================
# 17. REMOVE REDACTED CASES IF PRESENT
# ==========================================================

if (
  "Redaction" %in%
  names(cdr_kirc)
) {
  
  redaction_text <- tolower(
    trimws(
      as.character(
        cdr_kirc$Redaction
      )
    )
  )
  
  redacted <- grepl(
    "redact",
    redaction_text
  )
  
  redacted[
    is.na(redacted)
  ] <- FALSE
  
  cat(
    "\nRedacted KIRC cases:",
    sum(redacted),
    "\n"
  )
  
  cdr_kirc <- cdr_kirc[
    !redacted,
    ,
    drop = FALSE
  ]
}


# ==========================================================
# 18. STANDARDIZE PATIENT BARCODES
# ==========================================================

cdr_kirc$bcr_patient_barcode <- toupper(
  trimws(
    as.character(
      cdr_kirc$bcr_patient_barcode
    )
  )
)


# ==========================================================
# 19. CONVERT SURVIVAL VARIABLES TO NUMERIC
# ==========================================================

endpoint_columns <- intersect(
  c(
    "OS",
    "OS.time",
    "DSS",
    "DSS.time",
    "DFI",
    "DFI.time",
    "PFI",
    "PFI.time"
  ),
  names(cdr_kirc)
)


for (
  endpoint_name in endpoint_columns
) {
  
  cdr_kirc[[endpoint_name]] <-
    suppressWarnings(
      as.numeric(
        as.character(
          cdr_kirc[[endpoint_name]]
        )
      )
    )
}


# ==========================================================
# 20. CHECK DUPLICATED CDR PATIENT IDS
# ==========================================================

cdr_duplicate_count <- sum(
  duplicated(
    cdr_kirc$bcr_patient_barcode
  )
)

cat(
  "\nDuplicated KIRC CDR patient IDs:",
  cdr_duplicate_count,
  "\n"
)


if (
  cdr_duplicate_count > 0
) {
  
  stop(
    "Duplicated TCGA-CDR KIRC patient IDs detected."
  )
}


# ==========================================================
# 21. MATCH 533 MULTIMODAL PATIENTS TO CDR
# ==========================================================

cdr_match_index <- match(
  clinical_ids,
  cdr_kirc$bcr_patient_barcode
)

matched_to_cdr <- !is.na(
  cdr_match_index
)


cat("\n")
cat("====================================================\n")
cat("CDR MATCH SUMMARY\n")
cat("====================================================\n")


cat(
  "\nMultimodal patients:",
  length(clinical_ids)
)

cat(
  "\nMatched to CDR:",
  sum(matched_to_cdr)
)

cat(
  "\nNot matched to CDR:",
  sum(!matched_to_cdr),
  "\n"
)


if (
  any(!matched_to_cdr)
) {
  
  cat(
    "\nUnmatched patients:\n"
  )
  
  print(
    clinical_ids[
      !matched_to_cdr
    ]
  )
}


# ==========================================================
# 22. SUBSET MATCHED DATA
# ==========================================================

clinical_cdr <- clinical_matched[
  matched_to_cdr,
  ,
  drop = FALSE
]


sample_map_cdr <- sample_map[
  matched_to_cdr,
  ,
  drop = FALSE
]


cdr_matched <- cdr_kirc[
  cdr_match_index[
    matched_to_cdr
  ],
  ,
  drop = FALSE
]


# ==========================================================
# 23. VERIFY CLINICAL / CDR ORDER
# ==========================================================

clinical_cdr_ids <- toupper(
  as.character(
    clinical_cdr$bcr_patient_barcode
  )
)


cdr_matched_ids <- toupper(
  as.character(
    cdr_matched$bcr_patient_barcode
  )
)


cdr_alignment <- identical(
  clinical_cdr_ids,
  cdr_matched_ids
)


cat(
  "\nClinical/CDR ordering identical:",
  cdr_alignment,
  "\n"
)


if (!cdr_alignment) {
  
  stop(
    "Clinical and CDR patient ordering mismatch."
  )
}


# ==========================================================
# 24. CREATE STANDARDIZED SURVIVAL TABLE
# ==========================================================

survival_table <- data.frame(
  
  patient_id =
    cdr_matched_ids,
  
  PFI_event =
    cdr_matched$PFI,
  
  PFI_time_days =
    cdr_matched$PFI.time,
  
  stringsAsFactors = FALSE
)


if (
  all(
    c(
      "OS",
      "OS.time"
    ) %in%
    names(cdr_matched)
  )
) {
  
  survival_table$OS_event <-
    cdr_matched$OS
  
  survival_table$OS_time_days <-
    cdr_matched$OS.time
}


survival_table$PFI_time_years <-
  survival_table$PFI_time_days /
  365.25


# ==========================================================
# 25. PFI QUALITY CONTROL
# ==========================================================

cat("\n")
cat("====================================================\n")
cat("PFI ENDPOINT AUDIT\n")
cat("====================================================\n")


cat(
  "\nPatients:",
  nrow(survival_table)
)

cat(
  "\nMissing PFI event:",
  sum(
    is.na(
      survival_table$PFI_event
    )
  )
)

cat(
  "\nMissing PFI time:",
  sum(
    is.na(
      survival_table$PFI_time_days
    )
  )
)

cat(
  "\nNegative PFI time:",
  sum(
    survival_table$PFI_time_days < 0,
    na.rm = TRUE
  )
)

cat(
  "\nZero-day PFI:",
  sum(
    survival_table$PFI_time_days == 0,
    na.rm = TRUE
  ),
  "\n"
)


cat("\nPFI event distribution:\n")

print(
  table(
    survival_table$PFI_event,
    useNA = "ifany"
  )
)


cat("\nPFI time summary:\n")

print(
  summary(
    survival_table$PFI_time_days
  )
)


# ==========================================================
# 26. VERIFY EVENT CODING
# ==========================================================

observed_event_codes <- unique(
  survival_table$PFI_event[
    !is.na(
      survival_table$PFI_event
    )
  ]
)

invalid_event_codes <- setdiff(
  observed_event_codes,
  c(
    0,
    1
  )
)


if (
  length(invalid_event_codes) > 0
) {
  
  stop(
    paste(
      "Invalid PFI event code(s):",
      paste(
        invalid_event_codes,
        collapse = ", "
      )
    )
  )
}


# ==========================================================
# 27. DEFINE FINAL PFI-ELIGIBLE COHORT
# ==========================================================

survival_eligible <- (
  
  !is.na(
    survival_table$PFI_event
  ) &
    
    !is.na(
      survival_table$PFI_time_days
    ) &
    
    survival_table$PFI_time_days >= 0
  
)


survival_final <- survival_table[
  survival_eligible,
  ,
  drop = FALSE
]


clinical_survival <- clinical_cdr[
  survival_eligible,
  ,
  drop = FALSE
]


sample_map_survival <- sample_map_cdr[
  survival_eligible,
  ,
  drop = FALSE
]


cat(
  "\nPFI-eligible patients:",
  nrow(survival_final),
  "\n"
)


# ==========================================================
# 28. LOAD RNA MATRICES
# ==========================================================

rna_counts_533 <- readRDS(
  file.path(
    processed_dir,
    "TCGA_KIRC_RNA_raw_counts_533.rds"
  )
)


rna_tpm_533 <- readRDS(
  file.path(
    processed_dir,
    "TCGA_KIRC_RNA_TPM_533.rds"
  )
)


rna_log2_533 <- readRDS(
  file.path(
    processed_dir,
    "TCGA_KIRC_RNA_log2TPM_533.rds"
  )
)


# ==========================================================
# 29. SUBSET RNA TO CDR-MATCHED PATIENTS
# ==========================================================

rna_counts_survival <- rna_counts_533[
  ,
  matched_to_cdr,
  drop = FALSE
]


rna_tpm_survival <- rna_tpm_533[
  ,
  matched_to_cdr,
  drop = FALSE
]


rna_log2_survival <- rna_log2_533[
  ,
  matched_to_cdr,
  drop = FALSE
]


# ==========================================================
# 30. SUBSET RNA TO PFI-ELIGIBLE PATIENTS
# ==========================================================

rna_counts_survival <- rna_counts_survival[
  ,
  survival_eligible,
  drop = FALSE
]


rna_tpm_survival <- rna_tpm_survival[
  ,
  survival_eligible,
  drop = FALSE
]


rna_log2_survival <- rna_log2_survival[
  ,
  survival_eligible,
  drop = FALSE
]


# ==========================================================
# 31. FINAL RNA / OUTCOME ALIGNMENT
# ==========================================================

final_rna_ids <- toupper(
  substr(
    colnames(
      rna_counts_survival
    ),
    1,
    12
  )
)


final_survival_ids <- toupper(
  survival_final$patient_id
)


final_alignment <- identical(
  final_rna_ids,
  final_survival_ids
)


cat(
  "\nFinal RNA / survival alignment:",
  final_alignment,
  "\n"
)


if (!final_alignment) {
  
  stop(
    "RNA and survival outcome order mismatch."
  )
}


# ==========================================================
# 32. SURVIVAL SUMMARY
# ==========================================================

number_events <- sum(
  survival_final$PFI_event == 1
)

number_censored <- sum(
  survival_final$PFI_event == 0
)

event_rate <- mean(
  survival_final$PFI_event
)


cat("\n")
cat("====================================================\n")
cat("FINAL MULTIMODAL SURVIVAL COHORT\n")
cat("====================================================\n")


cat(
  "\nPatients:",
  nrow(survival_final)
)

cat(
  "\nRNA features:",
  nrow(rna_counts_survival)
)

cat(
  "\nPFI events:",
  number_events
)

cat(
  "\nPFI censored:",
  number_censored
)

cat(
  "\nPFI event rate:",
  round(
    event_rate,
    4
  ),
  "\n"
)


# ==========================================================
# 33. KAPLAN-MEIER ESTIMATE
# ==========================================================

pfi_surv <- Surv(
  
  time =
    survival_final$PFI_time_days,
  
  event =
    survival_final$PFI_event
)


pfi_km <- survfit(
  pfi_surv ~ 1
)


evaluation_times <- c(
  365.25,
  3 * 365.25,
  5 * 365.25
)


pfi_summary <- summary(
  pfi_km,
  times = evaluation_times,
  extend = TRUE
)


pfi_probability_table <- data.frame(
  
  year = c(
    1,
    3,
    5
  ),
  
  n_risk =
    pfi_summary$n.risk,
  
  PFI_probability =
    pfi_summary$surv,
  
  lower_95CI =
    pfi_summary$lower,
  
  upper_95CI =
    pfi_summary$upper
)


cat(
  "\nPFI estimates at 1, 3 and 5 years:\n"
)

print(
  pfi_probability_table
)


# ==========================================================
# 34. REVERSE KM FOLLOW-UP
# ==========================================================

reverse_km <- survfit(
  
  Surv(
    survival_final$PFI_time_days,
    1 - survival_final$PFI_event
  ) ~ 1
  
)


median_followup_days <- unname(
  reverse_km$table[
    "median"
  ]
)


median_followup_years <-
  median_followup_days /
  365.25


cat(
  "\nMedian reverse-KM follow-up:",
  round(
    median_followup_years,
    2
  ),
  "years\n"
)


# ==========================================================
# 35. SAVE KM PLOT
# ==========================================================

pdf(
  file.path(
    results_dir,
    "TCGA_KIRC_PFI_Kaplan_Meier.pdf"
  ),
  width = 8,
  height = 6
)


plot(
  
  pfi_km,
  
  xscale = 365.25,
  
  xlab =
    "Time from diagnosis (years)",
  
  ylab =
    "Progression-free probability",
  
  main =
    "TCGA-KIRC Progression-Free Interval",
  
  conf.int = TRUE,
  
  mark.time = TRUE,
  
  lwd = 2
)


grid()

dev.off()


# ==========================================================
# 36. SAVE ENDPOINT TABLE
# ==========================================================

write.csv(
  
  survival_final,
  
  file = file.path(
    processed_dir,
    "TCGA_KIRC_PFI_endpoint.csv"
  ),
  
  row.names = FALSE
)


saveRDS(
  
  survival_final,
  
  file = file.path(
    processed_dir,
    "TCGA_KIRC_PFI_endpoint.rds"
  )
)


# ==========================================================
# 37. SAVE CLINICAL SURVIVAL COHORT
# ==========================================================

saveRDS(
  
  clinical_survival,
  
  file = file.path(
    processed_dir,
    "TCGA_KIRC_clinical_survival_cohort.rds"
  )
)


write.csv(
  
  clinical_survival,
  
  file = file.path(
    processed_dir,
    "TCGA_KIRC_clinical_survival_cohort.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 38. SAVE RNA SURVIVAL MATRICES
# ==========================================================

saveRDS(
  
  rna_counts_survival,
  
  file = file.path(
    processed_dir,
    "TCGA_KIRC_RNA_counts_survival_cohort.rds"
  ),
  
  compress = TRUE
)


saveRDS(
  
  rna_tpm_survival,
  
  file = file.path(
    processed_dir,
    "TCGA_KIRC_RNA_TPM_survival_cohort.rds"
  ),
  
  compress = TRUE
)


saveRDS(
  
  rna_log2_survival,
  
  file = file.path(
    processed_dir,
    "TCGA_KIRC_RNA_log2TPM_survival_cohort.rds"
  ),
  
  compress = TRUE
)


# ==========================================================
# 39. SAVE SAMPLE MAP
# ==========================================================

write.csv(
  
  sample_map_survival,
  
  file = file.path(
    processed_dir,
    "TCGA_KIRC_survival_cohort_sample_map.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 40. SAVE PFI SUMMARY
# ==========================================================

write.csv(
  
  pfi_probability_table,
  
  file = file.path(
    results_dir,
    "TCGA_KIRC_PFI_1_3_5_year_estimates.csv"
  ),
  
  row.names = FALSE
)


# ==========================================================
# 41. SAVE FULL AUDIT REPORT
# ==========================================================

audit_file <- file.path(
  results_dir,
  "TCGA_KIRC_survival_endpoint_audit.txt"
)


sink(
  audit_file
)


cat(
  "TCGA-KIRC MULTIMODAL SURVIVAL ENDPOINT AUDIT\n"
)

cat(
  "=============================================\n\n"
)


cat(
  "Official TCGA-CDR MD5:",
  expected_md5,
  "\n"
)


cat(
  "Observed TCGA-CDR MD5:",
  observed_md5,
  "\n"
)


cat(
  "Checksum verified:",
  identical(
    expected_md5,
    observed_md5
  ),
  "\n\n"
)


cat(
  "Original multimodal patients:",
  length(clinical_ids),
  "\n"
)


cat(
  "Matched to TCGA-CDR:",
  sum(matched_to_cdr),
  "\n"
)


cat(
  "Final PFI analytic patients:",
  nrow(survival_final),
  "\n"
)


cat(
  "PFI events:",
  number_events,
  "\n"
)


cat(
  "PFI censored:",
  number_censored,
  "\n"
)


cat(
  "PFI event rate:",
  event_rate,
  "\n"
)


cat(
  "RNA features:",
  nrow(rna_counts_survival),
  "\n"
)


cat(
  "Final RNA/outcome alignment:",
  final_alignment,
  "\n"
)


cat(
  "Median reverse-KM follow-up:",
  median_followup_years,
  "years\n\n"
)


cat(
  "PFI estimates:\n"
)


print(
  pfi_probability_table
)


sink()


# ==========================================================
# 42. SAVE SESSION INFO
# ==========================================================

capture.output(
  
  sessionInfo(),
  
  file = file.path(
    results_dir,
    "sessionInfo_survival_endpoint.txt"
  )
)


# ==========================================================
# 43. FINAL SCREEN SUMMARY
# ==========================================================

cat("\n")
cat("====================================================\n")
cat("SURVIVAL ENDPOINT CONSTRUCTION COMPLETE\n")
cat("====================================================\n")


cat(
  "\nTCGA-CDR checksum verified:",
  identical(
    expected_md5,
    observed_md5
  )
)


cat(
  "\nOriginal multimodal patients:",
  length(clinical_ids)
)


cat(
  "\nMatched to TCGA-CDR:",
  sum(matched_to_cdr)
)


cat(
  "\nFinal PFI analytic cohort:",
  nrow(survival_final)
)


cat(
  "\nPFI events:",
  number_events
)


cat(
  "\nPFI censored:",
  number_censored
)


cat(
  "\nPFI event rate:",
  round(
    event_rate,
    4
  )
)


cat(
  "\nRNA features:",
  nrow(rna_counts_survival)
)


cat(
  "\nFinal RNA/outcome alignment:",
  final_alignment
)


cat(
  "\nMedian follow-up:",
  round(
    median_followup_years,
    2
  ),
  "years"
)


cat("\n")
cat("====================================================\n")




