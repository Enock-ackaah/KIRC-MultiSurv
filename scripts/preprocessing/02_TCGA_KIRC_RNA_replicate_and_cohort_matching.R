############################################################
# TCGA-KIRC MULTIMODAL TRANSFORMER PROJECT
#
# SCRIPT 02
# RESOLVE RNA REPLICATES AND BUILD MATCHED
# CLINICAL + RNA MULTIMODAL COHORT
############################################################


# ==========================================================
# 1. LOAD REQUIRED PACKAGES
# ==========================================================

library(SummarizedExperiment)


# ==========================================================
# 2. PROJECT DIRECTORY
# ==========================================================

project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

setwd(project_dir)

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

dir.create(
  processed_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("\n====================================================\n")
cat("TCGA-KIRC MULTIMODAL COHORT CONSTRUCTION\n")
cat("====================================================\n")

cat("\nProject directory:\n")
print(getwd())


# ==========================================================
# 3. LOAD RAW CLINICAL DATA
# ==========================================================

clinical_file <- file.path(
  raw_dir,
  "TCGA_KIRC_clinical_raw.rds"
)

if (!file.exists(clinical_file)) {
  stop(
    "Clinical data file was not found:\n",
    clinical_file
  )
}

clinical_kirc <- readRDS(clinical_file)

cat("\nClinical dataset dimensions:\n")
print(dim(clinical_kirc))

cat("\nUnique clinical patients:\n")
print(
  length(
    unique(
      clinical_kirc$bcr_patient_barcode
    )
  )
)


# ==========================================================
# 4. LOAD PREPARED RNA-SEQ DATA
# ==========================================================

rna_file <- file.path(
  raw_dir,
  "TCGA_KIRC_RNAseq_STAR_Counts_raw.rds"
)

if (!file.exists(rna_file)) {
  stop(
    "RNA-seq RDS file was not found:\n",
    rna_file
  )
}

rna_kirc <- readRDS(rna_file)

cat("\nRNA-seq object dimensions:\n")
print(dim(rna_kirc))

cat("\nAvailable RNA assays:\n")
print(assayNames(rna_kirc))


# ==========================================================
# 5. EXTRACT RNA SAMPLE BARCODES
# ==========================================================

rna_sample_barcode <- colnames(rna_kirc)

rna_patient_id <- substr(
  rna_sample_barcode,
  1,
  12
)

cat("\nNumber of RNA samples:\n")
print(length(rna_sample_barcode))

cat("\nNumber of unique RNA patients:\n")
print(length(unique(rna_patient_id)))


# ==========================================================
# 6. EXTRACT RAW UNSTRANDED COUNTS
# ==========================================================

if (!"unstranded" %in% assayNames(rna_kirc)) {
  stop(
    "The 'unstranded' count assay was not found."
  )
}

rna_counts_all <- assay(
  rna_kirc,
  "unstranded"
)

cat("\nRaw count matrix dimensions:\n")
print(dim(rna_counts_all))


# ==========================================================
# 7. CALCULATE LIBRARY SIZE FOR EACH SAMPLE
# ==========================================================

library_size <- colSums(
  rna_counts_all,
  na.rm = TRUE
)

summary(library_size)


# ==========================================================
# 8. CREATE RNA SAMPLE METADATA TABLE
# ==========================================================

rna_sample_table <- data.frame(
  sample_barcode = rna_sample_barcode,
  patient_id = rna_patient_id,
  library_size = as.numeric(library_size),
  stringsAsFactors = FALSE
)

cat("\nFirst RNA sample records:\n")
print(
  head(
    rna_sample_table,
    10
  )
)


# ==========================================================
# 9. IDENTIFY PATIENTS WITH MULTIPLE RNA SAMPLES
# ==========================================================

samples_per_patient <- table(
  rna_sample_table$patient_id
)

duplicate_patient_ids <- names(
  samples_per_patient[
    samples_per_patient > 1
  ]
)

cat("\nPatients with more than one RNA sample:\n")
print(length(duplicate_patient_ids))

cat("\nNumber of extra RNA samples beyond one per patient:\n")

print(
  nrow(rna_sample_table) -
    length(unique(rna_sample_table$patient_id))
)

cat("\nDuplicate patient IDs:\n")
print(duplicate_patient_ids)


# ==========================================================
# 10. CREATE DETAILED DUPLICATE-SAMPLE TABLE
# ==========================================================

duplicate_sample_table <- rna_sample_table[
  rna_sample_table$patient_id %in%
    duplicate_patient_ids,
]

duplicate_sample_table <- duplicate_sample_table[
  order(
    duplicate_sample_table$patient_id,
    -duplicate_sample_table$library_size
  ),
]

cat("\nDuplicate sample information:\n")
print(duplicate_sample_table)


# Save duplicate information

write.csv(
  duplicate_sample_table,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_duplicate_RNA_samples.csv"
  ),
  row.names = FALSE
)


# ==========================================================
# 11. SELECT ONE RNA SAMPLE PER PATIENT
#
# RULE:
# Select the primary-tumor sample with the largest
# sequencing library size.
#
# Ties are broken deterministically by sample barcode.
# ==========================================================

rna_sample_table <- rna_sample_table[
  order(
    rna_sample_table$patient_id,
    -rna_sample_table$library_size,
    rna_sample_table$sample_barcode
  ),
]

selected_sample_table <- rna_sample_table[
  !duplicated(
    rna_sample_table$patient_id
  ),
]


cat("\nSelected samples:\n")
print(nrow(selected_sample_table))

cat("\nUnique selected patients:\n")
print(
  length(
    unique(
      selected_sample_table$patient_id
    )
  )
)


# ==========================================================
# 12. SAVE SAMPLE-SELECTION RECORD
# ==========================================================

write.csv(
  selected_sample_table,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_selected_RNA_sample_per_patient.csv"
  ),
  row.names = FALSE
)


# ==========================================================
# 13. SUBSET RNA OBJECT TO SELECTED SAMPLES
# ==========================================================

selected_sample_barcodes <-
  selected_sample_table$sample_barcode

rna_one_per_patient <- rna_kirc[
  ,
  selected_sample_barcodes
]


cat("\nRNA object after one-sample-per-patient selection:\n")

print(
  dim(
    rna_one_per_patient
  )
)


# ==========================================================
# 14. VERIFY EXACTLY ONE SAMPLE PER PATIENT
# ==========================================================

final_rna_patient_ids <- substr(
  colnames(
    rna_one_per_patient
  ),
  1,
  12
)

cat("\nRNA samples after replicate resolution:\n")
print(length(final_rna_patient_ids))

cat("\nUnique RNA patients after replicate resolution:\n")
print(length(unique(final_rna_patient_ids)))

cat("\nRemaining duplicated patient IDs:\n")
print(
  sum(
    duplicated(
      final_rna_patient_ids
    )
  )
)


if (
  length(final_rna_patient_ids) !=
  length(unique(final_rna_patient_ids))
) {
  stop(
    "Duplicate patients still remain."
  )
}


# ==========================================================
# 15. IDENTIFY CLINICAL + RNA OVERLAP
# ==========================================================

clinical_patient_ids <-
  as.character(
    clinical_kirc$bcr_patient_barcode
  )

matched_patient_ids <- intersect(
  clinical_patient_ids,
  final_rna_patient_ids
)

cat("\n====================================================\n")
cat("MATCHING SUMMARY\n")
cat("====================================================\n")

cat(
  "\nClinical patients:",
  length(unique(clinical_patient_ids)),
  "\n"
)

cat(
  "RNA patients:",
  length(unique(final_rna_patient_ids)),
  "\n"
)

cat(
  "Matched multimodal patients:",
  length(matched_patient_ids),
  "\n"
)

cat(
  "Clinical patients without RNA:",
  length(
    setdiff(
      clinical_patient_ids,
      final_rna_patient_ids
    )
  ),
  "\n"
)


# ==========================================================
# 16. SUBSET CLINICAL DATA TO MATCHED PATIENTS
# ==========================================================

clinical_matched <- clinical_kirc[
  clinical_kirc$bcr_patient_barcode %in%
    matched_patient_ids,
]


# ==========================================================
# 17. ORDER CLINICAL DATA TO MATCH RNA PATIENT ORDER
# ==========================================================

clinical_match_index <- match(
  final_rna_patient_ids,
  clinical_matched$bcr_patient_barcode
)

if (
  any(
    is.na(
      clinical_match_index
    )
  )
) {
  stop(
    "At least one RNA patient could not be matched to clinical data."
  )
}

clinical_matched <- clinical_matched[
  clinical_match_index,
]


# ==========================================================
# 18. VERIFY PERFECT PATIENT ALIGNMENT
# ==========================================================

alignment_test <- identical(
  as.character(
    clinical_matched$bcr_patient_barcode
  ),
  final_rna_patient_ids
)

cat("\nClinical/RNA patient ordering identical:\n")
print(alignment_test)

if (!alignment_test) {
  stop(
    "Clinical and RNA patient ordering is not identical."
  )
}


# ==========================================================
# 19. EXTRACT FINAL RAW COUNT MATRIX
# ==========================================================

rna_counts <- assay(
  rna_one_per_patient,
  "unstranded"
)

cat("\nFinal raw-count dimensions:\n")
print(dim(rna_counts))


# ==========================================================
# 20. EXTRACT TPM MATRIX
# ==========================================================

if (!"tpm_unstrand" %in%
    assayNames(rna_one_per_patient)) {
  
  stop(
    "TPM assay 'tpm_unstrand' not found."
  )
}

rna_tpm <- assay(
  rna_one_per_patient,
  "tpm_unstrand"
)

cat("\nFinal TPM matrix dimensions:\n")
print(dim(rna_tpm))


# ==========================================================
# 21. CREATE LOG2(TPM + 1)
#
# This is NOT yet the final modeling matrix.
#
# We preserve it now because it is useful for:
# - exploratory analysis
# - visualization
# - neural-network input after proper training-only
#   filtering and scaling
# ==========================================================

rna_log2_tpm <- log2(
  rna_tpm + 1
)

cat("\nLog2(TPM + 1) matrix dimensions:\n")
print(dim(rna_log2_tpm))


# ==========================================================
# 22. EXTRACT GENE ANNOTATION
# ==========================================================

gene_annotation <- as.data.frame(
  rowData(
    rna_one_per_patient
  )
)

cat("\nGene annotation dimensions:\n")
print(dim(gene_annotation))

cat("\nGene annotation columns:\n")
print(names(gene_annotation))


# ==========================================================
# 23. ADD ENSEMBL IDENTIFIER IF NEEDED
# ==========================================================

gene_annotation$ensembl_id <- rownames(
  rna_one_per_patient
)


# ==========================================================
# 24. CREATE PATIENT-LEVEL RNA SAMPLE MAP
# ==========================================================

final_sample_map <- data.frame(
  patient_id = final_rna_patient_ids,
  selected_rna_sample = colnames(
    rna_one_per_patient
  ),
  stringsAsFactors = FALSE
)

final_sample_map$clinical_match <- (
  final_sample_map$patient_id ==
    clinical_matched$bcr_patient_barcode
)


# ==========================================================
# 25. FINAL VALIDATION CHECKS
# ==========================================================

cat("\n====================================================\n")
cat("FINAL VALIDATION\n")
cat("====================================================\n")

cat(
  "\nNumber of multimodal patients:",
  nrow(clinical_matched),
  "\n"
)

cat(
  "Number of RNA columns:",
  ncol(rna_counts),
  "\n"
)

cat(
  "Clinical/RNA alignment:",
  alignment_test,
  "\n"
)

cat(
  "Duplicated RNA patient IDs:",
  sum(
    duplicated(
      final_rna_patient_ids
    )
  ),
  "\n"
)


if (
  nrow(clinical_matched) !=
  ncol(rna_counts)
) {
  
  stop(
    "Clinical and RNA sample sizes differ."
  )
}


# ==========================================================
# 26. SAVE CLEAN MATCHED CLINICAL DATA
# ==========================================================

saveRDS(
  clinical_matched,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_clinical_matched_533.rds"
  )
)

write.csv(
  clinical_matched,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_clinical_matched_533.csv"
  ),
  row.names = FALSE
)


# ==========================================================
# 27. SAVE CLEAN RNA OBJECT
# ==========================================================

saveRDS(
  rna_one_per_patient,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_RNA_one_sample_per_patient.rds"
  )
)


# ==========================================================
# 28. SAVE RNA MATRICES
#
# RDS is preferred because these matrices are large.
# ==========================================================

saveRDS(
  rna_counts,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_RNA_raw_counts_533.rds"
  ),
  compress = TRUE
)

saveRDS(
  rna_tpm,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_RNA_TPM_533.rds"
  ),
  compress = TRUE
)

saveRDS(
  rna_log2_tpm,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_RNA_log2TPM_533.rds"
  ),
  compress = TRUE
)


# ==========================================================
# 29. SAVE GENE ANNOTATION
# ==========================================================

write.csv(
  gene_annotation,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_gene_annotation.csv"
  ),
  row.names = FALSE
)


# ==========================================================
# 30. SAVE PATIENT/SAMPLE MATCHING TABLE
# ==========================================================

write.csv(
  final_sample_map,
  file = file.path(
    processed_dir,
    "TCGA_KIRC_final_patient_sample_map.csv"
  ),
  row.names = FALSE
)


# ==========================================================
# 31. SAVE COHORT SUMMARY
# ==========================================================

summary_file <- file.path(
  processed_dir,
  "TCGA_KIRC_multimodal_cohort_summary.txt"
)

sink(summary_file)

cat(
  "TCGA-KIRC MULTIMODAL COHORT SUMMARY\n"
)

cat(
  "===================================\n\n"
)

cat(
  "Original clinical patients:",
  length(unique(clinical_patient_ids)),
  "\n"
)

cat(
  "Original RNA samples:",
  ncol(rna_kirc),
  "\n"
)

cat(
  "Original unique RNA patients:",
  length(unique(rna_patient_id)),
  "\n"
)

cat(
  "Extra RNA samples:",
  ncol(rna_kirc) -
    length(unique(rna_patient_id)),
  "\n"
)

cat(
  "Patients with duplicate RNA profiles:",
  length(duplicate_patient_ids),
  "\n"
)

cat(
  "Selected RNA samples:",
  ncol(rna_one_per_patient),
  "\n"
)

cat(
  "Final matched multimodal patients:",
  nrow(clinical_matched),
  "\n"
)

cat(
  "RNA features:",
  nrow(rna_one_per_patient),
  "\n"
)

cat(
  "Clinical variables:",
  ncol(clinical_matched),
  "\n"
)

cat(
  "Clinical/RNA ordering verified:",
  alignment_test,
  "\n"
)

sink()


# ==========================================================
# 32. SAVE R SESSION INFORMATION
# ==========================================================

capture.output(
  sessionInfo(),
  file = file.path(
    processed_dir,
    "sessionInfo_cohort_construction.txt"
  )
)


# ==========================================================
# 33. FINAL OUTPUT
# ==========================================================

cat("\n\n")
cat("====================================================\n")
cat("MULTIMODAL COHORT CONSTRUCTION COMPLETE\n")
cat("====================================================\n")

cat(
  "\nOriginal clinical patients:",
  length(unique(clinical_patient_ids))
)

cat(
  "\nOriginal RNA samples:",
  ncol(rna_kirc)
)

cat(
  "\nUnique RNA patients:",
  length(unique(rna_patient_id))
)

cat(
  "\nPatients with multiple RNA samples:",
  length(duplicate_patient_ids)
)

cat(
  "\nRNA samples after replicate resolution:",
  ncol(rna_one_per_patient)
)

cat(
  "\nFinal clinical + RNA cohort:",
  nrow(clinical_matched)
)

cat(
  "\nRNA features:",
  nrow(rna_one_per_patient)
)

cat(
  "\nClinical/RNA ordering verified:",
  alignment_test
)

cat("\n\nFiles saved to:\n")
cat(processed_dir)

cat("\n====================================================\n")

