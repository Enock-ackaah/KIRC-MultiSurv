# Create project directory
project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

dir.create(project_dir, recursive = TRUE, showWarnings = FALSE)

dir.create(
  file.path(project_dir, "data", "raw"),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  file.path(project_dir, "data", "processed"),
  recursive = TRUE,
  showWarnings = FALSE
)

setwd(project_dir)

getwd()
for (pkg in c("TCGAbiolinks", "SummarizedExperiment")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Missing dependency: ", pkg, ". Run scripts/tools/install_dependencies.R before analysis.")
  }
}
library(TCGAbiolinks)
library(SummarizedExperiment)
clinical_kirc <- GDCquery_clinic(
  project = "TCGA-KIRC",
  type = "clinical"
)

dim(clinical_kirc)
head(clinical_kirc)


write.csv(
  clinical_kirc,
  file = file.path(
    project_dir,
    "data",
    "raw",
    "TCGA_KIRC_clinical_raw.csv"
  ),
  row.names = FALSE
)
saveRDS(
  clinical_kirc,
  file = file.path(
    project_dir,
    "data",
    "raw",
    "TCGA_KIRC_clinical_raw.rds"
  )
)
length(unique(clinical_kirc$bcr_patient_barcode))
sum(duplicated(clinical_kirc$bcr_patient_barcode))
head(clinical_kirc$bcr_patient_barcode, 10)







############################################################
# TCGA-KIRC MULTIMODAL TRANSFORMER PROJECT
# PART 2: RNA-seq QUERY, MATCHING, DOWNLOAD, PREPARATION
############################################################

# ----------------------------------------------------------
# 0. Load required libraries
# ----------------------------------------------------------

library(TCGAbiolinks)
library(SummarizedExperiment)

# ----------------------------------------------------------
# 1. Set project directory
# ----------------------------------------------------------

project_dir <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)

setwd(project_dir)

cat("\nProject directory:\n")
print(getwd())

# ----------------------------------------------------------
# 2. Confirm clinical data object exists
# ----------------------------------------------------------

if (!exists("clinical_kirc")) {
  
  clinical_file <- file.path(
    project_dir,
    "data",
    "raw",
    "TCGA_KIRC_clinical_raw.rds"
  )
  
  if (!file.exists(clinical_file)) {
    stop("Clinical RDS file was not found.")
  }
  
  clinical_kirc <- readRDS(clinical_file)
}

cat("\nClinical dataset dimensions:\n")
print(dim(clinical_kirc))

cat("\nNumber of unique clinical patients:\n")
print(length(unique(clinical_kirc$bcr_patient_barcode)))

cat("\nNumber of duplicated clinical patient IDs:\n")
print(sum(duplicated(clinical_kirc$bcr_patient_barcode)))

# ----------------------------------------------------------
# 3. Query TCGA-KIRC RNA-seq data
# ----------------------------------------------------------

cat("\nQuerying TCGA-KIRC RNA-seq data from GDC...\n")

query_rna <- GDCquery(
  project = "TCGA-KIRC",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type = "Primary Tumor"
)

cat("\nRNA-seq query completed.\n")

# ----------------------------------------------------------
# 4. Extract RNA-seq query results
# ----------------------------------------------------------

rna_results <- getResults(query_rna)

cat("\nRNA query result dimensions:\n")
print(dim(rna_results))

cat("\nFirst rows of RNA query metadata:\n")
print(head(rna_results))

cat("\nAvailable columns in RNA query metadata:\n")
print(names(rna_results))

# ----------------------------------------------------------
# 5. Identify RNA sample barcode column
# ----------------------------------------------------------

# TCGAbiolinks query outputs can differ slightly by version.
# We search for likely barcode/sample columns automatically.

possible_barcode_columns <- c(
  "cases",
  "sample.submitter_id",
  "sample_submitter_id",
  "barcode"
)

barcode_column <- possible_barcode_columns[
  possible_barcode_columns %in% names(rna_results)
]

if (length(barcode_column) == 0) {
  stop(
    paste(
      "Could not automatically identify RNA barcode column.",
      "Inspect names(rna_results) and determine the TCGA sample ID column."
    )
  )
}

barcode_column <- barcode_column[1]

cat("\nRNA barcode column detected:\n")
print(barcode_column)

# ----------------------------------------------------------
# 6. Extract 12-character TCGA patient IDs
# ----------------------------------------------------------

rna_sample_ids <- as.character(
  rna_results[[barcode_column]]
)

rna_patient_ids <- substr(
  rna_sample_ids,
  1,
  12
)

cat("\nNumber of RNA-seq files:\n")
print(nrow(rna_results))

cat("\nNumber of unique RNA-seq patients:\n")
print(length(unique(rna_patient_ids)))

cat("\nExample RNA patient IDs:\n")
print(head(unique(rna_patient_ids), 10))

# ----------------------------------------------------------
# 7. Match RNA patients with clinical patients
# ----------------------------------------------------------

clinical_patient_ids <- unique(
  clinical_kirc$bcr_patient_barcode
)

matched_patient_ids <- intersect(
  clinical_patient_ids,
  unique(rna_patient_ids)
)

cat("\n--------------------------------------------------\n")
cat("MULTIMODAL COHORT SUMMARY\n")
cat("--------------------------------------------------\n")

cat(
  "Clinical patients:",
  length(clinical_patient_ids),
  "\n"
)

cat(
  "RNA-seq patients:",
  length(unique(rna_patient_ids)),
  "\n"
)

cat(
  "Matched clinical + RNA-seq patients:",
  length(matched_patient_ids),
  "\n"
)

cat(
  "Clinical patients without RNA-seq:",
  length(setdiff(clinical_patient_ids, unique(rna_patient_ids))),
  "\n"
)

cat(
  "RNA-seq patients without clinical data:",
  length(setdiff(unique(rna_patient_ids), clinical_patient_ids)),
  "\n"
)

# ----------------------------------------------------------
# 8. Save query metadata and matched patient IDs
# ----------------------------------------------------------

write.csv(
  rna_results,
  file = file.path(
    project_dir,
    "data",
    "raw",
    "TCGA_KIRC_RNAseq_query_metadata.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    patient_id = matched_patient_ids
  ),
  file = file.path(
    project_dir,
    "data",
    "raw",
    "TCGA_KIRC_matched_clinical_RNA_patient_IDs.csv"
  ),
  row.names = FALSE
)

saveRDS(
  query_rna,
  file = file.path(
    project_dir,
    "data",
    "raw",
    "TCGA_KIRC_RNAseq_query_object.rds"
  )
)

# ----------------------------------------------------------
# 9. Create RNA download directory
# ----------------------------------------------------------

rna_download_dir <- file.path(
  project_dir,
  "data",
  "raw",
  "GDCdata"
)

dir.create(
  rna_download_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 10. Download RNA-seq STAR-Counts files
# ----------------------------------------------------------

cat("\nStarting RNA-seq download...\n")

GDCdownload(
  query = query_rna,
  method = "api",
  directory = rna_download_dir,
  files.per.chunk = 50
)

cat("\nRNA-seq download completed.\n")

# ----------------------------------------------------------
# 11. Prepare RNA-seq SummarizedExperiment object
# ----------------------------------------------------------

cat("\nPreparing RNA-seq SummarizedExperiment object...\n")

rna_kirc <- GDCprepare(
  query = query_rna,
  directory = rna_download_dir,
  summarizedExperiment = TRUE
)

cat("\nRNA-seq object dimensions:\n")
print(dim(rna_kirc))

cat("\nRNA-seq assay names:\n")
print(assayNames(rna_kirc))

cat("\nExample RNA-seq sample barcodes:\n")
print(head(colnames(rna_kirc), 10))

# ----------------------------------------------------------
# 12. Save prepared RNA-seq object
# ----------------------------------------------------------

saveRDS(
  rna_kirc,
  file = file.path(
    project_dir,
    "data",
    "raw",
    "TCGA_KIRC_RNAseq_STAR_Counts_raw.rds"
  )
)

# ----------------------------------------------------------
# 13. Extract patient IDs from prepared RNA object
# ----------------------------------------------------------

prepared_rna_patient_ids <- substr(
  colnames(rna_kirc),
  1,
  12
)

cat("\nUnique patients in prepared RNA object:\n")
print(length(unique(prepared_rna_patient_ids)))

# ----------------------------------------------------------
# 14. Match prepared RNA object with clinical data
# ----------------------------------------------------------

final_matched_ids <- intersect(
  clinical_patient_ids,
  unique(prepared_rna_patient_ids)
)

cat("\nFinal matched clinical + prepared RNA patients:\n")
print(length(final_matched_ids))

# ----------------------------------------------------------
# 15. Save final patient matching table
# ----------------------------------------------------------

patient_match_table <- data.frame(
  patient_id = final_matched_ids,
  has_clinical = final_matched_ids %in% clinical_patient_ids,
  has_rna = final_matched_ids %in% prepared_rna_patient_ids
)

write.csv(
  patient_match_table,
  file = file.path(
    project_dir,
    "data",
    "processed",
    "TCGA_KIRC_multimodal_patient_match_table.csv"
  ),
  row.names = FALSE
)

# ----------------------------------------------------------
# 16. Save session information for reproducibility
# ----------------------------------------------------------

capture.output(
  sessionInfo(),
  file = file.path(
    project_dir,
    "data",
    "raw",
    "R_sessionInfo.txt"
  )
)

# ----------------------------------------------------------
# 17. Final summary
# ----------------------------------------------------------

cat("\n==================================================\n")
cat("DOWNLOAD AND MATCHING COMPLETE\n")
cat("==================================================\n")

cat(
  "Clinical patients:",
  length(clinical_patient_ids),
  "\n"
)

cat(
  "Prepared RNA patients:",
  length(unique(prepared_rna_patient_ids)),
  "\n"
)

cat(
  "Final matched multimodal cohort:",
  length(final_matched_ids),
  "\n"
)

cat(
  "RNA object dimensions:",
  nrow(rna_kirc),
  "features x",
  ncol(rna_kirc),
  "samples\n"
)

cat("\nAvailable assays:\n")
print(assayNames(rna_kirc))

cat("\nAll major raw objects have been saved.\n")








