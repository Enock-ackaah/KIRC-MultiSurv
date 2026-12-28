# ==============================================================================
# SCRIPT 19 - ALTERNATIVE EXTERNAL COHORT IDENTIFICATION AND ELIGIBILITY SCREEN
# Enock Kumi Ackaah | TCGA-KIRC Multimodal Transformer
# TRACERx Renal metadata only. No expression acquisition or model inference.
# ==============================================================================
rm(list = ls())
options(stringsAsFactors = FALSE, timeout = 180)

# 1. Configuration and prior decision -----------------------------------------
root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(root))
setwd(root)
results <- file.path(root, "results")
ext <- file.path(root, "data", "external_validation", "TRACERx_Renal")
dir.create(ext, recursive = TRUE, showWarnings = FALSE)
prefix <- "TCGA_KIRC_external_19_"
save_csv <- function(x, s) write.csv(x, file.path(results, paste0(prefix, s, ".csv")),
                                    row.names = FALSE, na = "")
run_status <- function(s) save_csv(data.frame(status = s,
  inference_authorized = FALSE), "run_status")
run_status("INCOMPLETE")
prior <- read.csv(file.path(results,
  "TCGA_KIRC_external_CPTAC_18D1_analysis_decision.csv"))
stopifnot(identical(prior$status[prior$analysis ==
  "Same-endpoint external PFI validation"], "BLOCKED"))
if (!requireNamespace("httr", quietly = TRUE) ||
    !requireNamespace("jsonlite", quietly = TRUE)) {
  stop('Install packages with install.packages(c("httr","jsonlite")), then rerun.')
}

# 2. Source-screened shortlist (not a systematic review) ----------------------
shortlist <- data.frame(
  cohort = c("TRACERx Renal 2025", "GSE254566", "RECA-EU",
             "E-MTAB-1980", "GSE167573"),
  reported_scope = c("79 patients, 243 multiregion samples",
    "91 sequenced cases, recurrence-enriched discovery cohort",
    "Independent renal cancer resource; ccRCC subset and RNA availability to verify",
    "Published clear cell cohort", "TFE3-translocation renal carcinoma"),
  RNA = c("Bulk RNA-seq; hg19 STAR/RSEM; VST also distributed",
    "Capture whole-transcriptome sequencing (archival tissue)",
    "RNA data reported; authorized access and scale need verification",
    "Microarray", "RNA-seq, different histology"),
  outcome = c("PFS in months and total follow-up in original analysis",
    "Post-nephrectomy DFS", "Endpoint metadata not verified",
    "Survival data; PFI equivalence not verified", "Not assessed"),
  decision = c("PRIORITY_METADATA_ONLY", "BACKUP_ALTERNATIVE_ESTIMAND",
    "PENDING_AUTHORIZED_ACCESS", "CROSS_PLATFORM_ONLY", "EXCLUDE_HISTOLOGY"),
  source = c("https://pmc.ncbi.nlm.nih.gov/articles/PMC11873726/",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254566",
    "https://docs.icgc-argo.org/docs/data-access/icgc-25k-data",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC6113007/",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167573"))
save_csv(shortlist, "candidate_cohort_registry")

# 3. Pin public repository revision and inventory data files ------------------
repo <- "sanroman-24/tx100_rna_2024"
api <- paste0("https://api.github.com/repos/", repo)
get_json <- function(url) {
  z <- httr::GET(url, httr::user_agent("TCGA-KIRC-research-metadata-audit"),
                 httr::timeout(90))
  httr::stop_for_status(z)
  jsonlite::fromJSON(httr::content(z, as = "text", encoding = "UTF-8"))
}
# Use the same commit on later runs unless a new review explicitly changes it.
pin_file <- file.path(ext, "source_commit.txt")
if (file.exists(pin_file)) {
  sha <- trimws(readLines(pin_file, warn = FALSE))
} else {
  sha <- get_json(paste0(api, "/commits/main"))$sha
  stopifnot(length(sha) == 1L, grepl("^[a-f0-9]{40}$", sha))
  writeLines(sha, pin_file)
}
stopifnot(length(sha) == 1L, grepl("^[a-f0-9]{40}$", sha))
dest <- file.path(ext, "metadata", sha)
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
commit_info <- get_json(paste0(api, "/git/commits/", sha))
tree_sha <- commit_info$tree$sha
stopifnot(length(tree_sha) == 1L, grepl("^[a-f0-9]{40}$", tree_sha))
tree <- get_json(paste0(api, "/git/trees/", tree_sha, "?recursive=1"))
stopifnot(isFALSE(tree$truncated), is.data.frame(tree$tree))
files <- tree$tree[tree$tree$type == "blob", c("path", "size", "sha")]
files$expression_candidate <- grepl("tpm|rsem|vst|expression|counts", files$path,
                                     ignore.case = TRUE)
save_csv(files, "TRACERx_repository_inventory")

# 4. Download exactly two documented metadata files --------------------------
paths <- c("data/meta/TRACERx_s1_1_clinical.txt",
           "data/meta/tx_annotation.tsv")
stopifnot(all(paths %in% files$path))
raw_base <- paste0("https://raw.githubusercontent.com/", repo, "/", sha, "/")
acq <- data.frame(path = paths, url = paste0(raw_base, paths),
                  local_file = file.path(dest, basename(paths)),
                  expected_bytes = files$size[match(paths, files$path)])
stopifnot(all(acq$expected_bytes > 0), all(acq$expected_bytes <= 10e6))
for (i in seq_len(nrow(acq))) {
  f <- acq$local_file[i]
  if (!file.exists(f)) {
    tmp <- tempfile(tmpdir = dest)
    h <- httr::GET(acq$url[i], httr::timeout(120),
                   httr::write_disk(tmp, overwrite = TRUE))
    httr::stop_for_status(h)
    stopifnot(file.info(tmp)$size == acq$expected_bytes[i])
    stopifnot(file.rename(tmp, f))
  }
  stopifnot(file.info(f)$size == acq$expected_bytes[i])
}
acq$md5 <- unname(tools::md5sum(acq$local_file))
acq$commit <- sha
save_csv(acq, "TRACERx_metadata_acquisition")

# 5. Locate source headers without imposing invented column names -------------
read_source <- function(f, fields) {
  lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
  lines <- sub("^\ufeff", "", lines)
  parts <- strsplit(lines, "\t", fixed = TRUE)
  hit <- which(vapply(parts, function(v) all(fields %in% trimws(v)), logical(1)))
  if (length(hit) != 1L) {
    stop("Cannot uniquely locate source header: ", f, ". Review the raw metadata.")
  }
  d <- read.delim(f, skip = hit - 1L, header = TRUE, check.names = FALSE,
    colClasses = "character", quote = "", comment.char = "", fill = TRUE,
    na.strings = c("", "NA"), fileEncoding = "UTF-8")
  names(d) <- make.unique(trimws(sub("^\ufeff", "", names(d))))
  stopifnot(all(fields %in% names(d)))
  d
}
clinical <- read_source(acq$local_file[1], c("Subject", "PFS (months)",
                   "Total follow up (months)", "Outcome", "Overall Stage"))
annotation <- read_source(acq$local_file[2], c("Patient","sample","type_collapsed"))
save_csv(clinical, "TRACERx_clinical_source_table")
save_csv(annotation, "TRACERx_sample_source_table")
nonempty <- function(v) !is.na(v) &
  !tolower(trimws(v)) %in% c("", "-", "unknown", "not reported", "n/a", "na", "not available")
coverage <- function(d, label) data.frame(table = label,
  field = names(d), n_rows = nrow(d), n_documented = vapply(d,
    function(v) sum(nonempty(v)), integer(1)))
fields <- rbind(coverage(clinical, "clinical"), coverage(annotation, "sample"))
save_csv(fields, "TRACERx_field_availability")

# 6. Match primary tumor metadata to patients, retaining every region ---------
c_id <- trimws(clinical$Subject)
s_id <- trimws(annotation$sample)
p_id <- trimws(annotation$Patient)
primary <- !is.na(annotation$type_collapsed) &
           trimws(annotation$type_collapsed) == "PRIMARY"
linked <- nonempty(p_id) & p_id %in% c_id[nonempty(c_id)]
dup_sample <- nonempty(s_id) &
  (duplicated(s_id) | duplicated(s_id, fromLast = TRUE))
links <- data.frame(patient_id = p_id, sample_id = s_id,
  source_tissue = annotation$type_collapsed, primary = primary,
  clinical_link = linked, repeated_sample_identifier = dup_sample,
  selected_for_prediction = FALSE)
save_csv(links, "TRACERx_sample_linkage")
# Multiple regions from the same patient are not independent patients.
# Do not choose a region based on the PFS outcome.
ids <- unique(p_id[primary & linked & nonempty(s_id)])
if (length(ids) == 0L) stop("No exact primary-to-clinical ID links.")
stopifnot(!anyDuplicated(c_id[nonempty(c_id) & c_id %in% ids]))
candidates <- clinical[match(ids, c_id), , drop = FALSE]
n_regions <- vapply(ids, function(j) length(unique(s_id[
  primary & linked & !is.na(p_id) & p_id == j & nonempty(s_id)])), integer(1))

# 7. Characterize original PFS fields, not TCGA-equivalent event labels -------
num <- function(v) suppressWarnings(as.numeric(trimws(v)))
raw_pfs <- trimws(candidates[["PFS (months)"]])
raw_fu <- trimws(candidates[["Total follow up (months)"]])
pfs <- num(raw_pfs)
fu <- num(raw_fu)
positive_pfs <- is.finite(pfs) & pfs > 0
dash_pfs <- !is.na(raw_pfs) & raw_pfs == "-"
positive_fu <- is.finite(fu) & fu > 0
conflict <- positive_pfs & positive_fu & pfs > fu
patient_screen <- data.frame(patient_id = ids,
  n_primary_region_ids = n_regions, source_stage = candidates[["Overall Stage"]],
  source_outcome = candidates[["Outcome"]], source_PFS_months = raw_pfs,
  source_followup_months = raw_fu, positive_PFS_duration = positive_pfs,
  dash_PFS_positive_followup = dash_pfs & positive_fu,
  PFS_exceeds_followup = conflict,
  CDR_equivalent_PFI_verified = FALSE, prediction_time_verified = FALSE,
  inference_authorized = FALSE)
save_csv(patient_screen, "TRACERx_patient_screen")
# The published code treats "-" as non-event and substitutes total follow-up.
# We describe that convention only. Do not substitute dates, convert months to
# diagnosis-based days, or construct external PFI labels here.

# 8. Source-level gates and quantitative decision ------------------------------
gates <- data.frame(
  gate = c("Histology","Patient independence","Primary specimen linkage",
    "Same endpoint","Time origin","Censor/event scope","Predictor availability",
    "Age, sex, stage and grade coding","TPM units and frozen gene coverage",
    "Single-patient prediction rule","External inference"),
  status = c("PUBLISHED_CCRCC_CONTEXT","PENDING","METADATA_LINK_ONLY",
    "NOT_ESTABLISHED","SURGERY_CONTEXT_REQUIRES_RECONCILIATION",
    "AUTHOR_CONVENTION_ONLY","PENDING","PENDING","PENDING","PENDING","BLOCKED"),
  detail = c("Treatment-naive ccRCC study, verify individual eligibility",
    "Confirm no shared participants with TCGA",
    "Exact source IDs; RNA matrix not loaded",
    "Study PFS is not automatically diagnosis-indexed TCGA-CDR PFI",
    "2018 paper describes postoperative progression/relapse; obtain day-level origin",
    "Check all first-event types, death with tumor and event-free censoring",
    "Confirm availability at compatible landmark",
    "Review original clinical headers and definitions",
    "RSEM/hg19 and filtering differ from GDC; do not use VST as TPM",
    "Specify outcome-independent primary region selection or justified aggregation",
    "No validated external PFI labels or compatible feature inputs"))
save_csv(gates, "TRACERx_eligibility_gates")
summary <- data.frame(metric = c("Clinical source rows","Sample source rows",
  "Primary annotation rows","Primary rows with clinical ID linkage",
  "Distinct linked primary patients","Patients with multiple primary region IDs",
  "Rows with duplicated sample identifiers","Positive PFS duration",
  "Dash PFS and positive follow-up","PFS exceeds follow-up",
  "Verified CDR-equivalent PFI outcomes"),
  value = c(nrow(clinical),nrow(annotation),sum(primary),sum(primary & linked),
    length(ids),sum(n_regions > 1L),sum(dup_sample),sum(positive_pfs),
    sum(dash_pfs & positive_fu),sum(conflict),0))
save_csv(summary, "TRACERx_screening_summary")

# 9. Save audit and report ----------------------------------------------------
saveRDS(list(stage = "19", source_commit = sha, shortlist = shortlist,
  acquisition = acq, field_availability = fields, sample_linkage = links,
  patient_screen = patient_screen, gates = gates, summary = summary,
  inference_authorized = FALSE), file.path(ext, "TRACERx_19_metadata_AUDIT_ONLY.rds"))
writeLines(capture.output(sessionInfo()), file.path(results,
  paste0(prefix, "sessionInfo.txt")))
run_status("COMPLETE_METADATA_SCREEN_ONLY")
cat("\n================ SCRIPT 19 COMPLETED ================\n")
print(summary, row.names = FALSE)
cat("\nResults:", results, "\nTRACERx eligibility remains unverified.\n")
