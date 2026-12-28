# 09A.2 — TCGA-KIRC exact-sample temporal metadata verification
# Run from the project directory in RStudio. No cohort or fold is modified.
# Dependencies: httr, jsonlite (install once if missing).
# Sources:
# https://docs.gdc.cancer.gov/API/Users_Guide/Search_and_Retrieval/
# https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/
# https://pmc.ncbi.nlm.nih.gov/articles/PMC6066282/

options(stringsAsFactors = FALSE, timeout = 180)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
audit_dir <- file.path(project_root, "data", "prediction_time_audit")
results_dir <- file.path(project_root, "results")
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
missing_packages <- c("httr", "jsonlite")[!vapply(
  c("httr", "jsonlite"), requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing or incompatible package. Run scripts/tools/install_dependencies.R first.")
}
stopifnot(requireNamespace("httr", quietly = TRUE),
          requireNamespace("jsonlite", quietly = TRUE))

# 1. Load and validate the frozen cohort.
prior_path <- file.path(audit_dir, "TCGA_KIRC_patient_temporal_audit_529.rds")
map_path <- file.path(project_root, "data", "analysis",
                     "TCGA_KIRC_sample_map_modeling_529.csv")
outcome_path <- file.path(project_root, "data", "analysis",
                         "TCGA_KIRC_survival_modeling_529.rds")
required <- c("patient_id", "selected_rna_sample", "PFI_time_days", "PFI_event")
if (file.exists(prior_path)) {
  cohort <- as.data.frame(readRDS(prior_path))
} else if (file.exists(map_path) && file.exists(outcome_path)) {
  map <- read.csv(map_path, check.names = FALSE)
  outcomes <- as.data.frame(readRDS(outcome_path))
  stopifnot(all(c("patient_id", "selected_rna_sample") %in% names(map)),
            all(c("patient_id", "PFI_time_days", "PFI_event") %in% names(outcomes)),
            !anyDuplicated(map$patient_id), !anyDuplicated(outcomes$patient_id))
  cohort <- merge(map[, c("patient_id", "selected_rna_sample")],
                  outcomes[, c("patient_id", "PFI_time_days", "PFI_event")],
                  by = "patient_id", all = TRUE, sort = FALSE)
} else {
  stop("Frozen cohort not found. Set the working directory to the project root.")
}
stopifnot(all(required %in% names(cohort)))
cohort$patient_id <- toupper(trimws(as.character(cohort$patient_id)))
cohort$selected_rna_sample <- toupper(trimws(as.character(cohort$selected_rna_sample)))
cohort$PFI_time_days <- suppressWarnings(as.numeric(as.character(cohort$PFI_time_days)))
cohort$PFI_event <- suppressWarnings(as.integer(as.character(cohort$PFI_event)))
stopifnot(nrow(cohort) == 529L,
          !anyNA(cohort[, required]),
          !anyDuplicated(cohort$patient_id),
          !anyDuplicated(cohort$selected_rna_sample),
          all(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", cohort$patient_id)),
          all(is.finite(cohort$PFI_time_days) & cohort$PFI_time_days > 0),
          all(cohort$PFI_event %in% c(0L, 1L)),
          sum(cohort$PFI_event) == 159L)

# GDC sample records generally retain the vial suffix (e.g. TCGA-XX-XXXX-01A).
# Preserve the vial in the parent barcode. No cross-vial or case-only substitution.
sample_key <- function(x) {
  x <- toupper(trimws(as.character(x)))
  ok <- !is.na(x) & grepl(
    "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]($|-)", x)
  out <- rep(NA_character_, length(x))
  out[ok] <- substr(x[ok], 1L, 16L)
  out
}
cohort$selected_sample_key <- sample_key(cohort$selected_rna_sample)
stopifnot(!anyNA(cohort$selected_sample_key),
          !anyDuplicated(cohort$selected_sample_key),
          all(substr(cohort$selected_sample_key, 1, 12) == cohort$patient_id),
          all(substr(cohort$selected_sample_key, 14, 15) == "01"))
cat("Frozen cohort:", nrow(cohort), "patients;",
    sum(cohort$PFI_event), "PFI events.\n")

# 2. Retrieve the official GDC sample/case schemas. Preserve the definitions
#    verbatim as an audit record. Schema retrieval failure is recorded, not hidden.
scalar <- function(x) {
  if (is.null(x) || length(x) != 1L || is.list(x)) return(NA_character_)
  as.character(x)
}
day_number <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  y[!is.finite(y)] <- NA_real_
  y
}
get_json <- function(url, body = NULL) {
  if (is.null(body)) {
    response <- httr::RETRY("GET", url, httr::timeout(180), times = 4,
                            terminate_on = c(400, 401, 403, 404))
  } else {
    response <- httr::RETRY("POST", url, body = body, encode = "json",
                            httr::timeout(180), times = 4,
                            terminate_on = c(400, 401, 403, 404))
  }
  httr::stop_for_status(response)
  txt <- httr::content(response, as = "text", encoding = "UTF-8")
  list(text = txt, data = jsonlite::fromJSON(txt, simplifyVector = FALSE))
}
schema_base <- "https://api.gdc.cancer.gov/v0/submission/_dictionary/"
schema_specs <- list(sample = c("days_to_collection", "days_to_sample_procurement",
                                "sample_type", "submitter_id"),
                     case = "index_date",
                     diagnosis = "days_to_diagnosis")
definitions <- do.call(rbind, lapply(names(schema_specs), function(entity) {
  response <- tryCatch(get_json(paste0(schema_base, entity)),
                       error = function(e) {
                         message("Schema retrieval failed for ", entity, ": ",
                                 conditionMessage(e))
                         NULL
                       })
  if (!is.null(response))
    writeLines(response$text, file.path(audit_dir, paste0("GDC_schema_", entity, ".json")),
               useBytes = TRUE)
  schema <- if (is.null(response)) list() else response$data
  props <- schema$properties
  do.call(rbind, lapply(schema_specs[[entity]], function(field) {
    desc <- scalar(props[[field]]$description)
    data.frame(entity = entity, field = field, definition = desc,
               status = ifelse(is.na(desc), "not_retrieved", "retrieved"),
               source = paste0(schema_base, entity))
  }))
}))
write.csv(definitions, file.path(results_dir, "TCGA_KIRC_GDC_temporal_field_definitions.csv"),
          row.names = FALSE, na = "")
print(definitions[, c("entity", "field", "status")], row.names = FALSE)

# 3. Query direct GDC biospecimen records (all samples for TCGA-KIRC cases).
# Do not infer a sample's collection date from a clinical diagnosis record.
endpoint <- "https://api.gdc.cancer.gov/cases"
fields <- c("case_id", "submitter_id", "index_date",
            "samples.sample_id", "samples.submitter_id", "samples.sample_type",
            "samples.days_to_collection", "samples.days_to_sample_procurement")
payload <- list(filters = list(op = "in",
                               content = list(field = "project.project_id",
                                              value = list("TCGA-KIRC"))),
                fields = paste(fields, collapse = ","), format = "JSON",
                size = 1000L, from = 0L)
writeLines(jsonlite::toJSON(payload, auto_unbox = TRUE, pretty = TRUE),
           file.path(audit_dir, "GDC_TCGA_KIRC_sample_query.json"))
cat("\nDownloading direct GDC case/sample metadata...\n")
response <- get_json(endpoint, payload)
writeLines(response$text, file.path(audit_dir, "GDC_TCGA_KIRC_case_samples_raw.json"),
           useBytes = TRUE)
hits <- response$data$data$hits
total <- as.integer(response$data$data$pagination$total)
if (length(total) != 1L || is.na(total) || length(hits) != total || total == 0L) {
  stop("API result is empty or incomplete. Do not proceed using partial metadata.")
}
writeLines(c(paste("Retrieved UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
             paste("Endpoint:", endpoint), paste("Cases:", total),
             paste("Frozen cohort:", nrow(cohort))),
           file.path(audit_dir, "GDC_TCGA_KIRC_query_provenance.txt"))
case_ids <- vapply(hits, function(h) scalar(h$submitter_id), character(1))
stopifnot(!anyNA(case_ids), !anyDuplicated(case_ids))
cases <- data.frame(patient_id = toupper(case_ids),
                    gdc_case_id = vapply(hits, function(h) scalar(h$case_id), character(1)),
                    gdc_index_date = vapply(hits, function(h) scalar(h$index_date), character(1)))
cat("GDC cases returned:", total, "\n")

# Flatten only the direct parent case -> sample relationship.
rows <- lapply(hits, function(h) {
  if (is.null(h$samples) || !length(h$samples)) return(NULL)
  do.call(rbind, lapply(h$samples, function(s) {
    data.frame(patient_id = toupper(scalar(h$submitter_id)),
               gdc_sample_id = scalar(s$sample_id),
               gdc_sample_submitter_id = toupper(scalar(s$submitter_id)),
               gdc_sample_type = scalar(s$sample_type),
               gdc_days_to_collection = day_number(scalar(s$days_to_collection)),
               gdc_days_to_sample_procurement = day_number(scalar(s$days_to_sample_procurement)))
  }))
})
samples <- do.call(rbind, rows)
if (is.null(samples) || !nrow(samples)) stop("No GDC sample records returned.")
write.csv(samples, file.path(audit_dir, "GDC_TCGA_KIRC_all_direct_samples.csv"),
          row.names = FALSE, na = "")
cat("Nested sample records returned:", nrow(samples), "\n")

# 4. Match exactly one direct sample record for the previously chosen RNA sample.
audit <- cohort[, c(required, "selected_sample_key")]
j <- match(audit$patient_id, cases$patient_id)
audit$gdc_case_id <- cases$gdc_case_id[j]
audit$gdc_index_date <- cases$gdc_index_date[j]
audit$match_status <- "case_not_found"
audit$n_exact_sample_matches <- 0L
audit$gdc_sample_id <- NA_character_
audit$gdc_sample_submitter_id <- NA_character_
audit$gdc_sample_type <- NA_character_
audit$gdc_days_to_collection <- NA_real_
audit$gdc_days_to_sample_procurement <- NA_real_
for (i in seq_len(nrow(audit))) {
  if (is.na(j[i])) next
  ix <- which(samples$patient_id == audit$patient_id[i] &
                samples$gdc_sample_submitter_id == audit$selected_sample_key[i])
  audit$n_exact_sample_matches[i] <- length(ix)
  if (!length(ix)) {
    audit$match_status[i] <- "selected_sample_not_found"
  } else if (length(ix) != 1L) {
    audit$match_status[i] <- "ambiguous_exact_sample"
  } else if (is.na(samples$gdc_sample_id[ix]) ||
             is.na(samples$gdc_sample_type[ix]) ||
             tolower(trimws(samples$gdc_sample_type[ix])) != "primary tumor") {
    audit$match_status[i] <- "sample_identity_or_type_unverified"
  } else {
    audit$match_status[i] <- "exact_primary_tumor"
    cols <- c("gdc_sample_id", "gdc_sample_submitter_id", "gdc_sample_type",
              "gdc_days_to_collection", "gdc_days_to_sample_procurement")
    for (nm in cols) audit[[nm]][i] <- samples[[nm]][ix]
  }
}
stopifnot(identical(audit$patient_id, cohort$patient_id), nrow(audit) == 529L)
exact <- audit$match_status == "exact_primary_tumor"
stopifnot(!anyDuplicated(audit$gdc_sample_id[exact]))

# 5. Compare direct timing metadata with the diagnosis-based PFI endpoint.
# Primary timing evidence: days_to_sample_procurement, whose documented
# TCGA meaning is the interval from initial diagnosis to procurement.
# Collection is retained separately: do not assume its sign convention or
# equality to procurement. Do not use case index_date or subsequent diagnoses
# as substitute collection times. Unknown is not zero.
p <- audit$gdc_days_to_sample_procurement
cday <- audit$gdc_days_to_collection
t <- audit$PFI_time_days
proc_known <- exact & !is.na(p)
collect_known <- exact & !is.na(cday)
audit$procurement_status <- "sample_unverified"
audit$procurement_status[exact] <- "procurement_time_missing"
audit$procurement_status[proc_known & p <= 0] <- "recorded_on_or_before_diagnosis"
audit$procurement_status[proc_known & p > 0 & p < t] <- "recorded_after_diagnosis_before_PFI_end"
audit$procurement_status[proc_known & p >= t] <- "recorded_at_or_after_PFI_end"
audit$procurement_to_PFI_end_days <- ifelse(proc_known, t - p, NA_real_)
# Review flags only; not treated as proven same-origin conflicts.
audit$collection_numeric_ge_PFI_candidate <- ifelse(collect_known, cday >= t, NA)
audit$collection_procurement_difference <- ifelse(
  proc_known & collect_known, cday - p, NA_real_)
audit$procurement_index_date_review <- ifelse(
  is.na(audit$gdc_index_date), "index_date_not_reported",
  ifelse(grepl("diagnos", audit$gdc_index_date, ignore.case = TRUE),
         "diagnosis_index_reported", "review_other_index_date"))

# Compare prior colData timing if it is present, without replacing the direct fields.
prior_cols <- intersect(c("rna__days_to_collection", "rna__days_to_sample_procurement",
                          "rna__days_to_diagnosis", "clinical__days_to_diagnosis"),
                        names(cohort))
for (nm in prior_cols) {
  audit[[paste0("previous_", nm)]] <- day_number(as.character(cohort[[nm]]))
}
if ("previous_rna__days_to_collection" %in% names(audit)) {
  audit$previous_vs_direct_collection_equal <- ifelse(
    !is.na(audit$previous_rna__days_to_collection) & collect_known,
    audit$previous_rna__days_to_collection == cday, NA)
}
# Assay processing/report availability and clinical stage/grade availability
# are NOT established by this audit.
audit$assay_availability_verified <- FALSE
audit$clinical_predictor_availability_verified <- FALSE

# 6. Save reproducible outputs and review summaries. No exclusions.
saveRDS(audit, file.path(audit_dir, "TCGA_KIRC_verified_sample_temporal_audit_529.rds"))
write.csv(audit, file.path(results_dir, "TCGA_KIRC_verified_sample_temporal_audit_529.csv"),
          row.names = FALSE, na = "")
group_summary <- function(x, field) {
  lev <- sort(unique(as.character(x)))
  do.call(rbind, lapply(lev, function(k) {
    mask <- !is.na(x) & x == k
    data.frame(field = field, category = k, patients = sum(mask),
               PFI_events = sum(audit$PFI_event[mask]),
               censored = sum(mask) - sum(audit$PFI_event[mask]),
               percent_cohort = round(100 * sum(mask) / nrow(audit), 2))
  }))
}
summary_tbl <- rbind(group_summary(audit$match_status, "sample_match"),
                     group_summary(audit$procurement_status, "procurement_status"),
                     group_summary(audit$procurement_index_date_review, "case_index_date"))
write.csv(summary_tbl, file.path(results_dir, "TCGA_KIRC_temporal_verification_summary.csv"),
          row.names = FALSE)
availability <- do.call(rbind, lapply(c("gdc_days_to_collection",
                                        "gdc_days_to_sample_procurement"), function(nm) {
  v <- audit[[nm]]
  known <- !is.na(v)
  data.frame(field = nm, available = sum(known), missing_or_unmatched = sum(!known),
             percent_available = round(100 * mean(known), 2),
             minimum = if (any(known)) min(v[known]) else NA_real_,
             median = if (any(known)) median(v[known]) else NA_real_,
             maximum = if (any(known)) max(v[known]) else NA_real_,
             negative = sum(v < 0, na.rm = TRUE),
             zero = sum(v == 0, na.rm = TRUE),
             positive = sum(v > 0, na.rm = TRUE))
}))
write.csv(availability, file.path(results_dir, "TCGA_KIRC_direct_temporal_availability.csv"),
          row.names = FALSE, na = "")
review <- !exact | (proc_known & p >= t) |
  (!is.na(audit$collection_numeric_ge_PFI_candidate) &
     audit$collection_numeric_ge_PFI_candidate)
review_tbl <- audit[review, , drop = FALSE]
write.csv(review_tbl, file.path(results_dir, "TCGA_KIRC_direct_temporal_review_cases.csv"),
          row.names = FALSE, na = "")

capture.output(sessionInfo(), file = file.path(results_dir, "sessionInfo_temporal_verification.txt"))
cat("\n===== DIRECT METADATA VERIFICATION =====\n")
print(summary_tbl, row.names = FALSE)
cat("\n===== TIMING AVAILABILITY =====\n")
print(availability, row.names = FALSE)
cat("\nRecorded procurement at/after PFI end:",
    sum(proc_known & p >= t), "\n")
cat("Collection numeric candidates (review only):",
    sum(audit$collection_numeric_ge_PFI_candidate, na.rm = TRUE), "\n")
cat("Patients with specimen procurement before/on diagnosis:",
    sum(proc_known & p <= 0), "\n")
cat("Review rows:", nrow(review_tbl), "\n")
cat("All", nrow(audit), "patients retained; no CV partitions or predictors changed.\n")
cat("Do not treat this audit as clinical prediction-time clearance.\n")
cat("Results directory:", normalizePath(results_dir, winslash = "/"), "\n")
