# ==============================================================================
# SCRIPT 18D.1 - EXTERNAL ENDPOINT FEASIBILITY AND PREDICTION-TIME ELIGIBILITY
# Enock Kumi Ackaah | TCGA-KIRC Multimodal Transformer
# Endpoint evidence and source-review package. No model inference or adaptation.
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# 1. Configuration -------------------------------------------------------------
root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(root))
setwd(root)
results <- file.path(root, "results")
ext <- file.path(root, "data", "external_validation", "CPTAC_CCRCC")
review_dir <- file.path(ext, "endpoint_adjudication")
dir.create(review_dir, recursive = TRUE, showWarnings = FALSE)
p <- "TCGA_KIRC_external_CPTAC_"
prefix <- paste0(p, "18D1_")
inputs <- character()
stamp <- format(Sys.time(), tz = "UTC", usetz = TRUE)

read_input <- function(f) {
  if (!file.exists(f)) stop("Missing input: ", f)
  inputs <<- unique(c(inputs, f))
  read.csv(f, check.names = FALSE, na.strings = c("", "NA"))
}
old <- function(s) read_input(file.path(results, paste0(p, s, ".csv")))
save_csv <- function(x, s) write.csv(x, file.path(results, paste0(prefix, s, ".csv")),
                                    row.names = FALSE, na = "")
md5 <- function(f) unname(tools::md5sum(f))
uid <- function(x) !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
run_status <- function(s) save_csv(data.frame(started_UTC = stamp, status = s,
  inference_authorized = FALSE), "run_status")
run_status("INCOMPLETE")

# 2. Verify the previous audit and frozen cohort -------------------------------
status <- old("18C3_run_status")
prior <- old("18C3_input_manifest")
gates <- old("18C3_external_validation_gates")
shift <- old("18C3_attribution_summary")
stopifnot(identical(status$status, "COMPLETE_AUDIT_ONLY"),
          identical(status$inference_authorized, FALSE),
          identical(gates$status[gates$gate == "External inference"], "BLOCKED"),
          identical(num(shift$value[shift$metric == "Verified PFI outcomes"]), 0),
          uid(prior$file), all(file.exists(prior$file)),
          all(md5(prior$file) == prior$md5))

x <- old("18B3_patient_endpoint_reconciliation")
r <- old("18B3_endpoint_review_routes")
a <- old("18A2_preliminary_candidates")
m <- old("18A2_candidate_RNA_manifest")
ids <- as.character(x$case_id)
align <- function(d) {
  stopifnot(uid(d$case_id), setequal(ids, d$case_id))
  d <- d[match(ids, d$case_id), , drop = FALSE]
  stopifnot(identical(as.character(d$patient_id), as.character(x$patient_id)))
  d
}
stopifnot(length(ids) == 132L, uid(ids), uid(x$patient_id))
r <- align(r)
a <- align(a)
m <- align(m)
stopifnot(all(r$PFI_equivalence == "UNADJUDICATED"),
          all(is.na(r$PFI_event)), all(is.na(r$PFI_time_days)),
          all(r$external_inference == "BLOCKED"),
          !anyNA(x$matched_2019), all(x$matched_2023),
          uid(m$selected_file_id), uid(m$sample_id),
          all(a$selected_file_id == m$selected_file_id),
          all(a$selected_sample_id == m$sample_id),
          all(m$exact_link), all(m$primary_tumor))

# 3. Specimen linkage and published protocol scope ------------------------------
exact <- !is.na(x$published_2023_specimen_id) &
  !is.na(m$sample_submitter_id) &
  x$published_2023_specimen_id == m$sample_submitter_id
ini <- x$published_2023_cohort == "INI"
exp <- x$published_2023_cohort == "EXP"
original <- x$matched_2019 & ini
stopifnot(all(ini | exp), all(exact), sum(original) == 55L,
          all(x$matched_2019 == ini))
# Exact identifier linkage is not proof of collection date or independence.

rec_event <- num(x$recurrence_status)
rec_days <- num(x$recurrence_days)
os_event <- num(x$survival_status)
os_days <- num(x$overall_survival_days)
gdc_time <- num(r$gdc_proposed_time_for_REVIEW_ONLY)
gdc_event <- num(r$gdc_proposed_event_for_REVIEW_ONLY)
stopifnot(all(rec_event %in% 0:1), all(os_event %in% 0:1))
os_positive <- is.finite(os_days) & os_days > 0
collection_known <- is.finite(num(a$days_to_collection))
procurement_known <- is.finite(num(a$days_to_sample_procurement))
prior_treatment_known <- !is.na(a$prior_treatment) &
  !tolower(trimws(a$prior_treatment)) %in% c("", "unknown", "not reported", "not available")

audit <- data.frame(
  case_id = ids, patient_id = x$patient_id,
  selected_file_id = m$selected_file_id, selected_sample_id = m$sample_id,
  published_specimen_id = x$published_2023_specimen_id,
  GDC_sample_submitter_id = m$sample_submitter_id,
  exact_specimen_link = exact, cohort = x$published_2023_cohort,
  published_2019_protocol_support = original,
  published_recurrence_status = rec_event, published_recurrence_days = rec_days,
  published_OS_status = os_event, published_OS_days = os_days,
  GDC_review_only_time = gdc_time, GDC_review_only_event = gdc_event,
  GDC_index_date = x$gdc_index_date,
  days_to_collection = num(a$days_to_collection),
  days_to_procurement = num(a$days_to_sample_procurement),
  prior_treatment_raw = a$prior_treatment,
  GDC_vital_status_agreement = x$vital_status_agreement,
  GDC_chronology_flag = x$gdc_chronology_flag,
  predictor_disagreement = r$predictor_disagreement,
  review_route = r$review_route,
  PFI_verified = FALSE, OS_verified = FALSE,
  prediction_time_verified = FALSE, external_inference = "BLOCKED")
save_csv(audit, "patient_feasibility_audit")

# 4. Source evidence and unresolved requirements -------------------------------
# Literature is manually checked against the primary publications.
# The paper's protocol supports the matched initial cohort, not patient-level
# timing, prediction-time availability, or a verified endpoint.
source <- data.frame(
  source_id = c("TCGA_CDR_2018", "CPTAC_2019", "CPTAC_2023"),
  URL = c("https://pmc.ncbi.nlm.nih.gov/articles/PMC6066282/",
          "https://pmc.ncbi.nlm.nih.gov/articles/PMC7331093/",
          "https://pmc.ncbi.nlm.nih.gov/articles/PMC9839644/"),
  location = c("Methods: Definitions and derivation of clinical survival outcome endpoints",
               "STAR Methods: Specimen Acquisition",
               "Results: Overview of study design; Methods: Survival Analysis"),
  supported = c(
    "Diagnosis-indexed PFI includes first progression, recurrence, metastasis, new primary or death with tumor; censor according to CDR rules.",
    "Resection specimens from newly diagnosed, previously untreated ccRCC patients; Fuhrman grade and AJCC edition 7.",
    "Expanded cohort includes original treatment-naive cohort; published survival methods analyze OS."),
  limitation = c(
    "Defines target estimand, not CPTAC outcome equivalence.",
    "Protocol context for 55 matched initial-cohort cases; no individual dates or predictor availability confirmed.",
    "Does not establish equivalent PFI event scope, diagnosis origin, or individual censoring; expansion timing not verified here."))
save_csv(source, "source_evidence_ledger")

requirements <- data.frame(
  requirement = c("PFI time origin", "PFI event definition and first event",
    "Event-free follow-up and censoring", "Conflicting endpoint records",
    "OS origin and censoring", "Baseline specimen timing and prior treatment",
    "Clinical and RNA predictor availability", "Clinical coding and source conflicts",
    "Cohort independence"),
  current_status = c("UNRESOLVED", "UNRESOLVED", "UNRESOLVED", "UNRESOLVED",
    "UNRESOLVED", "PARTIAL_PROTOCOL_SUPPORT", "UNRESOLVED", "UNRESOLVED",
    "IDENTIFIER_SCREEN_ONLY"),
  evidence_needed = c(
    "Diagnosis-based origin and documented day unit for each external record.",
    "Coverage of all CDR event types; verified earliest qualifying event and day.",
    "Last event-free assessment or disease-free death under CDR rules; ascertainment coverage.",
    "Source-specific adjudication of recurrence, vital status and chronology disagreements.",
    "Published OS origin, death definition, last-contact rule and date provenance.",
    "Actual collection day relative to diagnosis and prior-treatment status linked to selected specimen.",
    "Explicit prediction landmark; stage, grade and RNA availability relative to landmark; compatible development estimand.",
    "Staging edition, grading system and reconciliation of demographic/pathology disagreements.",
    "Independent participant provenance beyond identifier non-overlap."))
save_csv(requirements, "remaining_evidence_requirements")

# 5. Quantify feasibility without assigning survival labels --------------------
summary <- data.frame(metric = c(
  "Preliminary candidates", "Published 2023 patient matches",
  "Exact published 2023 specimen matches", "2019 matched protocol context",
  "Initial cohort", "Expanded cohort", "Published recurrence positive",
  "Published recurrence positive with positive day",
  "Published recurrence negative", "Recurrence negative missing time",
  "Published OS positive duration", "Published OS deaths with positive duration",
  "Published OS censored with positive duration", "GDC review-only timed records",
  "GDC review-only timed events", "GDC review-only timed non-events",
  "Actual collection day documented", "Procurement day documented",
  "Individual prior treatment documented", "Clinical predictor disagreements",
  "Vital status disagreements", "GDC chronology flags",
  "Verified PFI outcomes", "Verified OS outcomes",
  "Verified prediction-time eligibility", "Patients excluded"),
  value = c(nrow(audit), sum(x$matched_2023), sum(exact), sum(original),
    sum(ini), sum(exp), sum(rec_event == 1),
    sum(rec_event == 1 & is.finite(rec_days) & rec_days > 0),
    sum(rec_event == 0), sum(rec_event == 0 & is.na(rec_days)),
    sum(os_positive), sum(os_positive & os_event == 1),
    sum(os_positive & os_event == 0), sum(is.finite(gdc_time)),
    sum(is.finite(gdc_time) & gdc_event == 1, na.rm = TRUE),
    sum(is.finite(gdc_time) & gdc_event == 0, na.rm = TRUE),
    sum(collection_known), sum(procurement_known), sum(prior_treatment_known),
    sum(r$predictor_disagreement, na.rm = TRUE),
    sum(x$vital_status_agreement == FALSE, na.rm = TRUE),
    sum(x$gdc_chronology_flag, na.rm = TRUE), 0, 0, 0, 0))
save_csv(summary, "feasibility_summary")

# 6. Prepare editable evidence-review templates; never overwrite manual review -
create_template <- function(d, name, key) {
  f <- file.path(review_dir, name)
  if (file.exists(f)) {
    existing <- read.csv(f, check.names = FALSE, colClasses = "character")
    stopifnot(all(key %in% names(existing)),
              identical(existing[key], d[key]))
    message("Existing review template preserved: ", f)
  } else write.csv(d, f, row.names = FALSE, na = "")
}
source_review <- transform(requirements, reviewer_decision = "UNREVIEWED",
  source_locator = "", evidence_note = "", reviewer = "", review_date = "")
create_template(source_review, "CPTAC_source_level_review_template.csv", "requirement")

patient_review <- data.frame(
  case_id = audit$case_id, patient_id = audit$patient_id,
  sample_id = audit$selected_sample_id, review_route = audit$review_route,
  PFI_origin = "", PFI_scope_verified = "", PFI_time_days = "", PFI_event = "",
  PFI_event_type_or_censor_reason = "", PFI_first_event_or_event_free_verified = "",
  PFI_evidence_reference = "", PFI_conflicts_resolved = "",
  OS_origin = "", OS_time_days = "", OS_event = "", OS_censor_rule_verified = "",
  OS_evidence_reference = "", OS_conflicts_resolved = "",
  actual_collection_day_from_diagnosis = "", prior_treatment_verified = "",
  prediction_landmark = "", clinical_fields_available_at_landmark = "",
  RNA_available_at_landmark = "", timing_evidence_reference = "",
  clinical_coding_evidence_reference = "",
  reviewer = "", review_date = "", review_status = "UNREVIEWED")
create_template(patient_review, "CPTAC_patient_evidence_review_template.csv",
                c("case_id", "patient_id", "sample_id"))

# 7. Prepare a data-steward request (draft only, not sent) ----------------------
packet <- c(
  "Subject: Request for clarification of CPTAC ccRCC survival endpoints",
  "",
  "We are evaluating a frozen TCGA-KIRC progression-free interval model",
  "in CPTAC ccRCC. We have matched 132 cases and their selected RNA specimens",
  "to the 2023 published supplement. We would appreciate clarification of:",
  "",
  "1. Recurrence definition, time origin, time units and event ascertainment.",
  "2. Availability of first progression, recurrence, metastasis, new primary",
  "   tumor, and death with tumor, including relative event dates.",
  "3. Last confirmed event-free assessment and disease/tumor status at death.",
  "4. Meaning of blank recurrence times among patients coded without recurrence.",
  "5. OS time origin, death status definition, and last-contact censoring rule.",
  "6. Diagnosis-relative specimen collection and prior-treatment metadata,",
  "   including whether the original acquisition protocol applies to EXP cases.",
  "7. Stage/grade definitions and availability relative to the intended baseline.",
  "8. Whether there is any known overlap with TCGA-KIRC participants.",
  "",
  "Please advise on an authorized route for deidentified patient-level day",
  "offsets, data dictionaries and source discrepancy adjudication.",
  "No direct patient identifiers or actual calendar dates are requested.",
  "",
  "Enock Kumi Ackaah")
writeLines(packet, file.path(review_dir, "CPTAC_data_steward_query_DRAFT.txt"))

# 8. Record final feasibility decision for the CURRENT evidence ----------------
decision <- data.frame(
  analysis = c("Same-endpoint external PFI validation",
    "External OS association analysis", "Prospective prediction-time claim",
    "Genomic shift and technical compatibility audit"),
  status = c("BLOCKED", "NOT_YET_AUTHORIZED", "NOT_ESTABLISHED",
             "DESCRIPTIVE_COMPLETE"),
  reason = c(
    "No verified diagnosis-indexed CDR-equivalent PFI labels.",
    "OS values available; origin/censor rules and predictor timing require confirmation. Separate exploratory protocol needed.",
    "Collection and predictor availability at the planned landmark not verified.",
    "Completed previously; no patient removal or model adaptation."))
save_csv(decision, "analysis_decision")
gates <- rbind(gates, data.frame(
  gate = c("Published specimen linkage", "Original cohort protocol evidence",
           "Endpoint feasibility decision"),
  status = c("EXACT_ID_LINK_PASS", "PARTIAL_CONTEXT_ONLY", "PFI_BLOCKED"),
  detail = c("132 of 132 exact sample submitter-ID matches",
             "55 initial-cohort matches; individual timing not verified",
             "No verified PFI or OS outcomes released; external inference prohibited")))
stopifnot(identical(gates$status[gates$gate == "External inference"], "BLOCKED"))
save_csv(gates, "external_validation_gates")

# 9. Save diagnostic figure, provenance and audit-only RDS -----------------------
pdf(file.path(results, paste0(prefix, "endpoint_feasibility.pdf")), width = 11, height = 7)
par(mar = c(5, 13, 4, 2))
barplot(rev(c(nrow(audit), sum(exact), sum(original), sum(os_positive),
              sum(is.finite(gdc_time)), 0, 0)),
  names.arg = rev(c("Candidates", "Exact specimen matches",
    "2019 protocol context", "Positive published OS time",
    "GDC review-only time", "Verified PFI", "Verified prediction timing")),
  horiz = TRUE, las = 1, xlim = c(0, 140), col = "steelblue",
  main = "CPTAC endpoint and predictor feasibility",
  xlab = "Number of patients (evidence availability, not eligibility)")
dev.off()

save_csv(data.frame(file = inputs, md5 = md5(inputs)), "input_manifest")
saveRDS(list(stage = "18D1", inference_authorized = FALSE,
  audit = audit, sources = source, requirements = requirements,
  summary = summary, gates = gates, decision = decision),
  file.path(ext, "CPTAC_18D1_endpoint_feasibility_AUDIT_ONLY.rds"))
writeLines(capture.output(sessionInfo()), file.path(results, paste0(prefix, "sessionInfo.txt")))
run_status("COMPLETE_AUDIT_ONLY")

cat("\n================ SCRIPT 18D.1 COMPLETED ================\n")
print(summary, row.names = FALSE)
print(decision, row.names = FALSE)
cat("\nResults:", results, "\nReview package:", review_dir,
    "\nExternal PFI inference remains BLOCKED.\n")
