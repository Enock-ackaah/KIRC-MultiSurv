# ==============================================================================
# SCRIPT 18B.1 - CPTAC SURVIVAL ENDPOINT EVIDENCE AND CLINICAL ADJUDICATION
# TCGA-KIRC multimodal transformer | External validation, audit only
# Author: Enock Kumi Ackaah
# Reference: Liu et al. (2018), Cell, doi:10.1016/j.cell.2018.02.052
# https://pmc.ncbi.nlm.nih.gov/articles/PMC6066282/
# GDC clinical field definitions:
# https://docs.gdc.cancer.gov/Data_Submission_Portal/Users_Guide/Data_Submission_Walkthrough/
# No verified PFI is derived here; no model fit, inference or outcome-based screening.
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# 1. Project directory and output configuration --------------------------------

project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(project_root))
setwd(project_root)

results_dir <- file.path(project_root, "results")
external_dir <- file.path(project_root, "data", "external_validation", "CPTAC_CCRCC")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(external_dir, recursive = TRUE, showWarnings = FALSE)

old_prefix <- "TCGA_KIRC_external_CPTAC_"
p18a2 <- paste0(old_prefix, "18A2_")
prefix <- paste0(old_prefix, "18B1_")

path <- function(name, pre = old_prefix)
  file.path(results_dir, paste0(pre, name, ".csv"))
read_input <- function(name, pre = old_prefix) {
  f <- path(name, pre)
  if (!file.exists(f)) stop("Missing input: ", f)
  read.csv(f, check.names = FALSE, na.strings = c("", "NA"),
           colClasses = "character")
}
save_csv <- function(x, name)
  write.csv(x, path(name, prefix), row.names = FALSE, na = "")
norm <- function(x) tolower(trimws(as.character(x)))
num <- function(x) suppressWarnings(as.numeric(x))
yes <- function(x) norm(x) %in% c("yes", "true")
no <- function(x) norm(x) %in% c("no", "false")
positive <- function(x) is.finite(x) & x > 0
min_pos <- function(x) if (any(positive(x))) min(x[positive(x)]) else NA_real_
max_pos <- function(x) if (any(positive(x))) max(x[positive(x)]) else NA_real_
collapse <- function(x) paste(unique(x[!is.na(x) & nzchar(x)]), collapse = "; ")
flag <- function(x) ifelse(is.na(x), FALSE, x)
require_columns <- function(x, cols) {
  if (!all(cols %in% names(x)))
    stop("Missing required fields: ", paste(setdiff(cols, names(x)), collapse = ", "))
}
unique_id <- function(x) !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)

# 2. Freeze inputs and confirm Script 18A.2 provenance --------------------------

old_manifest <- read_input("input_manifest", p18a2)
require_columns(old_manifest, c("file", "md5"))
frozen_files <- file.path(results_dir, basename(old_manifest$file))
if (any(!file.exists(frozen_files))) stop("A frozen Script 18A input is missing.")
stopifnot(unique_id(basename(old_manifest$file)),
          all(unname(tools::md5sum(frozen_files)) == old_manifest$md5))

cases <- read_input("case_inventory")
dx <- read_input("diagnosis_records")
fu <- read_input("followup_records")
tx <- read_input("treatment_records")
elig <- read_input("patient_eligibility_revised", p18a2)
cand <- read_input("preliminary_candidates", p18a2)
rna <- read_input("candidate_RNA_manifest", p18a2)
histology <- read_input("histology_verification", p18a2)
old_gates <- read_input("external_validation_gates", p18a2)

input_paths <- unique(c(frozen_files, path("treatment_records"),
  path("input_manifest", p18a2), path("patient_eligibility_revised", p18a2),
  path("preliminary_candidates", p18a2), path("candidate_RNA_manifest", p18a2),
  path("histology_verification", p18a2), path("external_validation_gates", p18a2)))
save_csv(data.frame(file = input_paths,
                    md5 = unname(tools::md5sum(input_paths))), "input_manifest")

stopifnot(nrow(cases) == 261L, nrow(cand) == 132L,
          unique_id(cases$case_id), unique_id(cases$patient_id),
          unique_id(elig$case_id), unique_id(cand$case_id),
          unique_id(cand$patient_id), unique_id(rna$case_id),
          unique_id(rna$selected_file_id), unique_id(histology$case_id),
          unique_id(dx$diagnosis_id), unique_id(fu$follow_up_id),
          unique_id(tx$treatment_id),
          setequal(cases$case_id, elig$case_id),
          setequal(cand$case_id, elig$case_id[yes(elig$preliminary_metadata_candidate)]),
          setequal(cand$case_id, rna$case_id),
          all(cand$case_id %in% histology$case_id[yes(histology$ccRCC_confirmed)]),
          all(yes(cand$ccRCC_confirmed)),
          all(yes(cand$all_four_clinical_fields)),
          all(yes(cand$single_primary_file)),
          all(no(cand$possible_TCGA_ID_overlap)))

for (tab in list(elig, cand, rna, histology, dx, fu, tx)) {
  i <- match(tab$case_id, cases$case_id)
  stopifnot(!anyNA(i), all(tab$patient_id == cases$patient_id[i]))
}
rna <- rna[match(cand$case_id, rna$case_id), , drop = FALSE]
stopifnot(all(rna$selected_file_id == cand$selected_file_id),
          all(rna$sample_id == cand$selected_sample_id),
          all(yes(rna$exact_link)), all(yes(rna$primary_tumor)))
cases <- cases[match(cand$case_id, cases$case_id), , drop = FALSE]
dx <- dx[dx$case_id %in% cand$case_id, , drop = FALSE]
fu <- fu[fu$case_id %in% cand$case_id, , drop = FALSE]
tx <- tx[tx$case_id %in% cand$case_id, , drop = FALSE]
stopifnot(nrow(dx) == nrow(cand), unique_id(dx$case_id))
dx <- dx[match(cand$case_id, dx$case_id), , drop = FALSE]
stopifnot(all(tx$parent_diagnosis_id %in% dx$diagnosis_id),
          all(tx$case_id == dx$case_id[match(tx$parent_diagnosis_id, dx$diagnosis_id)]))

cat("Frozen preliminary candidate patients:", nrow(cand), "\n")
cat("Diagnosis records:", nrow(dx), "\nFollow-up records:", nrow(fu),
    "\nTreatment records:", nrow(tx), "\n")

# 3. Preserve case-level clinical records and field availability ----------------

save_csv(cases, "candidate_case_records")
save_csv(dx, "candidate_diagnosis_records")
save_csv(fu, "candidate_followup_records")
save_csv(tx, "candidate_treatment_records")

tables <- list(case = cases, diagnosis = dx, followup = fu, treatment = tx)
availability <- do.call(rbind, lapply(names(tables), function(src) {
  t <- tables[[src]]
  do.call(rbind, lapply(setdiff(names(t), c("case_id", "patient_id")), function(k) {
    v <- t[[k]]
    known <- !is.na(v) & !norm(v) %in% c("", "unknown", "not reported",
                                           "not available", "unknown tumor status")
    data.frame(source = src, field = k, n_records = nrow(t),
      n_nonmissing_records = sum(known),
      n_patients_with_value = length(unique(t$case_id[known])))
  }))
}))
save_csv(availability, "clinical_field_availability")

# 4. Standardize endpoint evidence, retaining record provenance -----------------
# A positive recurrence/progression flag on the SAME record supports the date.
# A disease response is an observation, NOT an exact event onset date.

as_evidence <- function(t, source) {
  get <- function(k) if (k %in% names(t)) t[[k]] else rep(NA_character_, nrow(t))
  data.frame(case_id = t$case_id, patient_id = t$patient_id,
    source = rep(source, nrow(t)),
    record_id = get(if (source == "diagnosis") "diagnosis_id" else "follow_up_id"),
    progression_raw = get("progression_or_recurrence"),
    event_type_raw = get("progression_or_recurrence_type"),
    recurrence_days = num(get("days_to_recurrence")),
    progression_days = num(get("days_to_progression")),
    contact_days = num(get(if (source == "diagnosis") "days_to_last_follow_up" else "days_to_follow_up")),
    disease_status_days = num(get("days_to_last_known_disease_status")),
    disease_status_raw = get("last_known_disease_status"),
    disease_response_raw = get("disease_response"),
    separate_disease_status_raw = get("disease_status"),
    recurrence_evidence_raw = get("evidence_of_recurrence_type"),
    record_vital_status = get("vital_status"),
    record_death_days = num(get("days_to_death")))
}
ev <- rbind(as_evidence(dx, "diagnosis"), as_evidence(fu, "followup"))
ev$progression_yes <- yes(ev$progression_raw)
ev$progression_no <- no(ev$progression_raw)
ev$PD_response <- norm(ev$disease_response_raw) %in%
  c("pd-progressive disease", "progressive disease")
ev$recurrence_time_supported <- ev$progression_yes & positive(ev$recurrence_days)
ev$progression_time_supported <- ev$progression_yes & positive(ev$progression_days)
ev$has_supported_event_time <- ev$recurrence_time_supported | ev$progression_time_supported
ev$event_date_without_yes <- (positive(ev$recurrence_days) |
  positive(ev$progression_days)) & !ev$progression_yes
ev$yes_without_time <- ev$progression_yes & !ev$has_supported_event_time
ev$negative_or_zero_event_time <- flag(ev$recurrence_days <= 0) |
  flag(ev$progression_days <= 0)
ev$negative_contact_time <- flag(ev$contact_days < 0) |
  flag(ev$disease_status_days < 0)
ev$event_after_record_contact <- ev$has_supported_event_time &
  ((ev$recurrence_time_supported & flag(ev$recurrence_days > ev$contact_days)) |
   (ev$progression_time_supported & flag(ev$progression_days > ev$contact_days)))
save_csv(ev, "endpoint_record_evidence")

# Explicitly retain date field, source and record ID for every supported date.
dates <- rbind(
  data.frame(ev[ev$recurrence_time_supported, c("case_id", "patient_id", "source", "record_id")],
    date_field = rep("days_to_recurrence", sum(ev$recurrence_time_supported)),
    event_days = ev$recurrence_days[ev$recurrence_time_supported]),
  data.frame(ev[ev$progression_time_supported, c("case_id", "patient_id", "source", "record_id")],
    date_field = rep("days_to_progression", sum(ev$progression_time_supported)),
    event_days = ev$progression_days[ev$progression_time_supported]))
dates <- dates[order(dates$patient_id, dates$event_days, dates$source), , drop = FALSE]
save_csv(dates, "supported_event_dates")

# 5. Patient-level evidence reconciliation --------------------------------------
# All 132 candidates enter this audit, including patients with absent outcomes.
# No event status is assumed from missing information.

audit <- do.call(rbind, lapply(seq_len(nrow(cand)), function(i) {
  id <- cand$case_id[i]
  e <- ev[ev$case_id == id, , drop = FALSE]
  a <- dates[dates$case_id == id, , drop = FALSE]
  d <- dx[i, , drop = FALSE]
  z <- cases[i, , drop = FALSE]
  k <- tx[tx$case_id == id, , drop = FALSE]

  first_event <- min_pos(a$event_days)
  contacts <- c(e$contact_days, e$disease_status_days)
  last_contact <- max_pos(contacts)
  death <- num(z$days_to_death)
  dead <- norm(z$vital_status) %in% "dead"
  alive <- norm(z$vital_status) %in% "alive"
  diagnosis_origin <- norm(z$index_date) %in% "diagnosis"
  pd_day <- min_pos(e$contact_days[e$PD_response])
  last_dx_status <- norm(d$last_known_disease_status)
  status_day <- num(d$days_to_last_known_disease_status)
  status_at_death <- dead && positive(death) && isTRUE(status_day == death)
  tumor_at_death_evidence <- status_at_death && last_dx_status %in% "with tumor"
  tumor_free_at_death_evidence <- status_at_death && last_dx_status %in% "tumor free"

  both_flags <- any(e$progression_yes) && any(e$progression_no)
  no_flags <- !any(e$progression_yes | e$progression_no)
  death_conflict <- (dead && !positive(death)) ||
    (alive && is.finite(death)) || (!dead && !alive) ||
    any(positive(e$record_death_days) &
          (is.na(death) | e$record_death_days != death), na.rm = TRUE) ||
    any(!is.na(e$record_vital_status) &
          norm(e$record_vital_status) %in% c("alive", "dead") &
          norm(e$record_vital_status) != norm(z$vital_status), na.rm = TRUE)
  event_after_death <- dead && positive(death) &&
    any(a$event_days > death)
  contact_after_death <- dead && positive(death) &&
    any(positive(contacts) & contacts > death)
  contact_missing <- !positive(last_contact)
  pd_earlier <- positive(pd_day) && (!positive(first_event) || pd_day < first_event)
  sample_day <- num(cand$days_to_sample_procurement[i])
  collection_day <- num(cand$days_to_collection[i])
  tx_start <- num(k$days_to_treatment_start)
  prior_treatment_unknown <- !norm(cand$prior_treatment[i]) %in% c("yes", "no")
  documented_prior_tx <- yes(cand$prior_treatment[i]) ||
    any(is.finite(tx_start) & tx_start < 0)
  sample_after_origin <- flag(sample_day > 0) || flag(collection_day > 0)
  chronology_flag <- !diagnosis_origin || death_conflict || event_after_death ||
    contact_after_death || any(e$negative_or_zero_event_time) ||
    any(e$event_after_record_contact)

  reasons <- c(
    if (!diagnosis_origin) "Diagnosis origin not confirmed",
    if (death_conflict) "Vital status or death timing inconsistent",
    if (event_after_death) "Event date after recorded death",
    if (contact_after_death) "Contact after recorded death",
    if (any(e$negative_or_zero_event_time)) "Nonpositive event time",
    if (any(e$event_after_record_contact)) "Event after same-record contact",
    if (any(e$negative_contact_time)) "Negative contact time requires source review",
    if (both_flags) "Positive and negative progression records require longitudinal review",
    if (no_flags) "No explicit progression indicator",
    if (any(e$yes_without_time)) "Positive event flag lacking same-record date",
    if (any(e$event_date_without_yes)) "Event date lacking same-record positive flag",
    if (length(unique(a$event_days)) > 1L) "Multiple distinct event dates",
    if (pd_earlier) "Progressive disease observation before exact supported date or no date",
    if (contact_missing) "No positive follow-up/contact time",
    if (dead && !tumor_at_death_evidence && !tumor_free_at_death_evidence)
      "Tumor status at death not documented at death date",
    if (sample_after_origin) "Sample procurement or collection after diagnosis origin",
    if (!is.finite(collection_day)) "Collection date unavailable",
    if (prior_treatment_unknown) "Prior treatment status unavailable",
    if (documented_prior_tx) "Possible prediagnosis treatment"
  )
  # Descriptive evidence groups only, NOT confirmed PFI events/censoring.
  group <- if (chronology_flag) "Chronology review"
    else if (positive(first_event)) "Dated recurrence/progression evidence"
    else if (any(e$progression_yes | e$PD_response | e$event_date_without_yes))
      "Event evidence without supported exact date"
    else if (tumor_at_death_evidence) "Same-day death and tumor status evidence"
    else if (tumor_free_at_death_evidence) "Same-day death and tumor-free evidence"
    else if (dead) "Death with unresolved tumor status"
    else if (alive && positive(last_contact) && any(e$progression_no))
      "Follow-up with negative indicator (censoring unverified)"
    else "Insufficient endpoint evidence"

  data.frame(case_id = id, patient_id = cand$patient_id[i],
    index_date = z$index_date, diagnosis_origin_label = diagnosis_origin,
    n_followup_records = sum(e$source == "followup"),
    n_treatment_records = nrow(k),
    progression_yes = any(e$progression_yes), progression_no = any(e$progression_no),
    both_progression_flags = both_flags, neither_progression_flag = no_flags,
    positive_flag_without_date = any(e$yes_without_time),
    date_without_positive_flag = any(e$event_date_without_yes),
    n_supported_event_records = length(unique(a$record_id)),
    n_distinct_supported_event_days = length(unique(a$event_days)),
    earliest_supported_event_days = first_event,
    supported_event_record_ids = collapse(a$record_id),
    earliest_PD_observation_days = pd_day, PD_observation_before_event = pd_earlier,
    latest_positive_contact_days = last_contact,
    negative_contact_observed = any(e$negative_contact_time),
    vital_status = z$vital_status, days_to_death = death,
    last_diagnosis_disease_status = d$last_known_disease_status,
    days_to_last_known_disease_status = status_day,
    same_day_tumor_at_death_evidence = tumor_at_death_evidence,
    same_day_tumor_free_at_death_evidence = tumor_free_at_death_evidence,
    death_timing_conflict = death_conflict, event_after_death = event_after_death,
    contact_after_death = contact_after_death,
    nonpositive_event_day = any(e$negative_or_zero_event_time),
    event_after_record_contact = any(e$event_after_record_contact),
    chronology_flag = chronology_flag,
    sample_procurement_days = sample_day, collection_days = collection_day,
    sample_after_origin = sample_after_origin,
    prior_treatment_raw = cand$prior_treatment[i],
    prior_treatment_unknown = prior_treatment_unknown,
    possible_prediagnosis_treatment = documented_prior_tx,
    evidence_group = group, review_reasons = collapse(reasons),
    PFI_time_days = NA_real_, PFI_event = NA_integer_,
    PFI_equivalence = "UNADJUDICATED", external_inference = "BLOCKED")
}))
stopifnot(nrow(audit) == nrow(cand), unique_id(audit$case_id),
          setequal(audit$case_id, cand$case_id),
          all(is.na(audit$PFI_time_days)), all(is.na(audit$PFI_event)))
save_csv(audit, "patient_endpoint_adjudication")

# 6. Reconcile the coarse Script 18A.2 flags with source records ----------------

reconcile <- data.frame(patient_id = cand$patient_id,
  old_progression_yes = yes(cand$any_progression_yes),
  source_progression_yes = audit$progression_yes,
  old_progression_no = yes(cand$any_progression_no),
  source_progression_no = audit$progression_no,
  old_positive_event_timing = yes(cand$any_positive_event_timing),
  source_any_positive_event_timing = vapply(cand$case_id, function(id) {
    e <- ev[ev$case_id == id, , drop = FALSE]
    any(positive(e$recurrence_days) | positive(e$progression_days))
  }, logical(1)),
  old_positive_followup_timing = yes(cand$any_positive_followup_timing),
  source_positive_contact_timing = positive(audit$latest_positive_contact_days))
reconcile$flag_discrepancy <- with(reconcile,
  old_progression_yes != source_progression_yes |
  old_progression_no != source_progression_no |
  old_positive_event_timing != source_any_positive_event_timing |
  old_positive_followup_timing != source_positive_contact_timing)
save_csv(reconcile, "18A2_reconciliation")

# 7. Source-based adjudication worksheet (never overwrite reviewer work) --------

review <- audit[, c("case_id", "patient_id", "evidence_group", "review_reasons",
  "earliest_supported_event_days", "supported_event_record_ids",
  "latest_positive_contact_days", "vital_status", "days_to_death",
  "last_diagnosis_disease_status", "days_to_last_known_disease_status")]
review$reviewer <- ""
review$source_reference <- ""
review$diagnosis_time_origin_verified <- ""
review$event_type_verified <- ""
review$first_event_or_censor_time_verified <- ""
review$death_tumor_status_verified <- ""
review$no_earlier_event_verified <- ""
review$ascertainment_and_censoring_verified <- ""
review$PFI_equivalence_decision <- "PENDING"
review$adjudicated_time_days <- NA_real_
review$adjudicated_event <- NA_integer_
review$review_notes <- ""
save_csv(review, "adjudication_review_template")
working_review <- file.path(external_dir, "CPTAC_18B1_manual_adjudication_working.csv")
if (!file.exists(working_review)) write.csv(review, working_review, row.names = FALSE, na = "")

# 8. Cohort and temporal summaries ---------------------------------------------

summary <- data.frame(
  metric = c("Preliminary candidate patients", "Unique diagnosis records",
    "Followup records", "Treatment records", "Diagnosis index label",
    "Any positive progression flag", "Both positive and negative flags",
    "Neither progression flag", "Any same-record supported event date",
    "Any positive flag without same-record date", "Any unpaired event date",
    "Multiple supported event days", "PD earlier than event or no exact date",
    "Positive recorded clinical contact", "No positive clinical contact",
    "Deceased", "Death timing conflict", "Event after death", "Contact after death",
    "Any negative contact", "Any chronology flag", "Unknown prior treatment",
    "Unknown collection day", "Procurement/collection after origin",
    "18A2 flag disagreements", "Verified PFI patients (not adjudicated)"),
  n = c(nrow(audit), nrow(dx), nrow(fu), nrow(tx),
    sum(audit$diagnosis_origin_label), sum(audit$progression_yes),
    sum(audit$both_progression_flags), sum(audit$neither_progression_flag),
    sum(positive(audit$earliest_supported_event_days)),
    sum(audit$positive_flag_without_date), sum(audit$date_without_positive_flag),
    sum(audit$n_distinct_supported_event_days > 1), sum(audit$PD_observation_before_event),
    sum(positive(audit$latest_positive_contact_days)),
    sum(!positive(audit$latest_positive_contact_days)),
    sum(norm(audit$vital_status) %in% "dead"), sum(audit$death_timing_conflict),
    sum(audit$event_after_death), sum(audit$contact_after_death),
    sum(audit$negative_contact_observed), sum(audit$chronology_flag),
    sum(audit$prior_treatment_unknown), sum(!is.finite(audit$collection_days)),
    sum(audit$sample_after_origin), sum(reconcile$flag_discrepancy), NA_integer_))
save_csv(summary, "endpoint_summary")

groups <- as.data.frame(table(audit$evidence_group), stringsAsFactors = FALSE)
names(groups) <- c("evidence_group", "n")
groups$percent <- 100 * groups$n / nrow(audit)
save_csv(groups, "endpoint_evidence_groups")
stopifnot(sum(groups$n) == nrow(audit))

# 9. Diagnostic graphics (not survival estimates) -------------------------------

pdf(file.path(results_dir, paste0(prefix, "endpoint_evidence.pdf")), width = 11, height = 7)
op <- par(mar = c(5, 24, 4, 2))
barplot(rev(groups$n), names.arg = rev(groups$evidence_group), horiz = TRUE,
        las = 1, cex.names = 0.75, col = "#327E85", border = NA,
        xlab = "Patients", main = "CPTAC: preliminary endpoint evidence groups")
par(op)
x <- audit$earliest_supported_event_days[positive(audit$earliest_supported_event_days)]
y <- audit$latest_positive_contact_days[positive(audit$latest_positive_contact_days)]
par(mfrow = c(1, 2), mar = c(5, 4, 4, 1))
if (length(x)) { hist(x, breaks = "Sturges", col = "#327E85", border = "white",
     main = "Earliest supported event dates", xlab = "Days (as recorded)")
} else { plot.new(); title("No supported event dates") }
if (length(y)) { hist(y, breaks = "Sturges", col = "#789AB5", border = "white",
     main = "Latest documented contact", xlab = "Days (as recorded)")
} else { plot.new(); title("No positive contact dates") }
dev.off()

# 10. Update validation gates without clearing pending requirements -------------

gates <- old_gates
gates$detail <- ""
set_gate <- function(name, status, detail) {
  i <- match(name, gates$gate)
  if (is.na(i)) stop("Unexpected gate name: ", name)
  gates$status[i] <<- status
  gates$detail[i] <<- detail
}
set_gate("PFI equivalence and censoring", "PENDING",
         "Record-level evidence assembled; manual and source-based endpoint adjudication required")
set_gate("Predictor timing", "PENDING", "Procurement timing audited; collection and prior treatment unresolved")
set_gate("External inference", "BLOCKED", "No PFI labels released")
gates <- rbind(gates, data.frame(gate = "Endpoint evidence audit",
  status = if (any(reconcile$flag_discrepancy)) "REVIEW_REQUIRED" else "EVIDENCE_ASSEMBLED",
  detail = "All 132 frozen candidates retained; no outcome assigned"))
save_csv(gates, "external_validation_gates")

# 11. Save complete reproducibility object and session information ---------------

saveRDS(list(config = list(stage = "18B1", intended_endpoint = "Diagnosis-indexed TCGA-CDR PFI",
    endpoint_status = "UNADJUDICATED", input_manifest = input_paths,
    input_md5 = unname(tools::md5sum(input_paths)),
    reference = "https://pmc.ncbi.nlm.nih.gov/articles/PMC6066282/"),
    candidates = cand, cases = cases, diagnoses = dx, followups = fu, treatments = tx,
    evidence = ev, supported_dates = dates, patient_audit = audit,
    review_template = review, reconciliation = reconcile, summary = summary,
    evidence_groups = groups, gates = gates),
    file.path(external_dir, "CPTAC_18B1_endpoint_evidence.rds"))
writeLines(capture.output(sessionInfo()), file.path(results_dir, paste0(prefix, "sessionInfo.txt")))

# 12. Display results ----------------------------------------------------------

cat("\n============== SCRIPT 18B.1 COMPLETED ==============\n")
print(summary, row.names = FALSE)
cat("\nEndpoint evidence groups:\n")
print(groups, row.names = FALSE)
cat("\nResults directory:", results_dir,
    "\nManual adjudication worksheet:", working_review,
    "\nRDS directory:", external_dir,
    "\nIMPORTANT: PFI remains unadjudicated. External inference is BLOCKED.\n")
