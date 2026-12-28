# ==============================================================================
# SCRIPT 18B.3 - PUBLISHED CPTAC SURVIVAL DATA INTEGRATION AND RECONCILIATION
# Enock Kumi Ackaah | TCGA-KIRC Multimodal Transformer
# CPTAC 2019: doi:10.1016/j.cell.2019.10.007
# CPTAC 2023: doi:10.1016/j.ccell.2022.12.001
# TCGA-CDR: doi:10.1016/j.cell.2018.02.052
# AUDIT ONLY: no final PFI labels, no predictor changes, no model inference.
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# 1. Configuration -------------------------------------------------------------
root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(root))
setwd(root)
results <- file.path(root, "results")
ext <- file.path(root, "data", "external_validation", "CPTAC_CCRCC")
src <- file.path(ext, "endpoint_sources")
p <- "TCGA_KIRC_external_CPTAC_"
prefix <- paste0(p, "18B3_")
if (!requireNamespace("readxl", quietly = TRUE))
  stop("Missing or incompatible package. Run scripts/tools/install_dependencies.R first.")
stopifnot(requireNamespace("readxl", quietly = TRUE))

f19 <- file.path(src, "2019", "1-s2.0-S0092867419311237-mmc1.xlsx")
f23 <- file.path(src, "2023", "NIHMS1857141-supplement-2.xlsx")
path <- function(stage, name) file.path(results, paste0(p, stage, "_", name, ".csv"))
read_csv <- function(f) {
  if (!file.exists(f)) stop("Missing file: ", f)
  read.csv(f, colClasses = "character", check.names = FALSE, na.strings = c("", "NA"))
}
save_csv <- function(x, name) write.csv(x, file.path(results, paste0(prefix, name, ".csv")),
                                       row.names = FALSE, na = "")
num <- function(x) suppressWarnings(as.numeric(x))
norm <- function(x) tolower(trimws(as.character(x)))
yes <- function(x) norm(x) %in% c("yes", "true")
no <- function(x) norm(x) %in% c("no", "false")
pos <- function(x) is.finite(x) & x > 0
unique_id <- function(x) !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
same <- function(x, y) ifelse(!is.na(x) & !is.na(y), x == y, NA)
is_true <- function(x) !is.na(x) & x
ntrue <- function(x) sum(x %in% TRUE)
require_fields <- function(x, cols) {
  if (!all(cols %in% names(x)))
    stop("Missing columns: ", paste(setdiff(cols, names(x)), collapse = ", "))
}

# 2. Verify frozen input provenance ---------------------------------------------
m <- read_csv(path("18B2", "input_manifest"))
frozen <- file.path(results, basename(m$file))
stopifnot(all(file.exists(frozen)),
          all(unname(tools::md5sum(frozen)) == m$md5),
          file.exists(f19), file.exists(f23))
input_files <- unique(c(frozen, path("18B2", "input_manifest"),
  path("18A2", "preliminary_candidates"), path("18B1", "patient_endpoint_adjudication"),
  path("18B1", "endpoint_record_evidence"), path("18B1", "supported_event_dates"),
  path("18B2", "patient_review_priority"), path("18B2", "external_validation_gates"),
  f19, f23))
save_csv(data.frame(file = input_files, md5 = unname(tools::md5sum(input_files))),
         "input_manifest")
cand <- read_csv(path("18A2", "preliminary_candidates"))
a <- read_csv(path("18B1", "patient_endpoint_adjudication"))
e <- read_csv(path("18B1", "endpoint_record_evidence"))
dates <- read_csv(path("18B1", "supported_event_dates"))
prior <- read_csv(path("18B2", "patient_review_priority"))
gates <- read_csv(path("18B2", "external_validation_gates"))
stopifnot(nrow(cand) == 132L, nrow(a) == 132L, nrow(e) == 809L, nrow(dates) == 32L,
  unique_id(cand$case_id), unique_id(cand$patient_id), unique_id(a$case_id),
  unique_id(e$record_id), unique_id(prior$case_id),
  setequal(cand$case_id, a$case_id), setequal(cand$case_id, prior$case_id),
  all(is.na(a$PFI_event)), all(is.na(a$PFI_time_days)))
a <- a[match(cand$case_id, a$case_id), , drop = FALSE]
prior <- prior[match(cand$case_id, prior$case_id), , drop = FALSE]
stopifnot(all(a$patient_id == cand$patient_id), all(prior$patient_id == cand$patient_id),
  setequal(e$case_id, cand$case_id),
  all(e$patient_id == cand$patient_id[match(e$case_id, cand$case_id)]))
j <- match(dates$record_id, e$record_id)
stopifnot(!anyNA(j), all(dates$case_id == e$case_id[j]),
  all(dates$patient_id == e$patient_id[j]), all(pos(num(dates$event_days))))

# 3. Import original tables (physical Excel rows retained) ----------------------
# Explicit ranges reflect the inspected workbooks: 110 and 213 patient rows.
s19 <- "ccrcc_clinical_characteristics"
s23 <- "Meta_table"
stopifnot(s19 %in% readxl::excel_sheets(f19), s23 %in% readxl::excel_sheets(f23))
b19 <- as.data.frame(readxl::read_excel(f19, sheet = s19, range = "A1:P111",
                                        col_types = "text", .name_repair = "minimal"))
b23 <- as.data.frame(readxl::read_excel(f23, sheet = s23, range = "A3:CC216",
                                        col_types = "text", .name_repair = "minimal"))
require_fields(b19, c("Case_ID", "Gender", "Age", "Histologic_Type",
                      "Grade", "Tumor_Stage_Pathological"))
require_fields(b23, c("CASE_ID", "Specimen_ID", "Cohort_label", "Histologic_Type",
  "Tumor_grade", "Tumor_stage", "Recurrence status (1, yes; 0, no)",
  "Survival status (1, dead; 0, alive)", "Recurrence-free survival, days",
  "Overall survival, days"))
b19$Case_ID <- trimws(b19$Case_ID)
b23$CASE_ID <- trimws(b23$CASE_ID)
stopifnot(nrow(b19) == 110L, nrow(b23) == 213L,
          unique_id(b19$Case_ID), unique_id(b23$CASE_ID))
b19$excel_row <- seq_len(nrow(b19)) + 1L
b23$excel_row <- seq_len(nrow(b23)) + 3L
i19 <- match(cand$patient_id, b19$Case_ID)
i23 <- match(cand$patient_id, b23$CASE_ID)
stopifnot(sum(!is.na(i19)) == 55L, !anyNA(i23))
q19 <- b19[i19, , drop = FALSE]
q23 <- b23[i23, , drop = FALSE]
stopifnot(all(q23$CASE_ID == cand$patient_id))

# Retain source workbook, sheet, row and exact field values; do not use additional omics.
pub <- data.frame(
  case_id = cand$case_id, patient_id = cand$patient_id,
  source_2019_file = basename(f19), source_2019_sheet = s19,
  source_2019_row = q19$excel_row, matched_2019 = !is.na(i19),
  source_2023_file = basename(f23), source_2023_sheet = s23,
  source_2023_row = q23$excel_row, matched_2023 = !is.na(i23),
  published_2019_age_raw = q19$Age, published_2019_sex = q19$Gender,
  published_2019_histology = q19$Histologic_Type,
  published_2019_stage = q19$Tumor_Stage_Pathological, published_2019_grade = q19$Grade,
  published_2023_specimen_id = q23$Specimen_ID, published_2023_cohort = q23$Cohort_label,
  published_2023_histology = q23$Histologic_Type,
  published_2023_stage = q23$Tumor_stage, published_2023_grade = q23$Tumor_grade,
  recurrence_status_raw = q23[["Recurrence status (1, yes; 0, no)"]],
  recurrence_days_raw = q23[["Recurrence-free survival, days"]],
  survival_status_raw = q23[["Survival status (1, dead; 0, alive)"]],
  overall_survival_days_raw = q23[["Overall survival, days"]])
pub$recurrence_status <- num(pub$recurrence_status_raw)
pub$recurrence_days <- num(pub$recurrence_days_raw)
pub$survival_status <- num(pub$survival_status_raw)
pub$overall_survival_days <- num(pub$overall_survival_days_raw)
stopifnot(all(pub$recurrence_status %in% c(0, 1)), all(pub$survival_status %in% c(0, 1)))
save_csv(pub, "published_patient_metadata")
coverage <- data.frame(study = c("2019", "2023"), study_patients = c(nrow(b19), nrow(b23)),
  matched = c(sum(pub$matched_2019), sum(pub$matched_2023)), denominator = nrow(cand))
coverage$percent <- 100 * coverage$matched / coverage$denominator
save_csv(coverage, "published_cohort_coverage")

# 4. Published endpoint availability and internal chronology -------------------
# A recurrence-free patient with missing RFS time is not an evaluable censored
# RFS record. OS duration is not assumed to be an RFS censoring time.
rs <- pub$recurrence_status
rt <- pub$recurrence_days
vs <- pub$survival_status
ot <- pub$overall_survival_days
rec_positive_time <- rs == 1 & pos(rt)
rec_zero_time <- rs == 1 & !is.na(rt) & rt == 0
rec_missing_time <- rs == 1 & is.na(rt)
rec_negative_time <- rs == 1 & !is.na(rt) & rt < 0
no_rec_missing_time <- rs == 0 & is.na(rt)
rec_time_when_negative_flag <- rs == 0 & !is.na(rt)
os_positive_time <- pos(ot)
pub_chrono <- is_true(rt > ot) | is_true(rt < 0) | is_true(ot < 0)
endpoint_availability <- data.frame(metric = c(
  "Matched patients", "Published recurrence yes", "Published recurrence no",
  "Recurrence yes with positive time", "Recurrence yes with zero time",
  "Recurrence yes with missing time", "Recurrence yes with negative time",
  "Recurrence no with missing RFS time", "Recurrence no with RFS time",
  "Published deceased", "Published alive", "Published positive OS time",
  "Published missing OS time", "Published zero OS time", "Published chronology conflict"),
  n = c(nrow(pub), sum(rs == 1), sum(rs == 0), sum(rec_positive_time),
        sum(rec_zero_time), sum(rec_missing_time), sum(rec_negative_time),
        sum(no_rec_missing_time), sum(rec_time_when_negative_flag),
        sum(vs == 1), sum(vs == 0), sum(os_positive_time), sum(is.na(ot)),
        sum(is_true(ot == 0)), sum(pub_chrono)))
save_csv(endpoint_availability, "published_endpoint_availability")

# 5. Compare GDC diagnosis-indexed dates and published dates --------------------
# The published time origin has NOT been established. Compare offsets as
# hypotheses only: published_day = GDC_day - procurement_day (if same event and
# procurement-indexed origin). Do not shift or replace any source time.
ge <- num(a$earliest_supported_event_days)
gc <- num(a$latest_positive_contact_days)
gd <- num(a$days_to_death)
proc <- num(a$sample_procurement_days)
coll <- num(a$collection_days)
gdc_dead <- norm(a$vital_status) %in% "dead"
gdc_alive <- norm(a$vital_status) %in% "alive"
gdc_rec_yes <- yes(a$progression_yes)
gdc_rec_no <- yes(a$progression_no)
gdc_pd <- vapply(cand$case_id, function(id)
  any(yes(e$PD_response[e$case_id == id])), logical(1))
event_shared <- rs == 1 & pos(ge) & !is.na(rt)
event_pair_positive <- event_shared & pos(rt)
event_delta <- ifelse(event_shared, rt - ge, NA_real_)
event_exact <- same(ifelse(event_shared, rt, NA_real_), ge)
event_proc_delta <- ifelse(event_shared & is.finite(proc), rt - (ge - proc), NA_real_)
event_proc_match <- same(event_proc_delta, rep(0, nrow(a)))
vital_agree <- ifelse(gdc_dead | gdc_alive, (vs == 1) == gdc_dead, NA)
# For alive patients compare OS duration with latest documented GDC contact as a
# descriptive cross-reference, not an assertion that followup cutoffs are identical.
os_ref <- ifelse(gdc_dead, gd, ifelse(gdc_alive, gc, NA_real_))
os_delta <- ot - os_ref
os_proc_delta <- ot - (os_ref - proc)
rec_relation <- ifelse(rs == 1 & pos(ge), "POSITIVE_WITH_GDC_DATED_EVIDENCE",
  ifelse(rs == 1, "PUBLISHED_POSITIVE_NO_GDC_SUPPORTED_DATE",
  ifelse(gdc_rec_yes | gdc_pd | pos(ge), "PUBLISHED_NEGATIVE_GDC_EVENT_EVIDENCE",
  ifelse(gdc_rec_no, "PUBLISHED_NEGATIVE_GDC_NEGATIVE_INDICATOR",
         "PUBLISHED_NEGATIVE_GDC_NO_EXPLICIT_NEGATIVE"))))
# Exact record ID evidence retained; negative and zero GDC times remain visible.
out <- data.frame(pub, gdc_index_date = a$index_date,
  gdc_progression_yes = gdc_rec_yes, gdc_progression_no = gdc_rec_no,
  gdc_PD_observation = gdc_pd,
  gdc_earliest_PD_observation_days = num(a$earliest_PD_observation_days),
  gdc_supported_event_days = ge,
  gdc_event_record_ids = a$supported_event_record_ids,
  gdc_latest_contact_days = gc, gdc_vital_status = a$vital_status,
  gdc_death_days = gd, gdc_last_disease_status = a$last_diagnosis_disease_status,
  gdc_last_disease_status_days = num(a$days_to_last_known_disease_status),
  gdc_procurement_days = proc, gdc_collection_days = coll,
  gdc_chronology_flag = yes(a$chronology_flag), recurrence_relation = rec_relation,
  event_date_difference_days = event_delta, event_exact_day_match = event_exact,
  event_difference_under_procurement_hypothesis = event_proc_delta,
  event_procurement_hypothesis_match = event_proc_match,
  vital_status_agreement = vital_agree, published_os_minus_gdc_reference = os_delta,
  os_difference_under_procurement_hypothesis = os_proc_delta,
  published_internal_chronology_conflict = pub_chrono,
  gdc_evidence_group = a$evidence_group)
save_csv(out, "patient_endpoint_reconciliation")
save_csv(out[event_shared, , drop = FALSE], "recurrence_time_comparison")
save_csv(out[!is.na(vital_agree) & !vital_agree, , drop = FALSE], "vital_status_disagreements")
save_csv(out[is_true(!event_exact) | rec_zero_time | rec_missing_time |
             rec_negative_time | pub_chrono, , drop = FALSE], "event_time_review")

# 6. Baseline predictor concordance (no predictor changes) ----------------------
# Published age is integer or top-coded; preserve raw age, compare numeric age
# approximately using a one-year tolerance only. This does not establish timing.
age_year <- num(cand$age_at_diagnosis_days) / 365.25
age19 <- num(pub$published_2019_age_raw)
clinical <- data.frame(case_id = cand$case_id, patient_id = cand$patient_id,
  matched_2019 = pub$matched_2019, published_2019_row = pub$source_2019_row,
  published_2023_row = pub$source_2023_row,
  gdc_stage = cand$pathologic_stage_raw, gdc_grade = cand$tumor_grade_raw,
  gdc_sex_at_birth = cand$sex_at_birth, gdc_age_years = age_year,
  age_2019_raw = pub$published_2019_age_raw, age_2019_numeric = age19,
  age_2019_minus_gdc_years = age19 - age_year,
  age_2019_within_one_year = ifelse(is.finite(age19) & is.finite(age_year),
                                      abs(age19 - age_year) <= 1 + 1e-8, NA),
  sex_2019 = pub$published_2019_sex, stage_2019 = pub$published_2019_stage,
  grade_2019 = pub$published_2019_grade, stage_2023 = pub$published_2023_stage,
  grade_2023 = pub$published_2023_grade,
  histology_2019 = pub$published_2019_histology,
  histology_2023 = pub$published_2023_histology,
  sex_2019_agrees = same(norm(cand$sex_at_birth), norm(pub$published_2019_sex)),
  stage_2019_agrees = same(norm(cand$pathologic_stage_raw), norm(pub$published_2019_stage)),
  grade_2019_agrees = same(norm(cand$tumor_grade_raw), norm(pub$published_2019_grade)),
  stage_2023_agrees = same(norm(cand$pathologic_stage_raw), norm(pub$published_2023_stage)),
  grade_2023_agrees = same(norm(cand$tumor_grade_raw), norm(pub$published_2023_grade)))
clinical$any_stage_grade_sex_disagreement <-
  is_true(!clinical$sex_2019_agrees) | is_true(!clinical$stage_2019_agrees) |
  is_true(!clinical$grade_2019_agrees) | is_true(!clinical$stage_2023_agrees) |
  is_true(!clinical$grade_2023_agrees)
save_csv(clinical, "clinical_predictor_concordance")
save_csv(clinical[clinical$any_stage_grade_sex_disagreement, , drop = FALSE],
         "clinical_predictor_disagreements")
ccols <- c("age_2019_within_one_year", "sex_2019_agrees", "stage_2019_agrees",
  "grade_2019_agrees", "stage_2023_agrees", "grade_2023_agrees")
clinical_summary <- do.call(rbind, lapply(ccols, function(v)
  data.frame(field = v, comparable = sum(!is.na(clinical[[v]])),
    agree = ntrue(clinical[[v]]), disagree = ntrue(!clinical[[v]]))))
save_csv(clinical_summary, "clinical_concordance_summary")

# 7. Construct actionable review routes (not finished PFI cohort) ---------------
# Keep evidence for all 132. GDC values below are candidate review values, not
# model-ready endpoints. Do not exclude based on agreement to report a score.
g <- a$evidence_group
route <- rep("ADDITIONAL_ENDPOINT_EVIDENCE", nrow(a))
route[g == "Follow-up with negative indicator (censoring unverified)" & rs == 0] <-
  "VERIFY_EVENT_FREE_FOLLOWUP_AND_CENSOR_ORIGIN"
route[g == "Same-day death and tumor-free evidence" & rs == 0] <-
  "VERIFY_TUMOR_FREE_DEATH_AND_NO_PRIOR_EVENT"
route[g == "Same-day death and tumor status evidence" & rs == 0] <-
  "VERIFY_DEATH_WITH_TUMOR_AND_NO_EARLIER_EVENT"
route[rs == 1 & !pos(ge)] <- "RECOVER_GDC_FIRST_EVENT_DATE"
route[rs == 1 & pos(ge)] <- "RECONCILE_DATED_EVENT"
route[event_pair_positive & is_true(event_exact)] <- "MATCHED_EVENT_DATE_VERIFY_ORIGIN_AND_TYPE"
route[event_pair_positive & !is_true(event_exact) & is_true(event_proc_match)] <-
  "PROCUREMENT_OFFSET_PLAUSIBLE_VERIFY_ORIGIN"
route[rs == 0 & (gdc_rec_yes | gdc_pd | pos(ge))] <- "RECONCILE_RECURRENCE_STATUS"
route[rec_zero_time | rec_negative_time | rec_missing_time] <- "REVIEW_PUBLISHED_EVENT_TIME"
route[is_true(!vital_agree)] <- "RECONCILE_VITAL_STATUS"
route[yes(a$chronology_flag) | pub_chrono] <- "RESOLVE_CHRONOLOGY"
# GDC proposed times are intentionally separate from verified PFI fields.
event_route <- g == "Dated recurrence/progression evidence"
death_tumor <- g == "Same-day death and tumor status evidence"
death_free <- g == "Same-day death and tumor-free evidence"
contact_route <- g == "Follow-up with negative indicator (censoring unverified)"
tentative_time <- ifelse(event_route, ge,
  ifelse(death_tumor | death_free, gd, ifelse(contact_route, gc, NA_real_)))
tentative_event <- ifelse(event_route | death_tumor, 1L,
  ifelse(death_free | contact_route, 0L, NA_integer_))
# These proposals reflect Script 18B.1 evidence categories and are NOT evidence
# of endpoint equivalence, event completeness, or prediction-time availability.
review <- data.frame(case_id = cand$case_id, patient_id = cand$patient_id,
  review_route = route, source_2023_row = pub$source_2023_row,
  published_recurrence = rs, published_recurrence_days = rt,
  published_os_status = vs, published_os_days = ot,
  gdc_event_days = ge, gdc_contact_days = gc, gdc_death_days = gd,
  gdc_proposed_time_for_REVIEW_ONLY = tentative_time,
  gdc_proposed_event_for_REVIEW_ONLY = tentative_event,
  event_date_difference_days = event_delta, event_procurement_hypothesis_match = event_proc_match,
  predictor_disagreement = clinical$any_stage_grade_sex_disagreement,
  PFI_equivalence = "UNADJUDICATED", PFI_time_days = NA_real_, PFI_event = NA_integer_,
  external_inference = "BLOCKED")
save_csv(review, "endpoint_review_routes")
routes <- as.data.frame(table(route), stringsAsFactors = FALSE)
names(routes) <- c("route", "n")
save_csv(routes, "review_route_summary")
stopifnot(nrow(review) == 132L, unique_id(review$patient_id),
  all(is.na(review$PFI_event)), all(is.na(review$PFI_time_days)))

# 8. Summary and alternative endpoint feasibility (audit only) -----------------
summary <- data.frame(metric = c("Frozen patients", "2019 exact matches", "2023 exact matches",
  "Published recurrence yes", "Published recurrence no", "Positive published recurrence time",
  "Zero published recurrence time", "Negative recurrence status with missing RFS time",
  "GDC and published recurrence date pairs including zero", "Exact date matches",
  "Nonexact date pairs", "Procurement hypothesis exact matches including raw exact",
  "Nonzero differences explained numerically by procurement hypothesis (positive dates only)",
  "Vital status disagreements", "Positive published OS durations",
  "GDC 18B1 proposed review-time records", "Stage/grade/sex discrepancies",
  "Verified PFI outcomes"),
  n = c(nrow(a), sum(pub$matched_2019), sum(pub$matched_2023), sum(rs == 1), sum(rs == 0),
  sum(rec_positive_time), sum(rec_zero_time), sum(no_rec_missing_time),
  sum(event_shared), ntrue(event_exact), ntrue(!event_exact), ntrue(event_proc_match),
  sum(event_pair_positive & is_true(!event_exact) & is_true(event_proc_match)),
  ntrue(!vital_agree), sum(os_positive_time),
  sum(pos(tentative_time) & tentative_event %in% c(0, 1)),
  sum(clinical$any_stage_grade_sex_disagreement), NA_integer_))
save_csv(summary, "reconciliation_summary")
feasibility <- data.frame(endpoint = c("TCGA-CDR PFI", "Published recurrence-free survival",
                                       "Published overall survival"),
  observed_positive_times = c(NA_integer_, sum(pos(rt)), sum(pos(ot))),
  positive_time_with_event = c(NA_integer_, sum(rs == 1 & pos(rt)), sum(vs == 1 & pos(ot))),
  positive_time_with_non_event = c(NA_integer_, sum(rs == 0 & pos(rt)), sum(vs == 0 & pos(ot))),
  status = c("NOT_ADJUDICATED", "INCOMPLETE_CENSORING_AND_UNVERIFIED_ORIGIN",
             "DISTINCT_ENDPOINT_ORIGIN_AND_CENSORING_UNVERIFIED"))
save_csv(feasibility, "endpoint_feasibility")
# A separate OS feasibility table is NOT a PFI-labelled dataset, nor is it used
# to substitute censoring times. No survival model or Kaplan-Meier curve here.

# 9. Diagnostic plots ----------------------------------------------------------
pdf(file.path(results, paste0(prefix, "reconciliation_diagnostics.pdf")), width = 10, height = 7)
par(mar = c(5, 5, 4, 2))
if (sum(event_shared)) {
  plot(ge[event_shared], rt[event_shared], pch = 19, col = "#327E85",
       xlab = "GDC supported event days", ylab = "Published recurrence days",
       main = "Recurrence timing: raw reported days")
  abline(0, 1, lty = 2, col = "#555555")
} else { plot.new(); title("No comparable recurrence dates") }
x <- event_delta[is.finite(event_delta)]
if (length(x)) { hist(x, breaks = "Sturges", col = "#789AB5", border = "white",
  xlab = "Published minus GDC days", main = "Recurrence time discrepancies")
} else { plot.new(); title("No recurrence time differences") }
par(mar = c(5, 19, 4, 2))
barplot(rev(routes$n), names.arg = rev(routes$route), horiz = TRUE, las = 1,
  cex.names = 0.65, col = "#327E85", xlab = "Patients", main = "Source review routes")
dev.off()

# 10. Preserve validation gates and reproducibility ----------------------------
gates$status[gates$gate == "PFI equivalence and censoring"] <- "PENDING"
gates$detail[gates$gate == "PFI equivalence and censoring"] <-
  "Published recurrence metadata recovered; time origin, event scope and censoring unresolved"
gates$status[gates$gate == "External inference"] <- "BLOCKED"
gates$detail[gates$gate == "External inference"] <- "No PFI outcome released; other gates pending"
gates$status[gates$gate == "Published clinical supplement screen"] <- "EXACT_PATIENT_MATCHES_FOUND"
gates$detail[gates$gate == "Published clinical supplement screen"] <- "2023: 132/132; 2019: 55/132"
gates <- rbind(gates, data.frame(gate = "Published endpoint reconciliation", status = "AUDIT_COMPLETE",
  detail = "Source discrepancies preserved; no date shifts or predictor changes applied"))
save_csv(gates, "external_validation_gates")
saveRDS(list(config = list(stage = "18B3", intended_endpoint = "Diagnosis-indexed TCGA-CDR PFI",
  published_origin = "UNVERIFIED", workbook_md5 = unname(tools::md5sum(c(f19, f23)))),
  candidate = cand, source2019 = b19, source2023 = b23, published = pub,
  original_evidence = a, reconciliation = out, clinical = clinical, review = review,
  summary = summary, feasibility = feasibility, gates = gates),
  file.path(ext, "CPTAC_18B3_published_endpoint_reconciliation.rds"))
writeLines(capture.output(sessionInfo()), file.path(results, paste0(prefix, "sessionInfo.txt")))
cat("\n=============== SCRIPT 18B.3 COMPLETED (AUDIT ONLY) ===============\n")
print(summary, row.names = FALSE)
print(clinical_summary, row.names = FALSE)
print(feasibility, row.names = FALSE)
cat("\nResults:", results, "\nRDS:", ext, "\nExternal inference remains BLOCKED.\n")
