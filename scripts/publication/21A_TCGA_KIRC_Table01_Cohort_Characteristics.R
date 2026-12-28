# ==============================================================================
# SCRIPT 21A: MANUSCRIPT TABLE 1 -- PATIENT CHARACTERISTICS
# TCGA-KIRC | Retrospective diagnosis-indexed progression-free interval (PFI)
# Read-only cohort description. No refitting, imputation, or data modification.
# ==============================================================================

# 1. Project configuration -----------------------------------------------------
options(stringsAsFactors = FALSE)
default_root <- getwd()
root <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = default_root)
if (!dir.exists(root)) {
  if (dir.exists(file.path(getwd(), "data", "analysis"))) {
    root <- getwd()
  } else {
    stop("Set TCGA_KIRC_PROJECT_ROOT or open the RStudio project directory.")
  }
}
root <- normalizePath(root, winslash = "/", mustWork = TRUE)
analysis_dir <- file.path(root, "data", "analysis")
results_dir <- file.path(root, "results")

clinical_path <- file.path(analysis_dir, "TCGA_KIRC_clinical_modeling_529.rds")
outcome_path <- file.path(analysis_dir, "TCGA_KIRC_survival_modeling_529.rds")
audit_path <- file.path(results_dir, "TCGA_KIRC_legacy_procurement_audit_529.csv")
oof_path <- file.path(results_dir, "TCGA_KIRC_clinical_ridge_cox_out_of_fold_predictions.csv")
for (p in c(clinical_path, outcome_path, audit_path, oof_path)) {
  if (!file.exists(p)) stop("Required input not found: ", p)
}
if (!requireNamespace("survival", quietly = TRUE)) {
  stop("Install the survival package before running the script.")
}

# 2. Load the original, pre-imputation cohort ---------------------------------
clinical <- as.data.frame(readRDS(clinical_path))
outcome <- as.data.frame(readRDS(outcome_path))
audit <- read.csv(audit_path, check.names = FALSE)
oof <- read.csv(oof_path, check.names = FALSE)

clinical_cols <- c("patient_id", "age", "gender",
                   "pathological_stage", "histological_grade")
endpoint_cols <- c("patient_id", "PFI_time_days", "PFI_event")
norm_id <- function(x) toupper(trimws(as.character(x)))

check_data <- function(d, required, name) {
  if (!all(required %in% names(d))) {
    stop(name, " missing columns: ", paste(setdiff(required, names(d)), collapse = ", "))
  }
  d$patient_id <- norm_id(d$patient_id)
  if (nrow(d) != 529L || anyNA(d$patient_id) ||
      any(!grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", d$patient_id)) ||
      anyDuplicated(d$patient_id)) {
    stop(name, " does not contain 529 unique, valid patient IDs.")
  }
  d
}
clinical <- check_data(clinical, clinical_cols, "Original clinical cohort")
outcome <- check_data(outcome, endpoint_cols, "Original survival cohort")
audit <- check_data(audit, endpoint_cols, "Frozen cohort audit")
oof <- check_data(oof, endpoint_cols, "Held-out clinical ridge Cox results")

if (!all(vapply(list(outcome, audit, oof), function(d)
  setequal(clinical$patient_id, d$patient_id), logical(1)))) {
  stop("Patient identifiers differ across the clinical, endpoint, audit or OOF files.")
}

# Match everything to the exact clinical cohort order, without sorting or filtering.
align <- function(d) d[match(clinical$patient_id, d$patient_id), , drop = FALSE]
outcome <- align(outcome)
audit <- align(audit)
oof <- align(oof)
number <- function(x) suppressWarnings(as.numeric(as.character(x)))
time <- number(outcome$PFI_time_days)
event <- number(outcome$PFI_event)
stopifnot(
  all(is.finite(time) & time > 0),
  all(event %in% 0:1),
  sum(event == 1) == 159L,
  sum(event == 0) == 370L,
  identical(time, number(audit$PFI_time_days)),
  identical(time, number(oof$PFI_time_days)),
  identical(event, number(audit$PFI_event)),
  identical(event, number(oof$PFI_event))
)
N <- nrow(clinical)

# 3. Normalize recorded clinical labels, without imputing missing values -------
# Mapping matches the deterministic clinical categories used in the pipeline.
# Nonclassifiable recorded values are retained in the aggregate coding audit.
upper <- function(x) toupper(trimws(as.character(x)))
raw_age <- upper(clinical$age)
age <- number(clinical$age)
known_missing <- c("", "NA", "N/A", "NULL", "UNKNOWN", "NOT REPORTED",
                   "NOT AVAILABLE", "NOT APPLICABLE", "[NOT AVAILABLE]",
                   "[NOT APPLICABLE]", "[NOT EVALUATED]", "--")
age_is_missing_label <- is.na(raw_age) | raw_age %in% known_missing
if (any(!age_is_missing_label & (!is.finite(age) | age <= 0 | age > 120))) {
  stop("Unexpected invalid age value(s). Review the original clinical data.")
}
age[age_is_missing_label] <- NA_real_
if (!any(is.finite(age))) stop("No observed age values are available.")

gender <- rep(NA_character_, N)
raw_gender <- upper(clinical$gender)
gender[which(raw_gender %in% c("FEMALE", "F"))] <- "Female"
gender[which(raw_gender %in% c("MALE", "M"))] <- "Male"

raw_stage <- upper(clinical$pathological_stage)
stage_label <- gsub("[[:space:]]", "", sub("^STAGE[[:space:]]*", "", raw_stage))
stage <- rep(NA_character_, N)
roman <- c("I", "II", "III", "IV")
for (i in seq_along(roman)) {
  stage[which(grepl(paste0("^(", roman[i], "|", i, ")[ABC]?$"), stage_label))] <- roman[i]
}

raw_grade <- upper(clinical$histological_grade)
grade <- sub("^GRADE[[:space:]]*", "", raw_grade)
grade[which(grade %in% as.character(1:4))] <-
  paste0("G", grade[which(grade %in% as.character(1:4))])
grade[!grade %in% paste0("G", 1:4)] <- NA_character_

# 4. Build the aggregate patient characteristics table ------------------------
# Denominator for every categorical percentage is all 529 patients;
# missing/unclassified is an explicit category. Age quantiles omit missing age.
pct <- function(n) 100 * n / N
count_row <- function(section, characteristic, n) {
  data.frame(section = section, characteristic = characteristic,
    statistic = "n (%)", count = as.integer(n), denominator = N,
    percentage = pct(n), reported = sprintf("%d (%.1f%%)", n, pct(n)))
}
summary_row <- function(section, characteristic, statistic, value) {
  data.frame(section = section, characteristic = characteristic,
    statistic = statistic, count = NA_integer_, denominator = NA_integer_,
    percentage = NA_real_, reported = value)
}
category_rows <- function(section, x, levels) {
  n <- vapply(levels, function(k) sum(x == k, na.rm = TRUE), integer(1))
  missing <- sum(is.na(x))
  stopifnot(sum(n) + missing == N)
  rbind(do.call(rbind, lapply(seq_along(levels), function(i)
    count_row(section, levels[i], n[i]))),
    count_row(section, "Missing / unclassified", missing))
}
age_q <- quantile(age, probs = c(.25, .5, .75), na.rm = TRUE, type = 7)
time_q <- quantile(time, probs = c(.25, .5, .75), type = 7)
# Reverse Kaplan-Meier: endpoint events are censored and original censorings
# are treated as reverse-KM events for estimating follow-up.
reverse_fit <- survival::survfit(survival::Surv(time, 1 - event) ~ 1)
followup_median_days <- unname(summary(reverse_fit)$table["median"])
if (!is.finite(followup_median_days)) stop("Reverse-KM median follow-up is not estimable.")

tab1 <- rbind(
  summary_row("Cohort", "Eligible patients", "n", as.character(N)),
  summary_row("Age at diagnosis", "Median (IQR), years", "median (Q1, Q3)",
              sprintf("%.1f (%.1f, %.1f)", age_q[2], age_q[1], age_q[3])),
  count_row("Age at diagnosis", "Missing", sum(is.na(age))),
  category_rows("Gender", gender, c("Female", "Male")),
  category_rows("Pathological stage", stage, roman),
  category_rows("Histological grade", grade, paste0("G", 1:4)),
  count_row("PFI outcome", "Events", sum(event == 1)),
  count_row("PFI outcome", "Censored", sum(event == 0)),
  summary_row("Follow-up", "Median follow-up, years (reverse KM)", "median",
              sprintf("%.2f", followup_median_days / 365.25)),
  summary_row("Follow-up", "Observed PFI time, days (IQR)", "median (Q1, Q3)",
              sprintf("%.0f (%.0f, %.0f)", time_q[2], time_q[1], time_q[3]))
)
stopifnot(sum(tab1$count[tab1$section == "PFI outcome"]) == N)

# Audit the mapping using aggregate category counts, not patient identifiers.
coding_audit <- function(field, raw, normalized) {
  raw_label <- ifelse(is.na(raw), "(NA)", raw)
  raw_label[raw_label == ""] <- "(blank)"
  mapped <- ifelse(is.na(normalized), "(missing/unclassified)", normalized)
  a <- aggregate(rep(1L, N), by = list(field = rep(field, N),
    original_value = raw_label, mapped_value = mapped), FUN = sum)
  names(a)[4] <- "n"
  a
}
coding <- rbind(coding_audit("gender", raw_gender, gender),
                coding_audit("pathological_stage", raw_stage, stage),
                coding_audit("histological_grade", raw_grade, grade))

# 5. Save original aggregate CSV, editable LaTeX and provenance ----------------
parent <- file.path(results_dir, "manuscript", "Table01")
dir.create(parent, recursive = TRUE, showWarnings = FALSE)
output_dir <- file.path(parent, format(Sys.time(), "%Y%m%d_%H%M%S"))
if (dir.exists(output_dir)) stop("Output folder already exists; please run again.")
dir.create(output_dir)
write.csv(tab1, file.path(output_dir, "Table01_Patient_Characteristics.csv"),
          row.names = FALSE, na = "")
write.csv(coding, file.path(output_dir, "Table01_Clinical_Coding_Audit.csv"),
          row.names = FALSE, na = "")
tex_value <- function(i) {
  if (tab1$statistic[i] == "n (%)") {
    return(paste0(tab1$count[i], " (", sprintf("%.1f", tab1$percentage[i]), "\\%)"))
  }
  tab1$reported[i]
}
tex_rows <- character()
last <- ""
for (i in seq_len(nrow(tab1))) {
  if (tab1$section[i] != last) {
    tex_rows <- c(tex_rows, sprintf("\\multicolumn{2}{l}{\\textbf{%s}} \\\\", tab1$section[i]))
    last <- tab1$section[i]
  }
  tex_rows <- c(tex_rows, paste0("\\quad ", tab1$characteristic[i], " & ",
                               tex_value(i), " \\\\"))
}
tex <- c("\\begin{table}[htbp]",
         "\\centering",
         "\\caption{Patient characteristics of the TCGA-KIRC analytical cohort.}",
         "\\label{tab:cohort_characteristics}",
         "\\begin{tabular}{lr}", "\\toprule",
         "Characteristic & Overall (N = 529) \\\\", "\\midrule",
         tex_rows, "\\bottomrule", "\\end{tabular}",
         "\\par\\smallskip",
         "\\begin{minipage}{0.95\\linewidth}\\footnotesize",
         "Categorical values are n (\\%) of all 529 patients. Age quantiles are",
         "based on observed values; missing and unclassifiable values are not imputed.",
         "PFI, progression-free interval; IQR, interquartile range (Q1--Q3);",
         "KM, Kaplan--Meier. Follow-up is estimated by reverse Kaplan--Meier.",
         "Observed PFI time includes both event and censored observations.",
         "\\end{minipage}", "\\end{table}")
writeLines(tex, file.path(output_dir, "Table01_Patient_Characteristics.tex"))
inputs <- c(clinical_path, outcome_path, audit_path, oof_path)
manifest <- data.frame(file = basename(inputs), md5 = unname(tools::md5sum(inputs)))
write.csv(manifest, file.path(output_dir, "Table01_Input_Manifest.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "Table01_sessionInfo.txt"))

# 6. Console report -----------------------------------------------------------
cat("\nTABLE 1 -- PATIENT CHARACTERISTICS\n")
cat("Frozen cohort verified against original survival, procurement audit and held-out outcomes.\n\n")
print(tab1[, c("section", "characteristic", "reported")], row.names = FALSE)
cat("\nFiles saved in:\n", normalizePath(output_dir, winslash = "/"), "\n")
cat("\nNo model was refitted. No patient identifiers were exported.\n")
