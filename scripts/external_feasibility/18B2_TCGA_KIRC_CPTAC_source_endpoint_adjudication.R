# ==============================================================================
# SCRIPT 18B.2 - CPTAC SOURCE-BASED ENDPOINT ADJUDICATION
# Author: Enock Kumi Ackaah
# TCGA-KIRC Multimodal Transformer | Audit; no model inference
# Reference: https://pmc.ncbi.nlm.nih.gov/articles/PMC6066282/
# CPTAC 2019: https://digitalcommons.wustl.edu/open_access_pubs/9899/
# CPTAC 2023: https://pmc.ncbi.nlm.nih.gov/articles/PMC9839644/
# No missing event is interpreted as censoring. No OS substituted for PFI.
# ==============================================================================
rm(list = ls())
options(stringsAsFactors = FALSE, timeout = 600)

# 1. Configuration -------------------------------------------------------------
root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(root))
setwd(root)
results <- file.path(root, "results")
ext <- file.path(root, "data", "external_validation", "CPTAC_CCRCC")
src <- file.path(ext, "endpoint_sources")
dir.create(src, recursive = TRUE, showWarnings = FALSE)
p <- "TCGA_KIRC_external_CPTAC_"
p1 <- paste0(p, "18B1_")
p2 <- paste0(p, "18B2_")
for (pkg in c("httr", "xml2", "readxl")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Missing or incompatible package. Run scripts/tools/install_dependencies.R first.")
  stopifnot(requireNamespace(pkg, quietly = TRUE))
}
path <- function(n, pre = p1) file.path(results, paste0(pre, n, ".csv"))
load_csv <- function(f) {
  if (!file.exists(f)) stop("Missing file: ", f)
  read.csv(f, colClasses = "character", check.names = FALSE, na.strings = c("", "NA"))
}
save_csv <- function(x, n) write.csv(x, path(n, p2), row.names = FALSE, na = "")
ok <- function(x) !is.na(x) & nzchar(trimws(x))
yes <- function(x) tolower(trimws(x)) %in% c("yes", "true")
num <- function(x) suppressWarnings(as.numeric(x))
pos <- function(x) is.finite(x) & x > 0
unique_id <- function(x) all(ok(x)) && !anyDuplicated(x)
bind <- function(x, empty) if (length(x)) do.call(rbind, x) else empty

# 2. Freeze the 132-patient candidate cohort and record evidence ----------------
a <- load_csv(path("patient_endpoint_adjudication"))
e <- load_csv(path("endpoint_record_evidence"))
d <- load_csv(path("supported_event_dates"))
g <- load_csv(path("external_validation_gates"))
r <- load_csv(path("18A2_reconciliation"))
candidates <- load_csv(path("preliminary_candidates", paste0(p, "18A2_")))
manifest <- load_csv(path("input_manifest"))
frozen <- file.path(results, basename(manifest$file))
stopifnot(all(file.exists(frozen)),
          all(unname(tools::md5sum(frozen)) == manifest$md5))
stopifnot(nrow(a) == 132L, nrow(e) == 809L, nrow(d) == 32L,
          unique_id(a$case_id), unique_id(a$patient_id),
          unique_id(e$record_id), unique_id(candidates$case_id),
          setequal(a$case_id, candidates$case_id),
          setequal(a$patient_id, e$patient_id),
          all(is.na(a$PFI_event)), all(is.na(a$PFI_time_days)),
          unique_id(r$patient_id), setequal(a$patient_id, r$patient_id),
          !any(yes(r$flag_discrepancy)))
candidates <- candidates[match(a$case_id, candidates$case_id), , drop = FALSE]
stopifnot(all(a$patient_id == candidates$patient_id))
i <- match(e$case_id, a$case_id)
stopifnot(!anyNA(i), all(e$patient_id == a$patient_id[i]))
j <- match(d$record_id, e$record_id)
stopifnot(!anyNA(j), all(d$case_id == e$case_id[j]),
          all(d$patient_id == e$patient_id[j]),
          all(d$source == e$source[j]), all(pos(num(d$event_days))))
input_files <- unique(c(frozen, path("input_manifest"),
  path("patient_endpoint_adjudication"), path("endpoint_record_evidence"),
  path("supported_event_dates"), path("external_validation_gates"),
  path("18A2_reconciliation"), path("preliminary_candidates", paste0(p, "18A2_"))))
save_csv(data.frame(file = input_files, md5 = unname(tools::md5sum(input_files))),
         "input_manifest")

# 3. Retrieve published supplements; validate workbook format ------------------
# If downloads are unavailable, manually save verified Table S1 workbooks in
# endpoint_sources/2019 or endpoint_sources/2023, then rerun. No fabricated data.
sources <- data.frame(
  study = c("2019", "2023"),
  doi = c("10.1016/j.cell.2019.10.007", "10.1016/j.ccell.2022.12.001"),
  page = c("https://digitalcommons.wustl.edu/open_access_pubs/9899/",
           "https://pmc.ncbi.nlm.nih.gov/articles/PMC9839644/"),
  stringsAsFactors = FALSE)
save_csv(sources, "study_sources")
for (yr in sources$study) dir.create(file.path(src, yr), showWarnings = FALSE)

download_log <- list()
get_workbook <- function(url, yr, target) {
  dest <- file.path(src, yr, target)
  if (file.exists(dest)) {
    good <- tryCatch(length(readxl::excel_sheets(dest)) > 0L, error = function(x) FALSE)
    if (good) return(data.frame(study = yr, url = url, file = dest,
      status = "cached_readable", detail = "Workbook readable; source provenance still requires review"))
    # Preserve invalid local file; do not overwrite it silently.
    return(data.frame(study = yr, url = url, file = dest,
      status = "invalid_existing_file", detail = "Remove or rename invalid file before retry"))
  }
  tmp <- tempfile(fileext = ".xlsx")
  on.exit(unlink(tmp), add = TRUE)
  error <- tryCatch({
    resp <- httr::RETRY("GET", url, httr::write_disk(tmp, overwrite = TRUE),
      httr::timeout(180), times = 2, terminate_on = c(400, 401, 403, 404))
    httr::stop_for_status(resp)
    if (!length(readxl::excel_sheets(tmp))) stop("Response is not a readable workbook")
    if (!file.copy(tmp, dest, overwrite = FALSE)) stop("Unable to save workbook")
    ""
  }, error = function(x) conditionMessage(x))
  data.frame(study = yr, url = url, file = dest,
    status = if (nzchar(error)) "download_failed" else "downloaded_readable",
    detail = error)
}

# 2019 Table S1 is explicitly listed by Washington University.
url19 <- paste0("https://digitalcommons.wustl.edu/cgi/viewcontent.cgi?",
               "article=10898&context=open_access_pubs&filename=1&type=additional")
download_log[[1]] <- get_workbook(url19, "2019", "CPTAC_2019_Table_S1.xlsx")

# 2023: discover linked Table S1 from the article itself rather than guess filename.
# If NIH displays a challenge or no unambiguous Table S1 link, use manual fallback.
discover <- tryCatch({
  resp <- httr::RETRY("GET", sources$page[2], httr::timeout(120),
                     times = 2, terminate_on = c(400, 401, 403, 404))
  httr::stop_for_status(resp)
  html <- xml2::read_html(httr::content(resp, as = "raw"))
  links <- xml2::xml_find_all(html, "//a[@href]")
  href <- xml2::xml_attr(links, "href")
  txt <- xml2::xml_text(links)
  parent_text <- vapply(seq_along(links), function(i)
    xml2::xml_text(xml2::xml_parent(links[[i]])), character(1))
  desc <- paste(href, txt, parent_text)
  hit <- grepl("\\.xlsx([?#].*)?$", href, ignore.case = TRUE) &
    grepl("table[ _-]*s1([^0-9]|$)", desc, ignore.case = TRUE)
  urls <- unique(xml2::url_absolute(href[hit], sources$page[2]))
  urls <- urls[grepl("^https://([[:alnum:]-]+\\.)*(nih\\.gov|ncbi\\.nlm\\.nih\\.gov)/",
                     urls, ignore.case = TRUE)]
  list(urls = urls, error = "")
}, error = function(x) list(urls = character(), error = conditionMessage(x)))

if (length(discover$urls) == 1L) {
  download_log[[2]] <- get_workbook(discover$urls[1], "2023", "CPTAC_2023_Table_S1.xlsx")
} else {
  download_log[[2]] <- data.frame(study = "2023", url = sources$page[2],
    file = "", status = "manual_download_required",
    detail = if (nzchar(discover$error)) discover$error else
      paste("Unambiguous Table S1 links found:", length(discover$urls)))
}
download_log <- do.call(rbind, download_log)
save_csv(download_log, "supplement_download_log")

# 4. Inventory source workbooks, scan exact patient identifiers -----------------
# Bounded first 2000 rows / 120 columns per sheet; a negative scan is NOT proof
# the full workbook contains no patient. Retain actual physical row/column indices.
max_rows <- 2000L
max_cols <- 120L
inventory <- list()
scans <- list()
matches <- list()
cells <- list()
for (yr in sources$study) {
  files <- list.files(file.path(src, yr), pattern = "\\.(xlsx|xls)$",
                      full.names = TRUE, ignore.case = TRUE)
  for (f in files) {
    book <- tryCatch(readxl::excel_sheets(f), error = function(x) character())
    md5 <- unname(tools::md5sum(f))
    fid <- paste(yr, basename(f), md5, sep = "|")
    inventory[[length(inventory) + 1L]] <- data.frame(
      study = yr, file = basename(f), source_id = fid, md5 = md5,
      bytes = file.info(f)$size, readable = length(book) > 0,
      n_sheets = length(book))
    for (sheet in book) {
      tab <- tryCatch(
        suppressMessages(readxl::read_excel(f, sheet = sheet,
          range = readxl::cell_limits(c(1, 1), c(max_rows, max_cols)),
          col_names = FALSE, col_types = "text", .name_repair = "minimal")),
        error = function(x) x)
      if (inherits(tab, "error")) {
        scans[[length(scans) + 1L]] <- data.frame(source_id = fid, sheet = sheet,
          status = "scan_failed", n_exact_patients = NA_integer_,
          n_exact_cells = NA_integer_, detail = conditionMessage(tab))
        next
      }
      m <- as.matrix(tab)
      m <- matrix(trimws(as.character(m)), nrow = nrow(m), ncol = ncol(m))
      hits <- which(matrix(m %in% a$patient_id, nrow = nrow(m)), arr.ind = TRUE)
      scans[[length(scans) + 1L]] <- data.frame(source_id = fid, sheet = sheet,
        status = "bounded_scan", n_exact_patients = length(unique(m[hits])),
        n_exact_cells = nrow(hits), detail = "Rows 1-2000; columns 1-120")
      if (!nrow(hits)) next
      for (h in seq_len(nrow(hits))) {
        row <- hits[h, 1]; col <- hits[h, 2]
        patient <- m[row, col]
        locator <- paste(fid, sheet, row, col, sep = "|")
        matches[[length(matches) + 1L]] <- data.frame(
          patient_id = patient, source_id = fid, study = yr, sheet = sheet,
          excel_row = row, identifier_column = col, locator = locator)
        # Retain nonempty cells on that same row and nearby top/header text.
        jj <- which(ok(m[row, ]))
        for (k in jj) {
          top <- if (row > 1L) m[seq_len(min(20L, row - 1L)), k] else character()
          top <- paste(unique(top[ok(top)]), collapse = " | ")
          cells[[length(cells) + 1L]] <- data.frame(
            patient_id = patient, locator = locator, source_id = fid, sheet = sheet,
            excel_row = row, excel_col = k, header_context = top, raw_value = m[row, k],
            possible_endpoint_field = grepl(
              "survival|recurr|progres|death|follow.?up|censor|vital|treat|procure|diagnos|event|disease|pfi|pfs|dfs",
              top, ignore.case = TRUE))
        }
      }
    }
  }
}
inventory <- bind(inventory, data.frame(study = character(), file = character(),
  source_id = character(), md5 = character(), bytes = numeric(),
  readable = logical(), n_sheets = integer()))
scans <- bind(scans, data.frame(source_id = character(), sheet = character(),
  status = character(), n_exact_patients = integer(), n_exact_cells = integer(),
  detail = character()))
matches <- bind(matches, data.frame(patient_id = character(), source_id = character(),
  study = character(), sheet = character(), excel_row = integer(),
  identifier_column = integer(), locator = character()))
cells <- bind(cells, data.frame(patient_id = character(), locator = character(),
  source_id = character(), sheet = character(), excel_row = integer(),
  excel_col = integer(), header_context = character(), raw_value = character(),
  possible_endpoint_field = logical()))
save_csv(inventory, "supplement_inventory")
save_csv(scans, "supplement_sheet_scan")
save_csv(matches, "supplement_exact_patient_matches")
save_csv(cells[cells$possible_endpoint_field, , drop = FALSE], "supplement_endpoint_field_screen")
save_csv(cells, "supplement_patient_row_cells")

# 5. Propose review priorities; leave actual outcome unassigned ----------------
# These are candidate review routes, not adjudicated endpoint classifications.
event_groups <- c("Dated recurrence/progression evidence",
                  "Same-day death and tumor status evidence")
censor_groups <- c("Follow-up with negative indicator (censoring unverified)",
                   "Same-day death and tumor-free evidence")
priority <- data.frame(
  case_id = a$case_id, patient_id = a$patient_id, evidence_group = a$evidence_group,
  review_priority = ifelse(a$evidence_group %in% c(event_groups, censor_groups),
                          "PRIORITY", "ADDITIONAL_EVIDENCE"),
  n_supplement_match_cells = vapply(a$patient_id,
    function(id) sum(matches$patient_id == id), integer(1)),
  earliest_supported_event_days = num(a$earliest_supported_event_days),
  latest_positive_contact_days = num(a$latest_positive_contact_days),
  days_to_death = num(a$days_to_death),
  vital_status = a$vital_status, last_disease_status = a$last_diagnosis_disease_status,
  review_reasons = a$review_reasons,
  stringsAsFactors = FALSE)
priority$proposed_route <- ifelse(
  a$evidence_group == event_groups[1], "VERIFY_FIRST_NEW_TUMOR_EVENT",
  ifelse(a$evidence_group == event_groups[2], "VERIFY_DEATH_WITH_TUMOR_AND_NO_EARLIER_EVENT",
  ifelse(a$evidence_group == censor_groups[1], "VERIFY_EVENT_FREE_CONTACT",
  ifelse(a$evidence_group == censor_groups[2], "VERIFY_TUMOR_FREE_DEATH_AND_NO_EARLIER_EVENT",
    "RECOVER_ADDITIONAL_EVIDENCE"))))
save_csv(priority, "patient_review_priority")

# 6. Adjudication record for documented source review ---------------------------
# A reviewer must supply patient-specific citation and endpoint definition.
# Never set YES merely from a machine-generated proposal.
template <- data.frame(case_id = a$case_id, patient_id = a$patient_id,
  decision = "PENDING", reviewer = "", endpoint_source = "", source_locator = "",
  definition_reference = "", diagnosis_origin_verified = "",
  endpoint_definition_verified = "", event_ascertainment_verified = "",
  earliest_event_or_censor_verified = "", source_conflict_resolved = "",
  death_status_verified_if_relevant = "", rationale = "",
  adjudicated_time_days = NA_real_, adjudicated_event = NA_integer_)
save_csv(template, "review_template")
working <- file.path(ext, "CPTAC_18B2_endpoint_review_working.csv")
if (!file.exists(working)) write.csv(template, working, row.names = FALSE, na = "")
review <- load_csv(working)
stopifnot(all(names(template) %in% names(review)), unique_id(review$case_id),
          setequal(review$case_id, a$case_id))
review <- review[match(a$case_id, review$case_id), , drop = FALSE]
stopifnot(all(review$patient_id == a$patient_id),
          all(review$decision %in% c("PENDING", "INCLUDE", "EXCLUDE")))
confirmed <- review$decision == "INCLUDE"
excluded <- review$decision == "EXCLUDE"

# 7. Validate reviewer documentation and reject obvious chronology conflicts ----
req <- c("reviewer", "endpoint_source", "source_locator", "definition_reference", "rationale")
checks <- c("diagnosis_origin_verified", "endpoint_definition_verified",
  "event_ascertainment_verified", "earliest_event_or_censor_verified", "source_conflict_resolved")
review_time <- num(review$adjudicated_time_days)
review_event <- num(review$adjudicated_event)
documentation_ok <- apply(review[, req, drop = FALSE], 1, function(x) all(ok(x)))
criteria_ok <- apply(review[, checks, drop = FALSE], 1, function(x) all(yes(x)))
death <- num(a$days_to_death)
death_check <- ifelse(tolower(a$vital_status) == "dead",
                      yes(review$death_status_verified_if_relevant), TRUE)
# Existing chronology may be wrong; do not override it mechanically. A case with
# a negative death day stays held until corrected archival evidence is available.
chronology_ok <- !yes(a$chronology_flag) &
  !(pos(death) & pos(review_time) & review_time > death)
review_valid <- confirmed & documentation_ok & criteria_ok & death_check &
  chronology_ok & pos(review_time) & review_event %in% c(0, 1)
review_valid[is.na(review_valid)] <- FALSE
invalid_include <- confirmed & !review_valid
review_status <- ifelse(review_valid, "REVIEW_DOCUMENTATION_PASSED",
  ifelse(invalid_include, "HOLD_INVALID_INCLUDE",
  ifelse(excluded & ok(review$rationale) & ok(review$reviewer), "EXCLUDED_BY_REVIEW",
  ifelse(excluded, "HOLD_UNDOCUMENTED_EXCLUSION", "PENDING"))))
out <- data.frame(priority, review_status = review_status,
  reviewer = review$reviewer, endpoint_source = review$endpoint_source,
  source_locator = review$source_locator, definition_reference = review$definition_reference,
  rationale = review$rationale,
  PFI_time_days = ifelse(review_valid, review_time, NA_real_),
  PFI_event = ifelse(review_valid, review_event, NA_integer_))
save_csv(out, "patient_endpoint_review")
# Only reviewed, documented rows; not automatically an independently verified cohort.
reviewed <- out[review_valid, , drop = FALSE]
save_csv(reviewed, "reviewed_endpoint_subset")
stopifnot(nrow(out) == 132L, unique_id(out$patient_id))

# 8. Summary, figures, and gates ------------------------------------------------
summary <- data.frame(metric = c(
  "Frozen candidate patients", "Priority review patients", "Additional evidence patients",
  "Readable supplementary workbooks", "Sheets scanned", "Exact matched patients",
  "Matched patients 2019", "Matched patients 2023", "Candidate endpoint field cells",
  "Documentation passed INCLUDE", "Invalid INCLUDE", "Documented EXCLUDE",
  "Still pending or held", "Reviewed events", "Reviewed censored"),
  n = c(nrow(a), sum(priority$review_priority == "PRIORITY"),
    sum(priority$review_priority == "ADDITIONAL_EVIDENCE"), sum(inventory$readable),
    sum(scans$status == "bounded_scan"), length(unique(matches$patient_id)),
    length(unique(matches$patient_id[matches$study == "2019"])),
    length(unique(matches$patient_id[matches$study == "2023"])),
    sum(cells$possible_endpoint_field), sum(review_valid), sum(invalid_include),
    sum(review_status == "EXCLUDED_BY_REVIEW"),
    sum(!review_status %in% c("REVIEW_DOCUMENTATION_PASSED", "EXCLUDED_BY_REVIEW")),
    sum(reviewed$PFI_event == 1), sum(reviewed$PFI_event == 0)))
save_csv(summary, "adjudication_summary")
coverage <- data.frame(study = sources$study,
  matched = vapply(sources$study,
   function(yr) length(unique(matches$patient_id[matches$study == yr])), integer(1)),
  denominator = nrow(a))
coverage$percent <- 100 * coverage$matched / coverage$denominator
save_csv(coverage, "supplement_patient_coverage")
pdf(file.path(results, paste0(p2, "adjudication_diagnostics.pdf")), width = 10, height = 6)
par(mar = c(5, 5, 4, 2))
barplot(coverage$matched, names.arg = coverage$study, ylim = c(0, 132),
        col = "#327E85", ylab = "Exact matched patients", main = "Published supplement coverage")
par(mar = c(5, 15, 4, 2))
counts <- table(review_status)
barplot(counts, horiz = TRUE, las = 1, col = "#789AB5",
        xlim = c(0, 132), xlab = "Patients", main = "Endpoint review status")
dev.off()
g$status[g$gate == "PFI equivalence and censoring"] <- "PENDING"
g$detail[g$gate == "PFI equivalence and censoring"] <-
  "Supplement screen and reviewed subset only; independent endpoint review and cohort lock required"
g$status[g$gate == "External inference"] <- "BLOCKED"
g$detail[g$gate == "External inference"] <- "No external scoring; other validation gates remain pending"
g <- rbind(g, data.frame(gate = "Published clinical supplement screen",
  status = if (nrow(matches)) "MATCHES_FOUND_REVIEW_REQUIRED" else "NO_MATCHES_YET",
  detail = "Bounded exact-ID scan; source definitions and row values require review"))
save_csv(g, "external_validation_gates")
saveRDS(list(candidates = candidates, audit18B1 = a, sources = sources, downloads = download_log,
  inventory = inventory, scans = scans, matches = matches, cells = cells,
  priority = priority, review = review, patient_review = out, reviewed = reviewed,
  coverage = coverage, summary = summary, gates = g),
  file.path(ext, "CPTAC_18B2_source_endpoint_adjudication.rds"))
writeLines(capture.output(sessionInfo()), file.path(results, paste0(p2, "sessionInfo.txt")))
cat("\nSCRIPT 18B.2 COMPLETED (audit only)\n")
print(summary, row.names = FALSE)
print(coverage, row.names = FALSE)
cat("\nResults:", results, "\nSource documents:", src,
    "\nReview worksheet:", working,
    "\nExternal inference remains BLOCKED.\n")
