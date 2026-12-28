# ==============================================================================
# SCRIPT 09A.3 — ORIGINAL TCGA-KIRC BIOSPECIMEN SUPPLEMENTS
# Multimodal Transformer-Based Survival Prediction
# ==============================================================================

options(stringsAsFactors = FALSE, timeout = 300)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
audit_dir <- file.path(project_root, "data", "prediction_time_audit")
raw_dir <- file.path(audit_dir, "original_gdc_supplements")
results_dir <- file.path(project_root, "results")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Packages and frozen cohort -------------------------------------------------
pkgs <- c("httr", "jsonlite", "xml2")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing dependency. Run scripts/tools/install_dependencies.R first.")
library(httr)
library(jsonlite)
library(xml2)

cohort <- read.csv(file.path(results_dir,
  "TCGA_KIRC_verified_sample_temporal_audit_529.csv"),
  colClasses = "character", check.names = FALSE, na.strings = "")
cohort$PFI_time_days <- as.numeric(cohort$PFI_time_days)
cohort$PFI_event <- as.integer(cohort$PFI_event)
stopifnot(nrow(cohort) == 529, !anyDuplicated(cohort$patient_id),
  !anyDuplicated(cohort$selected_sample_key), !anyNA(cohort$gdc_sample_id),
  all(cohort$match_status == "exact_primary_tumor"),
  all(cohort$PFI_time_days > 0), all(cohort$PFI_event %in% c(0L, 1L)),
  sum(cohort$PFI_event) == 159, sum(cohort$PFI_event == 0) == 370)

write_result <- function(x, name) {
  write.csv(x, file.path(results_dir, name), row.names = FALSE, na = "")
}
scalar <- function(x) {
  if (is.null(x) || length(x) != 1L || is.list(x)) NA_character_ else as.character(x)
}
clean <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x %in% c("", "NA", "[Not Available]", "[Not Applicable]",
    "[Unknown]", "[Not Evaluated]", "Not Reported", "Unknown")] <- NA_character_
  x
}
norm <- function(x) tolower(gsub("[^A-Za-z0-9]+", "_", x))
days <- function(x) {
  v <- suppressWarnings(as.numeric(clean(x)))
  v[!is.finite(v) | (!is.na(v) & v != trunc(v))] <- NA_real_
  v
}

# 2. Discover all original open-access supplemental files ----------------------
filters <- list(op = "and", content = list(
  list(op = "in", content = list(field = "cases.project.project_id", value = list("TCGA-KIRC"))),
  list(op = "in", content = list(field = "data_type", value = list("Biospecimen Supplement", "Clinical Supplement"))),
  list(op = "in", content = list(field = "access", value = list("open")))
))
query <- list(filters = filters, format = "JSON", size = 500L, from = 0L,
  sort = "file_id:asc",
  fields = paste(c("file_id", "file_name", "file_size", "md5sum", "data_format",
    "data_type", "access", "cases.submitter_id"), collapse = ","))
writeLines(toJSON(query, auto_unbox = TRUE, pretty = TRUE),
  file.path(raw_dir, "GDC_original_supplement_query.json"))
hits <- list()
repeat {
  response <- RETRY("POST", "https://api.gdc.cancer.gov/files",
    body = query, encode = "json", timeout(180), times = 4)
  stop_for_status(response)
  txt <- content(response, "text", encoding = "UTF-8")
  writeLines(txt, file.path(raw_dir, sprintf("GDC_file_inventory_%06d.json", query$from)))
  page <- fromJSON(txt, simplifyVector = FALSE)$data
  hits <- c(hits, page$hits)
  total <- as.integer(page$pagination$total)
  if (length(total) != 1L || is.na(total)) stop("Missing GDC pagination total.")
  if (length(hits) >= total) break
  if (!length(page$hits)) stop("GDC file inventory is incomplete.")
  query$from <- length(hits)
}
stopifnot(length(hits) == total, total > 0L)
inventory <- do.call(rbind, lapply(hits, function(h) {
  cases <- vapply(h$cases, function(x) scalar(x$submitter_id), character(1))
  data.frame(file_id = scalar(h$file_id), file_name = scalar(h$file_name),
    file_size = as.numeric(scalar(h$file_size)), md5sum = scalar(h$md5sum),
    data_format = scalar(h$data_format), data_type = scalar(h$data_type),
    access = scalar(h$access), case_ids = paste(na.omit(cases), collapse = ";"))
}))
stopifnot(!anyDuplicated(inventory$file_id), all(tolower(inventory$access) == "open"),
  !anyNA(inventory$file_name), all(basename(inventory$file_name) == inventory$file_name))
# Some case-level XML records can be discovered by their TCGA filename.
# Filename linkage is for retrieval only, not proof of specimen identity.
for (i in which(!nzchar(inventory$case_ids))) {
  token <- regmatches(inventory$file_name[i],
    regexpr("TCGA-[A-Za-z0-9]{2}-[A-Za-z0-9]{4}", inventory$file_name[i]))
  if (length(token)) inventory$case_ids[i] <- toupper(token)
}
write_result(inventory, "TCGA_KIRC_original_supplement_inventory.csv")
print(table(inventory$data_format, inventory$data_type))

# 3. Download with checksum verification and local cache ----------------------
local_path <- function(m) file.path(raw_dir, m$file_id, m$file_name)
valid <- function(path, md5) {
  file.exists(path) && !is.na(md5) && nzchar(md5) &&
    identical(tolower(unname(tools::md5sum(path))), tolower(md5))
}
logs <- list()
download_one <- function(m) {
  target <- local_path(m)
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  if (valid(target, m$md5sum)) return("cached_verified")
  tmp <- tempfile(tmpdir = dirname(target))
  on.exit(unlink(tmp), add = TRUE)
  result <- tryCatch({
    response <- RETRY("GET", paste0("https://api.gdc.cancer.gov/data/", m$file_id),
      write_disk(tmp, overwrite = TRUE), timeout(300), times = 3)
    stop_for_status(response)
    if (!valid(tmp, m$md5sum)) stop("MD5 mismatch")
    if (!file.copy(tmp, target, overwrite = TRUE)) stop("Cannot save file")
    "downloaded_verified"
  }, error = function(e) paste("failed:", conditionMessage(e)))
  result
}
download_many <- function(tab) {
  if (!nrow(tab)) return(invisible(NULL))
  # Batch XML downloads to avoid hundreds of separate connections.
  for (start in seq(1, nrow(tab), by = 25)) {
    batch <- tab[start:min(start + 24, nrow(tab)), , drop = FALSE]
    need <- !vapply(seq_len(nrow(batch)), function(i)
      valid(local_path(batch[i, ]), batch$md5sum[i]), logical(1))
    if (sum(need) > 1L) {
      work <- tempfile()
      dir.create(work)
      archive <- file.path(work, "gdc.tar.gz")
      tryCatch({
        response <- RETRY("POST", "https://api.gdc.cancer.gov/data",
          body = list(ids = as.list(batch$file_id[need])), encode = "json",
          write_disk(archive, overwrite = TRUE), timeout(300), times = 2)
        stop_for_status(response)
        entries <- utils::untar(archive, list = TRUE)
        if (any(grepl("(^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)|\\\\)", entries)))
          stop("Unsafe archive entry")
        utils::untar(archive, exdir = work)
        extracted <- list.files(work, recursive = TRUE, full.names = TRUE)
        for (i in which(need)) {
          m <- batch[i, ]
          candidates <- extracted[basename(extracted) == m$file_name]
          good <- candidates[vapply(candidates, valid, logical(1), md5 = m$md5sum)]
          if (length(good)) {
            dir.create(dirname(local_path(m)), recursive = TRUE, showWarnings = FALSE)
            file.copy(good[1], local_path(m), overwrite = TRUE)
          }
        }
      }, error = function(e) message("Batch fallback: ", conditionMessage(e)))
      unlink(work, recursive = TRUE)
    }
    for (i in seq_len(nrow(batch))) {
      m <- batch[i, ]
      result <- download_one(m)
      logs[[length(logs) + 1L]] <<- data.frame(file_id = m$file_id,
        file_name = m$file_name, status = result)
    }
    cat("Files checked:", min(start + 24, nrow(tab)), "/", nrow(tab), "\n")
  }
}

# 4. Extract procurement evidence from original Biotab and XML ------------------
empty <- data.frame(file_id = character(), file_name = character(),
  source_format = character(), record = character(), patient_barcode = character(),
  sample_barcode = character(), sample_uuid = character(), raw_procurement = character())
evidence <- empty
parse_status <- list()
first_col <- function(d, keys) {
  ix <- match(keys, norm(names(d)), nomatch = 0L)
  ix <- ix[ix > 0L]
  if (length(ix)) clean(d[[ix[1]]]) else rep(NA_character_, nrow(d))
}
add_status <- function(m, status, n) {
  parse_status[[length(parse_status) + 1L]] <<- data.frame(
    file_id = m$file_id, file_name = m$file_name, status = status, evidence_rows = n)
}
parse_biotab <- function(m) {
  path <- local_path(m)
  if (!valid(path, m$md5sum)) { add_status(m, "not_downloaded", 0); return(empty) }
  tryCatch({
    d <- read.delim(path, header = TRUE, sep = "\t", quote = "",
      comment.char = "", check.names = FALSE, fill = TRUE, colClasses = "character")
    ix <- which(norm(names(d)) == "days_to_sample_procurement")
    if (length(ix) != 1L) { add_status(m, "no_unique_procurement_field", 0); return(empty) }
    s <- first_col(d, c("bcr_sample_barcode", "sample_barcode", "bcr_tumor_sample_barcode", "tumor_sample_barcode"))
    u <- first_col(d, c("bcr_sample_uuid", "sample_uuid", "bcr_tumor_sample_uuid"))
    p <- first_col(d, c("bcr_patient_barcode", "patient_barcode", "patient_id"))
    patient_uuid <- first_col(d, c("bcr_patient_uuid", "patient_uuid"))
    j <- match(tolower(patient_uuid), tolower(cohort$gdc_case_id))
    p[is.na(p) & !is.na(j)] <- cohort$patient_id[j[is.na(p) & !is.na(j)]]
    # Skip header-description/CDE rows: retain records with genuine TCGA IDs/UUIDs.
    keep <- (!is.na(s) & grepl("^TCGA-", s, ignore.case = TRUE)) |
      (!is.na(p) & grepl("^TCGA-", p, ignore.case = TRUE)) |
      (!is.na(u) & grepl("^[0-9a-fA-F-]{36}$", u))
    z <- data.frame(file_id = rep(m$file_id, sum(keep)), file_name = rep(m$file_name, sum(keep)),
      source_format = rep("BCR Biotab", sum(keep)), record = as.character(which(keep)),
      patient_barcode = p[keep], sample_barcode = s[keep], sample_uuid = u[keep],
      raw_procurement = clean(d[[ix]][keep]))
    add_status(m, "procurement_field_found", nrow(z)); z
  }, error = function(e) { add_status(m, paste("parse_failed:", conditionMessage(e)), 0); empty })
}
parse_xml <- function(m) {
  path <- local_path(m)
  if (!valid(path, m$md5sum)) { add_status(m, "not_downloaded", 0); return(empty) }
  tryCatch({
    doc <- read_xml(path, options = "NONET")
    nodes <- xml_find_all(doc, "//*[local-name()='days_to_sample_procurement']")
    if (!length(nodes)) { add_status(m, "no_procurement_field", 0); return(empty) }
    one <- function(parent, tags) {
      children <- xml_children(parent)
      i <- which(xml_name(children) %in% tags)
      if (length(i) == 1L) clean(xml_text(children[i])) else NA_character_
    }
    associated <- unique(strsplit(m$case_ids, ";", fixed = TRUE)[[1]])
    associated <- associated[grepl("^TCGA-", associated)]
    z <- do.call(rbind, lapply(seq_along(nodes), function(i) {
      parent <- xml_parent(nodes[[i]])
      p <- one(parent, c("bcr_patient_barcode", "patient_barcode"))
      if (is.na(p) && length(associated) == 1L) p <- associated
      data.frame(file_id = m$file_id, file_name = m$file_name, source_format = "BCR XML",
        record = xml_path(nodes[[i]]), patient_barcode = p,
        sample_barcode = one(parent, c("bcr_sample_barcode", "sample_barcode", "bcr_tumor_sample_barcode", "tumor_sample_barcode")),
        sample_uuid = one(parent, c("bcr_sample_uuid", "sample_uuid", "bcr_tumor_sample_uuid")),
        raw_procurement = clean(xml_text(nodes[[i]])))
    }))
    add_status(m, "procurement_field_found", nrow(z)); z
  }, error = function(e) { add_status(m, paste("parse_failed:", conditionMessage(e)), 0); empty })
}

# 5. Strictly link evidence to the already selected primary-tumor specimen -----
link_evidence <- function(e) {
  e$patient_id <- rep(NA_character_, nrow(e))
  e$link_status <- rep("unlinked", nrow(e))
  e$procurement_days <- days(e$raw_procurement)
  if (!nrow(e)) return(e)
  for (i in seq_len(nrow(e))) {
    s <- toupper(e$sample_barcode[i]); u <- tolower(e$sample_uuid[i])
    p <- toupper(e$patient_barcode[i])
    if (!is.na(s) && grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]($|-)", s))
      s <- substr(s, 1, 16)
    ib <- match(s, cohort$selected_sample_key)
    iu <- match(u, tolower(cohort$gdc_sample_id))
    ids <- unique(na.omit(c(ib, iu)))
    if (length(ids) == 1L) {
      j <- ids[1]
      e$patient_id[i] <- cohort$patient_id[j]
      bad <- (!is.na(p) && p != cohort$patient_id[j]) ||
        (!is.na(s) && s != cohort$selected_sample_key[j]) ||
        (!is.na(u) && u != tolower(cohort$gdc_sample_id[j]))
      e$link_status[i] <- if (bad) "identifier_conflict" else "exact_selected_sample"
    } else if (length(ids) > 1L) {
      e$link_status[i] <- "identifier_conflict"
    } else {
      if (is.na(p) && !is.na(s) && grepl("^TCGA-", s)) p <- substr(s, 1, 12)
      if (!is.na(p) && p %in% cohort$patient_id) {
        e$patient_id[i] <- p
        e$link_status[i] <- if (!is.na(s) || !is.na(u)) "other_or_unverified_sample" else "case_only"
      }
    }
  }
  e
}

# 6. First retrieve project-level BCR Biotab files ------------------------------
biotab <- inventory[tolower(inventory$data_format) == "bcr biotab", , drop = FALSE]
cat("\nBCR Biotab files found:", nrow(biotab), "\n")
download_many(biotab)
for (i in seq_len(nrow(biotab))) evidence <- rbind(evidence, parse_biotab(biotab[i, ]))
linked <- link_evidence(evidence)
confirmed <- unique(linked$patient_id[linked$link_status == "exact_selected_sample" &
  !is.na(linked$procurement_days)])
unresolved <- setdiff(cohort$patient_id, confirmed)

# 7. Fallback: original case-level XML for unresolved patients ----------------
xml_files <- inventory[tolower(inventory$data_format) == "bcr xml", , drop = FALSE]
associated_unresolved <- vapply(xml_files$case_ids, function(x)
  any(strsplit(x, ";", fixed = TRUE)[[1]] %in% unresolved), logical(1))
xml_files <- xml_files[associated_unresolved, , drop = FALSE]
cat("\nPatients without an exact numeric Biotab value:", length(unresolved), "\n")
cat("Eligible XML fallback files:", nrow(xml_files), "\n")
download_many(xml_files)
for (i in seq_len(nrow(xml_files))) evidence <- rbind(evidence, parse_xml(xml_files[i, ]))
linked <- link_evidence(evidence)

# 8. Resolve unique exact-sample values without imputation ---------------------
audit <- cohort
audit$legacy_procurement_days <- NA_real_
audit$legacy_exact_numeric_records <- 0L
audit$legacy_distinct_numeric_values <- 0L
audit$legacy_source_files <- NA_character_
audit$legacy_case_only_numeric_records <- 0L
audit$legacy_case_only_candidate_days <- NA_real_
audit$legacy_status <- "no_exact_numeric_procurement"
for (i in seq_len(nrow(audit))) {
  z <- linked[which(linked$patient_id == audit$patient_id[i] &
    linked$link_status == "exact_selected_sample" & !is.na(linked$procurement_days)), ]
  vals <- unique(z$procurement_days)
  q <- linked[which(linked$patient_id == audit$patient_id[i] &
    linked$link_status == "case_only" & !is.na(linked$procurement_days)), ]
  audit$legacy_case_only_numeric_records[i] <- nrow(q)
  qvals <- unique(q$procurement_days)
  if (length(qvals) == 1L) audit$legacy_case_only_candidate_days[i] <- qvals
  audit$legacy_exact_numeric_records[i] <- nrow(z)
  audit$legacy_distinct_numeric_values[i] <- length(vals)
  if (nrow(z)) audit$legacy_source_files[i] <- paste(unique(z$file_name), collapse = ";")
  if (length(vals) == 1L) {
    audit$legacy_procurement_days[i] <- vals
    audit$legacy_status[i] <- "unique_exact_sample_value"
  } else if (length(vals) > 1L) {
    audit$legacy_status[i] <- "conflicting_exact_sample_values"
  }
}
p <- audit$legacy_procurement_days
audit$legacy_PFI_timing_review <- ifelse(is.na(p), "unknown_or_conflicting",
  ifelse(p <= 0, "recorded_on_or_before_diagnosis",
    ifelse(p < audit$PFI_time_days, "recorded_after_diagnosis_before_PFI_end",
      "recorded_at_or_after_PFI_end")))
audit$legacy_days_to_PFI_end <- ifelse(is.na(p), NA_real_, audit$PFI_time_days - p)
# A recorded procurement date is NOT a clinical assay/report availability date.
stopifnot(nrow(audit) == 529L, identical(audit$patient_id, cohort$patient_id),
  identical(audit$PFI_time_days, cohort$PFI_time_days), sum(audit$PFI_event) == 159L)

# 9. Save audit, evidence, source provenance and final summaries ----------------
summarize <- function(x, field) do.call(rbind, lapply(sort(unique(x)), function(k) {
  idx <- x == k
  data.frame(field = field, category = k, patients = sum(idx),
    PFI_events = sum(audit$PFI_event[idx]), censored = sum(idx & audit$PFI_event == 0),
    percent_cohort = round(100 * mean(idx), 2))
}))
summary_table <- rbind(summarize(audit$legacy_status, "legacy_status"),
  summarize(audit$legacy_PFI_timing_review, "PFI_timing_review"))
download_log <- if (length(logs)) do.call(rbind, logs) else
  data.frame(file_id = character(), file_name = character(), status = character())
parse_log <- if (length(parse_status)) do.call(rbind, parse_status) else
  data.frame(file_id = character(), file_name = character(), status = character(), evidence_rows = integer())
write_result(download_log, "TCGA_KIRC_original_supplement_download_log.csv")
write_result(parse_log, "TCGA_KIRC_original_supplement_parse_log.csv")
write_result(linked, "TCGA_KIRC_legacy_procurement_evidence.csv")
write_result(audit, "TCGA_KIRC_legacy_procurement_audit_529.csv")
write_result(summary_table, "TCGA_KIRC_legacy_procurement_summary.csv")
saveRDS(audit, file.path(audit_dir, "TCGA_KIRC_legacy_procurement_audit_529.rds"))
capture.output(sessionInfo(), file = file.path(results_dir, "sessionInfo_original_supplements.txt"))
cat("\n================ ORIGINAL SPECIMEN PROCUREMENT AUDIT ================\n")
print(summary_table, row.names = FALSE)
cat("Numeric exact-sample procurement dates:", sum(!is.na(p)), "of 529\n")
cat("Files with download failures:", sum(grepl("^failed:", download_log$status)), "\n")
cat("Files with parsing failures:", sum(grepl("^parse_failed:", parse_log$status)), "\n")
cat("No patients excluded; no modeling partitions modified.\n")
cat("Results saved in:", results_dir, "\n")
