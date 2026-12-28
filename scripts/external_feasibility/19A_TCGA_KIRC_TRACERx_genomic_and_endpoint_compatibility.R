# ==============================================================================
# SCRIPT 19A - TRACERx GENOMIC ACQUISITION AND ENDPOINT COMPATIBILITY
# Enock Kumi Ackaah | TCGA-KIRC Multimodal Transformer
# Frozen feature coverage and clinical evidence only. No external risk scoring.
# ==============================================================================
rm(list = ls())
options(stringsAsFactors = FALSE, timeout = 600)

# 1. Configuration and previous metadata screen --------------------------------
root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(root))
setwd(root)
results <- file.path(root, "results")
ext <- file.path(root, "data", "external_validation", "TRACERx_Renal")
cptac <- file.path(root, "data", "external_validation", "CPTAC_CCRCC")
prefix <- "TCGA_KIRC_external_19A_"
inputs <- character()
track <- function(f) {
  if (!file.exists(f)) stop("Missing input: ", f)
  inputs <<- unique(c(inputs, f))
  f
}
csv <- function(f) read.csv(track(f), check.names = FALSE,
                             na.strings = c("", "NA"), stringsAsFactors = FALSE)
rds <- function(f) readRDS(track(f))
old <- function(s) csv(file.path(results, paste0("TCGA_KIRC_external_19_", s, ".csv")))
save_csv <- function(x, s) write.csv(x, file.path(results, paste0(prefix, s, ".csv")),
                                    row.names = FALSE, na = "")
uid <- function(v) !anyNA(v) && all(nzchar(v)) && !anyDuplicated(v)
num <- function(v) suppressWarnings(as.numeric(as.character(v)))
md5 <- function(f) unname(tools::md5sum(f))
present <- function(v) !is.na(v) & !tolower(trimws(v)) %in%
  c("", "-", "na", "n/a", "unknown", "not available", "not reported")
run_status <- function(s) save_csv(data.frame(status = s, inference_authorized = FALSE),
                                   "run_status")
run_status("INCOMPLETE")
for (pkg in c("httr", "digest")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Install package ", pkg, " and rerun.")
  }
}
a <- rds(file.path(ext, "TRACERx_19_metadata_AUDIT_ONLY.rds"))
stat <- old("run_status")
files <- old("TRACERx_repository_inventory")
link <- old("TRACERx_sample_linkage")
pat <- old("TRACERx_patient_screen")
acq19 <- old("TRACERx_metadata_acquisition")
stopifnot(identical(a$stage, "19"), identical(a$inference_authorized, FALSE),
  identical(stat$status, "COMPLETE_METADATA_SCREEN_ONLY"),
  identical(stat$inference_authorized, FALSE), nrow(pat) == 73L,
  uid(pat$patient_id), nrow(link) == 231L,
  all(!pat$inference_authorized), all(!pat$CDR_equivalent_PFI_verified),
  uid(files$path), all(file.exists(acq19$local_file)),
  all(md5(acq19$local_file) == acq19$md5))
sha <- trimws(readLines(track(file.path(ext, "source_commit.txt")), warn = FALSE))
stopifnot(identical(sha, a$source_commit), all(acq19$commit == sha),
          length(sha) == 1L, grepl("^[a-f0-9]{40}$", sha))
inputs <- unique(c(inputs, acq19$local_file))

# 2. Verify original frozen genomic panels and reference annotations -----------
panel <- csv(file.path(results, "TCGA_KIRC_external_CPTAC_frozen_gene_panels.csv"))
annotation18 <- rds(file.path(cptac, "CPTAC_18C3_shift_attribution_AUDIT_ONLY.rds"))
anno <- annotation18$gene_annotation
required <- unique(as.character(panel$gene_id))
stable <- function(v) sub("\\.[0-9]+$", "", v)
stopifnot(identical(annotation18$inference_authorized, FALSE),
  nrow(panel) == 30000L, length(required) == 2156L, uid(required),
  uid(stable(required)), uid(anno$gene_id), all(required %in% anno$gene_id),
  !anyDuplicated(panel[c("outer_fold", "seed_offset", "gene_order")]),
  all(table(panel$outer_fold, panel$seed_offset) == 2000L))
reference <- csv(file.path(results, "TCGA_KIRC_legacy_procurement_audit_529.csv"))
stopifnot(nrow(reference) == 529L, uid(reference$patient_id))
gene_symbols <- as.character(anno$gene_name[match(required, anno$gene_id)])

# 3. Acquire the pinned TPM matrix, raw tximport object and author code ---------
# Author code is downloaded for inspection only; it is never executed.
paths <- c("data/processed/tumour_tpm.rds", "data/raw/txi_tumour.rds",
           "analysis/scripts/01a_calculate_tpm.R")
stopifnot(all(paths %in% files$path))
row <- match(paths, files$path)
dest <- file.path(ext, "expression", sha)
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
acq <- data.frame(path = paths,
  url = paste0("https://raw.githubusercontent.com/sanroman-24/tx100_rna_2024/", sha, "/", paths),
  local_file = file.path(dest, basename(paths)),
  expected_bytes = files$size[row], expected_blob_sha1 = files$sha[row])
git_hash <- function(f) {
  n <- file.info(f)$size
  payload <- readBin(f, what = "raw", n = n)
  stopifnot(length(payload) == n)
  digest::digest(c(charToRaw(paste0("blob ", format(n, scientific = FALSE, trim = TRUE))), as.raw(0), payload),
                 algo = "sha1", serialize = FALSE)
}
for (i in seq_len(nrow(acq))) {
  f <- acq$local_file[i]
  if (!file.exists(f)) {
    tmp <- tempfile(tmpdir = dest)
    response <- httr::GET(acq$url[i], httr::timeout(600),
                         httr::write_disk(tmp, overwrite = TRUE))
    httr::stop_for_status(response)
    stopifnot(file.info(tmp)$size == acq$expected_bytes[i],
              git_hash(tmp) == acq$expected_blob_sha1[i])
    stopifnot(file.rename(tmp, f))
  }
  stopifnot(file.info(f)$size == acq$expected_bytes[i],
            git_hash(f) == acq$expected_blob_sha1[i])
  track(f)
}
acq$actual_md5 <- md5(acq$local_file)
acq$commit <- sha
save_csv(acq, "RNA_source_acquisition")
writeLines(readLines(acq$local_file[3], warn = FALSE),
           file.path(results, paste0(prefix, "author_TPM_processing_SOURCE.txt")))

# 4. Recover exact published clinical and specimen metadata -------------------
clinical <- old("TRACERx_clinical_source_table")
meta <- old("TRACERx_sample_source_table")
need <- c("Subject", "Age", "Sex", "Overall Stage", "Fuhrman Grade", "Histology",
          "Neoadjuvant therapy", "Previous RCC", "Time to nephrectomy (days)",
          "PFS (months)", "Total follow up (months)", "Outcome", "Cancer related death (Y/N)")
stopifnot(all(need %in% names(clinical)),
  all(c("sample", "Patient", "type_collapsed") %in% names(meta)),
  nrow(meta) == nrow(link), identical(as.character(meta$sample), as.character(link$sample_id)),
  identical(as.character(meta$Patient), as.character(link$patient_id)))
ix <- match(pat$patient_id, clinical$Subject)
stopifnot(!anyNA(ix), !anyDuplicated(clinical$Subject[!is.na(clinical$Subject) &
                   clinical$Subject %in% pat$patient_id]))
clin <- clinical[ix, , drop = FALSE]
stopifnot(identical(as.character(clin$Subject), as.character(pat$patient_id)),
  identical(as.character(clin[["PFS (months)"]]), as.character(pat$source_PFS_months)),
  all(num(clin[["Total follow up (months)"]]) == num(pat$source_followup_months)))
age <- num(clin$Age)
sex <- toupper(trimws(clin$Sex))
stage <- toupper(trimws(clin[["Overall Stage"]]))
grade <- toupper(trimws(clin[["Fuhrman Grade"]]))
neph <- num(clin[["Time to nephrectomy (days)"]])
death_dash <- pat$source_outcome == "Death" & pat$dash_PFS_positive_followup
clinical_audit <- data.frame(patient_id = pat$patient_id, histology = clin$Histology,
  age_raw = clin$Age, sex_raw = clin$Sex, stage_raw = clin[["Overall Stage"]],
  grade_raw = clin[["Fuhrman Grade"]], age_numeric_positive = is.finite(age) & age > 0,
  sex_label_recognized = sex %in% c("M","F","MALE","FEMALE"),
  stage_label_recognized = stage %in% c("I","II","III","IV","1","2","3","4"),
  grade_label_recognized = grade %in% c("1","2","3","4","G1","G2","G3","G4","I","II","III","IV"),
  previous_RCC_raw = clin[["Previous RCC"]], neoadjuvant_raw = clin[["Neoadjuvant therapy"]],
  time_to_nephrectomy_raw = clin[["Time to nephrectomy (days)"]],
  nephrectomy_day_numeric = neph, source_PFS_months = pat$source_PFS_months,
  source_followup_months = pat$source_followup_months,
  outcome = pat$source_outcome, cancer_related_death_raw = clin[["Cancer related death (Y/N)"]],
  death_without_numeric_PFS = death_dash,
  TCGA_exact_patient_ID_overlap = pat$patient_id %in% reference$patient_id,
  diagnosis_origin_verified = FALSE, predictor_timing_verified = FALSE,
  PFI_equivalence_verified = FALSE)
save_csv(clinical_audit, "clinical_timing_and_endpoint_audit")
save_csv(clinical_audit[death_dash, , drop = FALSE], "death_without_PFS_review")

# 5. Identify expression objects and axes without guessing gene identities ------
# Published table and tximport abundance are considered separately.
aliases <- intersect(c("sample", "unique_ID", "file"), names(meta))
alias_values <- unique(unlist(meta[aliases], use.names = FALSE))
alias_values <- alias_values[present(alias_values)]
describe <- function(z, label) {
  writeLines(capture.output(str(z, max.level = 1, vec.len = 3, list.len = 15)),
    file.path(results, paste0(prefix, label, "_object_structure.txt")))
}
extract_matrix <- function(z, label) {
  if (label == "tximport") {
    if (!is.list(z) || is.null(z$abundance)) stop("No tximport abundance matrix.")
    z <- z$abundance
  }
  if (is.data.frame(z)) {
    key <- which(tolower(names(z)) %in% c("gene_id","geneid","gene","ensembl_gene_id",
                                           "gene_name","symbol","genes"))
    if (length(key) == 1L) {
      g <- as.character(z[[key]])
      z <- z[-key]
      if (!all(vapply(z, is.numeric, logical(1)))) stop("Unexpected nonnumeric expression columns.")
      z <- as.matrix(z)
      rownames(z) <- g
    } else {
      if (!all(vapply(z, is.numeric, logical(1)))) stop("Ambiguous expression data frame.")
      z <- as.matrix(z)
    }
  }
  if (!is.matrix(z) || !is.numeric(z) || is.null(rownames(z)) || is.null(colnames(z))) {
    stop("Expected numeric matrix with gene and specimen identifiers.")
  }
  nr <- sum(rownames(z) %in% alias_values)
  nc <- sum(colnames(z) %in% alias_values)
  if (max(nr, nc) == 0L || nr == nc) stop("Expression orientation cannot be resolved.")
  if (nr > nc) z <- t(z)
  z
}
# Keep both sources even when one cannot be parsed; no silent substitution.
objs <- list(published_TPM = rds(acq$local_file[1]), tximport = rds(acq$local_file[2]))
matrices <- list()
parse_log <- data.frame(source = names(objs), status = "", detail = "")
for (j in seq_along(objs)) {
  label <- names(objs)[j]
  describe(objs[[j]], label)
  z <- tryCatch(extract_matrix(objs[[j]], label), error = function(e) e)
  if (inherits(z, "error")) {
    parse_log$status[j] <- "UNRESOLVED"
    parse_log$detail[j] <- conditionMessage(z)
  } else {
    matrices[[label]] <- z
    parse_log$status[j] <- "STRUCTURE_PARSED"
    parse_log$detail[j] <- paste(nrow(z), "rows x", ncol(z), "columns")
  }
}
save_csv(parse_log, "expression_parse_log")

# 6. Map genes and specimens conservatively ------------------------------------
map_genes <- function(z, label) {
  src <- rownames(z)
  # Stable Ensembl gene IDs are distinct from versioned gene definitions.
  is_ens <- grepl("^ENSG[0-9]+(\\.[0-9]+)?$", src)
  src_base <- ifelse(is_ens, stable(src), NA_character_)
  out <- lapply(seq_along(required), function(i) {
    g <- required[i]
    sym <- gene_symbols[i]
    e <- which(src == g)
    b <- which(!is.na(src_base) & src_base == stable(g))
    s <- if (present(sym) && sum(anno$gene_name == sym, na.rm = TRUE) == 1L) {
      which(src == sym)
    } else integer()
    if (length(b) > 1L || length(e) > 1L || length(s) > 1L) {
      ix <- NA_integer_; status <- "AMBIGUOUS"
    } else if (length(e) == 1L) {
      ix <- e; status <- "EXACT_VERSIONED_ID"
    } else if (length(b) == 1L) {
      ix <- b; status <- "STABLE_ID_REVIEW_ONLY"
    } else if (length(s) == 1L) {
      ix <- s; status <- "SYMBOL_REVIEW_ONLY"
    } else {
      ix <- NA_integer_; status <- "MISSING"
    }
    data.frame(source = label, gene_id = g, gene_symbol = sym, mapping = status,
      source_row = ix, source_gene_id = if (is.na(ix)) NA_character_ else src[ix])
  })
  d <- do.call(rbind, out)
  reused <- !is.na(d$source_row) & (duplicated(d$source_row) |
    duplicated(d$source_row, fromLast = TRUE))
  d$mapping[reused] <- "AMBIGUOUS_REUSED_ROW"
  d$source_row[reused] <- NA_integer_
  d
}
map_samples <- function(z, label) {
  nm <- colnames(z)
  hit <- lapply(seq_len(nrow(meta)), function(i) {
    a <- unlist(meta[i, aliases, drop = FALSE], use.names = FALSE)
    which(nm %in% a[present(a)])
  })
  ix <- vapply(hit, function(v) if (length(v) == 1L) v else NA_integer_, integer(1))
  shared <- !is.na(ix) & (duplicated(ix) | duplicated(ix, fromLast = TRUE))
  ix[shared] <- NA_integer_
  data.frame(source = label, patient_id = link$patient_id, sample_id = link$sample_id,
    primary = link$primary, clinical_link = link$clinical_link,
    source_column_index = ix, source_column_name = nm[ix],
    map_status = ifelse(shared, "AMBIGUOUS_SHARED_COLUMN",
      ifelse(lengths(hit) > 1L, "AMBIGUOUS_MULTIPLE_COLUMNS",
        ifelse(is.na(ix), "UNMATCHED", "EXACT_SOURCE_ALIAS"))),
    selected_for_prediction = FALSE)
}

# 7. Full-coverage audits, with no imputation or region selection ---------------
gene_maps <- list(); sample_maps <- list(); coverage <- list(); qc <- list()
for (label in names(matrices)) {
  z <- matrices[[label]]
  g <- map_genes(z, label)
  m <- map_samples(z, label)
  gene_maps[[label]] <- g; sample_maps[[label]] <- m
  eligible_link <- m$primary & m$clinical_link & !is.na(m$source_column_index)
  groups <- split(panel, interaction(panel$outer_fold, panel$seed_offset, drop = TRUE))
  coverage[[label]] <- do.call(rbind, lapply(groups, function(d) {
    gm <- g[match(d$gene_id, g$gene_id), ]
    data.frame(source = label, outer_fold = d$outer_fold[1], seed_offset = d$seed_offset[1],
      n_required = nrow(d), n_exact_versioned = sum(gm$mapping == "EXACT_VERSIONED_ID"),
      n_stable_only = sum(gm$mapping == "STABLE_ID_REVIEW_ONLY"),
      n_symbol_only = sum(gm$mapping == "SYMBOL_REVIEW_ONLY"),
      n_missing_or_ambiguous = sum(is.na(gm$source_row)),
      full_exact_panel = all(gm$mapping == "EXACT_VERSIONED_ID"))
  }))
  qc[[label]] <- data.frame(source = label, n_rows = nrow(z), n_columns = ncol(z),
    n_nonfinite = sum(!is.finite(z)), n_negative = sum(z < 0, na.rm = TRUE),
    n_exact_versioned_genes = sum(g$mapping == "EXACT_VERSIONED_ID"),
    n_stable_review_only = sum(g$mapping == "STABLE_ID_REVIEW_ONLY"),
    n_symbol_review_only = sum(g$mapping == "SYMBOL_REVIEW_ONLY"),
    n_missing_or_ambiguous = sum(is.na(g$source_row)),
    linked_primary_regions = sum(eligible_link),
    linked_primary_patients = length(unique(m$patient_id[eligible_link])),
    median_column_sum = if (all(is.finite(z))) median(colSums(z)) else NA_real_,
    TPM_scale_verified = FALSE)
}
if (length(matrices) == 0L) {
  run_status("UNRESOLVED_EXPRESSION_STRUCTURE")
  stop("Neither matrix could be interpreted. Review the saved structure and parse logs.")
}
G <- do.call(rbind, gene_maps); M <- do.call(rbind, sample_maps)
C <- do.call(rbind, coverage); Q <- do.call(rbind, qc)
save_csv(G, "gene_mapping_audit")
save_csv(M, "specimen_expression_linkage")
save_csv(C, "frozen_panel_coverage")
save_csv(Q, "expression_compatibility_summary")
# Column sums are diagnostics, not proof that the original pipeline used TPM.

# 8. Patient-level multiregion feasibility -------------------------------------
regions <- do.call(rbind, lapply(names(sample_maps), function(label) {
  d <- sample_maps[[label]]
  n <- vapply(pat$patient_id, function(id) sum(d$primary & d$clinical_link &
    !is.na(d$patient_id) & d$patient_id == id & !is.na(d$source_column_index)), integer(1))
  data.frame(source = label, patient_id = pat$patient_id,
    annotated_primary_regions = pat$n_primary_region_ids, matched_primary_regions = n,
    multiple_regions = n > 1L, selected_region = NA_character_,
    strategy = "NOT_SELECTED_OUTCOME_INDEPENDENT_RULE_REQUIRED")
}))
save_csv(regions, "multiregion_patient_audit")

# 9. Go/no-go decision: scientific and technical requirements ------------------
# A complete ID overlap alone does not establish platform or endpoint equivalence.
gates <- data.frame(
  gate = c("Clinical linkage", "Frozen panel coverage", "Expression scale and annotation",
    "Patient independence", "Baseline and clinical coding", "Multiregion strategy",
    "Diagnosis-indexed PFI", "Death without recorded PFS", "External inference"),
  status = c("METADATA_MATCH", "SEE_COVERAGE_RESULTS", "NOT_ESTABLISHED",
    "IDENTIFIER_SCREEN_ONLY", "UNRESOLVED", "NOT_SELECTED",
    "NOT_ESTABLISHED", "REVIEW_REQUIRED", "BLOCKED"),
  detail = c("73 linked candidate patient records; inspect coding and histology",
    "Exact versioned IDs distinguished from stable-ID and symbol review candidates",
    "Review pinned author TPM processing; validate across hg19/RSEM versus GDC pipeline",
    "No participant independence claim from identifier screen",
    "Nephrectomy field does not establish diagnosis origin or predictor availability",
    "Specify single-region rule or prespecified aggregation without outcomes",
    "Published postoperative PFS is not diagnosis-indexed TCGA-CDR PFI",
    "Cancer-related death field is not proof of death with tumor or earliest event",
    "No verified same-endpoint, compatible clinical/genomic inputs; no scores"))
save_csv(gates, "eligibility_decision")
summary <- data.frame(metric = c("Candidate patients", "Frozen gene union",
  "Expression sources parsed", "Deaths without numeric PFS",
  "Positive numeric nephrectomy day", "Documented neoadjuvant fields",
  "Exact TCGA patient identifier overlap", "Verified PFI outcomes"),
  value = c(nrow(pat), length(required), length(matrices), sum(death_dash),
    sum(is.finite(neph) & neph > 0), sum(present(clin[["Neoadjuvant therapy"]])),
    sum(clinical_audit$TCGA_exact_patient_ID_overlap), 0))
save_csv(summary, "feasibility_summary")

# 10. Save audit provenance; never create survival labels -----------------------
save_csv(data.frame(file = inputs, md5 = md5(inputs)), "input_manifest")
saveRDS(list(stage = "19A", source_commit = sha, inference_authorized = FALSE,
  acquisition = acq, gene_mapping = G, specimen_mapping = M,
  coverage = C, qc = Q, regions = regions, clinical = clinical_audit,
  gates = gates, summary = summary), file.path(ext, "TRACERx_19A_compatibility_AUDIT_ONLY.rds"))
writeLines(capture.output(sessionInfo()), file.path(results, paste0(prefix, "sessionInfo.txt")))
run_status("COMPLETE_FEASIBILITY_AUDIT_ONLY")
cat("\n================ SCRIPT 19A COMPLETED ================\n")
print(Q, row.names = FALSE)
print(summary, row.names = FALSE)
cat("\nResults:", results, "\nExternal inference remains BLOCKED.\n")
