# ==============================================================================
# SCRIPT 18C.2 - FULL CPTAC RNA ACQUISITION, FROZEN TRANSFORMATION AND SHIFT AUDIT
# Enock Kumi Ackaah | TCGA-KIRC Multimodal Transformer
# Candidate cohort only. No refitting, external normalization, endpoint or risk scoring.
# ==============================================================================
rm(list = ls())
options(stringsAsFactors = FALSE, timeout = 600)

# 1. Configuration and provenance ---------------------------------------------
root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(root))
setwd(root)
results <- file.path(root, "results")
ext <- file.path(root, "data", "external_validation", "CPTAC_CCRCC")
raw_dir <- file.path(ext, "full_expression")
pilot_dir <- file.path(ext, "pilot_expression")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
p <- "TCGA_KIRC_external_CPTAC_"
prefix <- paste0(p, "18C2_")
gdc <- "https://api.gdc.cancer.gov"
tol <- 1e-6
offsets <- c(0L, 100000L, 200000L)
features <- c("age_z", "gender_Male", "stage_II", "stage_III",
              "stage_IV", "grade_G2", "grade_G3", "grade_G4")
if (!requireNamespace("httr", quietly = TRUE))
  stop("Missing or incompatible package. Run scripts/tools/install_dependencies.R first.")
stopifnot(requireNamespace("httr", quietly = TRUE))
files_used <- character()
track <- function(f) {
  if (!file.exists(f)) stop("Missing input: ", f)
  files_used <<- unique(c(files_used, f))
  f
}
csv <- function(f) read.csv(track(f), check.names = FALSE, na.strings = c("", "NA"))
rds <- function(f) readRDS(track(f))
old <- function(s) csv(file.path(results, paste0(p, s, ".csv")))
save_csv <- function(x, s) write.csv(x, file.path(results, paste0(prefix, s, ".csv")),
                                    row.names = FALSE, na = "")
md5 <- function(f) unname(tools::md5sum(f))
uid <- function(x) !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
stamp <- format(Sys.time(), tz = "UTC", usetz = TRUE)
run_status <- function(status, detail) save_csv(data.frame(
  started_UTC = stamp, status = status, inference_authorized = FALSE, detail = detail),
  "run_status")
run_status("INCOMPLETE", "Do not use prior 18C2 outputs until this run completes")

# 2. Verify the cohort, previous hashes and inference hold ---------------------
prior <- old("18C1_input_manifest")
stopifnot(!anyDuplicated(prior$file), all(file.exists(prior$file)),
          all(md5(prior$file) == prior$md5))
files_used <- unique(c(files_used, prior$file))
a <- rds(file.path(ext, "CPTAC_18C1_preprocessing_audit_ONLY.rds"))
cand <- old("18A2_preliminary_candidates")
m <- old("18A2_candidate_RNA_manifest")
panel <- old("frozen_gene_panels")
audit15 <- old("18C1_frozen_model_compatibility")
pilot <- old("18C1_pilot_TPM_compatibility")
gates <- old("18C1_external_validation_gates")
routes <- old("18B3_endpoint_review_routes")
tcga <- csv(file.path(results, "TCGA_KIRC_legacy_procurement_audit_529.csv"))
part <- rds(file.path(root, "data", "experimental_design",
                     "TCGA_KIRC_nested_cv_partitions.rds"))
stopifnot(identical(a$stage, "18C1"), identical(a$inference_authorized, FALSE),
  nrow(cand) == 132L, uid(cand$case_id), uid(cand$patient_id), nrow(m) == 132L,
  uid(m$case_id), uid(m$patient_id), uid(m$selected_file_id), uid(m$sample_id),
  setequal(m$case_id, cand$case_id), nrow(tcga) == 529L, uid(tcga$patient_id),
  length(part) == 5L, nrow(panel) == 30000L, nrow(audit15) == 15L,
  nrow(pilot) == 3L, uid(pilot$file_id), all(pilot$md5_pass),
  all(pilot$identical_full_gene_set), all(pilot$exact_matches == 2156L),
  uid(routes$case_id), setequal(routes$case_id, cand$case_id),
  all(is.na(routes$PFI_event)), all(is.na(routes$PFI_time_days)),
  identical(gates$status[gates$gate == "External inference"], "BLOCKED"),
  !anyDuplicated(audit15[, c("outer_fold", "seed_offset")]),
  all(audit15$clinical_scaling_error < tol), all(audit15$PC_scaling_error < tol))
m <- m[match(cand$case_id, m$case_id), , drop = FALSE]
ids <- as.character(cand$patient_id)
stopifnot(identical(as.character(m$patient_id), ids),
  identical(as.character(a$clinical$patient_id), ids),
  all(m$selected_file_id == cand$selected_file_id),
  all(m$sample_id == cand$selected_sample_id), all(m$exact_link),
  all(m$primary_tumor), all(cand$preliminary_metadata_candidate),
  all(m$access == "open"), all(m$state == "released"),
  all(toupper(m$workflow) == "STAR - COUNTS"),
  all(grepl("^[0-9a-fA-F-]{36}$", m$selected_file_id)),
  all(grepl("^[0-9a-fA-F]{32}$", m$md5sum)),
  all(is.finite(m$file_size) & m$file_size > 0),
  !length(intersect(toupper(ids), toupper(tcga$patient_id))),
  all(pilot$file_id %in% m$selected_file_id))
genes <- unique(as.character(panel$gene_id))
stopifnot(length(genes) == 2156L, uid(genes))

# Recover complete TCGA gene universe without retaining the full TCGA matrix.
ref <- rds(file.path(root, "data", "analysis", "TCGA_KIRC_RNA_log2TPM_modeling_529.rds"))
ref_genes <- rownames(ref)
stopifnot(length(ref_genes) == 60660L, uid(ref_genes), all(genes %in% ref_genes))
rm(ref); gc()

# 3. Download with file-level resume, byte count and checksum ------------------
good <- function(f, row) {
  file.exists(f) && isTRUE(file.info(f)$size == as.numeric(row$file_size)) &&
    identical(tolower(md5(f)), tolower(as.character(row$md5sum)))
}
acquire <- function(row) {
  id <- as.character(row$selected_file_id)
  existing <- file.path(pilot_dir, paste0(id, ".tsv"))
  dest <- file.path(raw_dir, paste0(id, ".tsv"))
  if (good(existing, row)) return(list(path = existing, source = "REUSED_PILOT"))
  if (good(dest, row)) return(list(path = dest, source = "REUSED_VERIFIED_FILE"))
  tmp <- paste0(dest, ".partial")
  if (file.exists(tmp)) unlink(tmp)
  response <- httr::RETRY("GET", paste0(gdc, "/data/", id),
    httr::write_disk(tmp, overwrite = TRUE), httr::timeout(600),
    times = 4, terminate_on = c(400, 401, 403, 404))
  httr::stop_for_status(response)
  if (!good(tmp, row)) {
    unlink(tmp)
    stop("Size or MD5 mismatch: ", id)
  }
  if (file.exists(dest)) unlink(dest)
  stopifnot(file.rename(tmp, dest), good(dest, row))
  list(path = dest, source = "DOWNLOADED")
}
parse_star <- function(f) {
  lines <- readLines(f, n = 12L, warn = FALSE)
  h <- which(grepl("^gene_id\\t", lines))
  stopifnot(length(h) == 1L, identical(lines[1], "# gene-model: GENCODE v36"))
  d <- read.delim(f, skip = h - 1L, check.names = FALSE, quote = "", comment.char = "")
  stopifnot(all(c("gene_id", "tpm_unstranded") %in% names(d)))
  d <- d[grepl("^ENSG", d$gene_id), , drop = FALSE]
  stopifnot(uid(d$gene_id), setequal(d$gene_id, ref_genes))
  tpm <- num(d$tpm_unstranded[match(ref_genes, d$gene_id)])
  stopifnot(length(tpm) == length(ref_genes), all(is.finite(tpm) & tpm >= 0))
  tpm
}

# 4. Assemble the complete gene-by-patient TPM matrix ---------------------------
TPM <- matrix(NA_real_, length(ref_genes), length(ids),
              dimnames = list(ref_genes, ids))
download_audit <- data.frame(patient_id = ids, file_id = m$selected_file_id,
  expected_bytes = m$file_size, expected_md5 = m$md5sum, path = NA_character_,
  source = NA_character_, status = "NOT_ATTEMPTED", bytes = NA_real_,
  actual_md5 = NA_character_, exact_genes = NA_integer_,
  annotation = NA_character_, error = NA_character_)
for (i in seq_len(nrow(m))) {
  cat("\nRNA", i, "of", nrow(m), "-", ids[i], "\n")
  tryCatch({
    x <- acquire(m[i, , drop = FALSE])
    f <- track(x$path)
    download_audit$path[i] <- f
    download_audit$source[i] <- x$source
    download_audit$bytes[i] <- file.info(f)$size
    download_audit$actual_md5[i] <- md5(f)
    TPM[, i] <- parse_star(f)
    download_audit$exact_genes[i] <- nrow(TPM)
    download_audit$annotation[i] <- "GENCODE v36"
    download_audit$status[i] <- "PASS"
  }, error = function(e) {
    download_audit$status[i] <<- "FAILED"
    download_audit$error[i] <<- conditionMessage(e)
    cat("FAILED:", conditionMessage(e), "\n")
  })
  save_csv(download_audit, "RNA_acquisition_audit")
}
if (!all(download_audit$status == "PASS")) {
  run_status("INCOMPLETE", "RNA acquisition/parsing failed; inspect audit and rerun")
  stop("Not all 132 RNA files passed. Verified downloads will be reused on rerun.")
}
stopifnot(all(is.finite(TPM)), all(TPM >= 0), identical(colnames(TPM), ids))
X <- log2(TPM[genes, , drop = FALSE] + 1)
stopifnot(identical(dim(X), c(2156L, 132L)), all(is.finite(X)))
saveRDS(list(patient_ids = ids, gene_ids = ref_genes, TPM = TPM,
  required_log2TPM = X, expression_column = "tpm_unstranded",
  transformation = "log2(TPM + 1)", inference_authorized = FALSE),
  file.path(ext, "CPTAC_18C2_expression_matrices.rds"))
rm(TPM); gc()

# 5. Define training-only transformation and shift diagnostics -----------------
scale_frozen <- function(x, mu, sd) {
  stopifnot(ncol(x) == length(mu), length(mu) == length(sd),
            all(is.finite(mu)), all(is.finite(sd) & sd > 0))
  y <- sweep(sweep(x, 2, mu, "-"), 2, sd, "/")
  stopifnot(all(is.finite(y)))
  y
}
same_matrix <- function(x, y) {
  stopifnot(identical(dim(x), dim(y)), identical(dimnames(x), dimnames(y)),
            all(is.finite(x)), all(is.finite(y)))
  max(abs(x - y))
}
get_split <- function(dir, split, expected, genes_k) {
  z <- rds(file.path(dir, split, "modeling_predictors.rds"))
  stopifnot(uid(z$patient_ids), setequal(z$patient_ids, expected),
    identical(colnames(z$clinical), features),
    identical(colnames(z$genomic_genes), genes_k))
  j <- match(expected, z$patient_ids)
  C <- z$clinical[j, , drop = FALSE]
  G <- z$genomic_genes[j, , drop = FALSE]
  rownames(C) <- rownames(G) <- expected
  stopifnot(all(is.finite(C)), all(is.finite(G)))
  list(C = C, G = G)
}
feature_shift <- function(T, H, E, fold, modality) {
  stopifnot(identical(colnames(T), colnames(H)), identical(colnames(T), colnames(E)))
  sdT <- apply(T, 2, sd)
  sdH <- apply(H, 2, sd)
  sdE <- apply(E, 2, sd)
  data.frame(outer_fold = fold, modality = modality, feature = colnames(T),
    training_mean = colMeans(T), TCGA_heldout_mean = colMeans(H),
    CPTAC_mean = colMeans(E), training_SD = sdT, TCGA_heldout_SD = sdH, CPTAC_SD = sdE,
    heldout_minus_training = colMeans(H) - colMeans(T),
    CPTAC_minus_training = colMeans(E) - colMeans(T),
    CPTAC_SD_ratio = ifelse(sdT > tol, sdE / sdT, NA_real_),
    heldout_abs_z_gt3 = colMeans(abs(H) > 3), CPTAC_abs_z_gt3 = colMeans(abs(E) > 3))
}
# Descriptive novelty thresholds only. Training PCA is in-sample, so also
# report the held-out TCGA rates; these are not clinical exclusion rules.
patient_scores <- function(P, cohort, fold, cut_rms, cut_max) {
  rms <- sqrt(rowMeans(P^2))
  mx <- apply(abs(P), 1, max)
  data.frame(outer_fold = fold, cohort = cohort, patient_id = rownames(P),
    PC_RMS = rms, PC_max_abs = mx, n_PC_abs_gt3 = rowSums(abs(P) > 3),
    training_RMS_q95 = cut_rms, training_max_q95 = cut_max,
    above_training_RMS_q95 = rms > cut_rms, above_training_max_q95 = mx > cut_max,
    descriptive_flag_only = TRUE)
}

# 6. Frozen transformations: five folds, 15 checkpoints, no model loading -----
prepared <- checks <- shifts <- scores <- list()
for (k in 1:5) {
  cat("\nFrozen outer fold", k, "\n")
  tr <- as.character(part[[k]]$development_ids)
  te <- as.character(part[[k]]$test_ids)
  stopifnot(uid(tr), uid(te), !length(intersect(tr, te)), setequal(c(tr, te), tcga$patient_id))
  fold <- paste0("outer_fold_", k)
  gd <- file.path(root, "data", "genomic_preprocessing", fold, "outer_refit")
  cd <- file.path(root, "data", "multimodal_modeling", fold, "outer_refit")
  gp <- rds(file.path(gd, "genomic_preprocessor.rds"))
  g <- as.character(gp$selected_genes)
  stopifnot(length(g) == 2000L, uid(g), all(g %in% genes),
    setequal(gp$training_patient_ids, tr), identical(names(gp$gene_means), g),
    identical(names(gp$gene_sds), g),
    identical(gp$config$expression_transformation, "log2(TPM + 1)"))
  T <- get_split(cd, "training", tr, g)
  H <- get_split(cd, "evaluation", te, g)
  E <- scale_frozen(t(X[g, , drop = FALSE]), gp$gene_means, gp$gene_sds)
  transforms <- list()
  for (off in offsets) {
    key <- paste(k, off, sep = "_")
    z <- audit15[audit15$outer_fold == k & audit15$seed_offset == off, ]
    md <- file.path(root, "data", "models", "transformer_long_training_ablation",
                    fold, "14A_full_S12", paste0("seed_", off))
    mp <- track(file.path(md, "model_metadata.rds"))
    sp <- track(file.path(md, "model_state.pt"))
    meta <- rds(mp)
    R <- meta$pca_rotation
    ps <- meta$pca_summary
    s <- meta$clinical_scaling
    order_g <- panel[panel$outer_fold == k & panel$seed_offset == off, ]
    order_g <- order_g[order(order_g$gene_order), ]
    stopifnot(nrow(z) == 1L, md5(mp) == z$metadata_md5, md5(sp) == z$state_md5,
      uid(meta$training_ids), setequal(meta$training_ids, tr),
      identical(as.character(meta$genes), g), identical(as.character(order_g$gene_id), g),
      identical(dim(R), c(2000L, 50L)), identical(rownames(R), g),
      identical(as.character(ps$component), colnames(R)),
      identical(as.character(s$feature), features),
      max(abs(crossprod(R) - diag(50))) < tol)
    # Verify common preprocessing within each fold before one set of diagnostics.
    sig <- list(R = R, PC_mean = ps$training_mean, PC_SD = ps$training_SD,
                C_mean = s$training_mean, C_SD = s$applied_SD)
    if (off == 0L) anchor <- sig else
      stopifnot(isTRUE(all.equal(anchor, sig, tolerance = tol)))
    Ptrain <- scale_frozen(T$G %*% R, ps$training_mean, ps$training_SD)
    Ptest <- scale_frozen(H$G %*% R, ps$training_mean, ps$training_SD)
    Pext <- scale_frozen(E %*% R, ps$training_mean, ps$training_SD)
    Ctrain <- scale_frozen(T$C, s$training_mean, s$applied_SD)
    Ctest <- scale_frozen(H$C, s$training_mean, s$applied_SD)
    prev <- a$prepared[[key]]
    Cext <- prev$clinical_primary_provisional
    Cpub <- prev$clinical_published_sensitivity
    Cfrac <- prev$clinical_fractional_age_sensitivity
    for (C in list(Cext, Cpub, Cfrac)) stopifnot(
      identical(rownames(C), ids), identical(colnames(C), features), all(is.finite(C)))
    pp <- prev$pilot_standardized_PCs
    stopifnot(identical(prev$inference_authorized, FALSE),
              setequal(rownames(pp), pilot$patient_id))
    pe <- same_matrix(Pext[rownames(pp), , drop = FALSE], pp)
    stopifnot(pe < tol, identical(rownames(Pext), ids),
      identical(dim(Pext), c(132L, 50L)))
    transforms[[as.character(off)]] <- list(clinical_primary_provisional = Cext,
      clinical_published_sensitivity = Cpub, clinical_fractional_age_sensitivity = Cfrac,
      genomic_standardized_PCs = Pext, inference_authorized = FALSE)
    checks[[key]] <- data.frame(outer_fold = k, seed_offset = off, patients = nrow(Pext),
      genes = ncol(E), PCs = ncol(Pext), clinical_features = ncol(Cext),
      pilot_reproduction_error = pe, metadata_md5 = md5(mp), state_md5 = md5(sp))
    if (off == 0L) {
      shifts[[paste0(k, "_gene")]] <- feature_shift(T$G, H$G, E, k, "gene")
      shifts[[paste0(k, "_PC")]] <- feature_shift(Ptrain, Ptest, Pext, k, "PC")
      shifts[[paste0(k, "_clinical")]] <- feature_shift(Ctrain, Ctest, Cext, k, "clinical")
      cr <- unname(quantile(sqrt(rowMeans(Ptrain^2)), .95))
      cm <- unname(quantile(apply(abs(Ptrain), 1, max), .95))
      scores[[as.character(k)]] <- rbind(
        patient_scores(Ptrain, "TCGA_training", k, cr, cm),
        patient_scores(Ptest, "TCGA_heldout", k, cr, cm),
        patient_scores(Pext, "CPTAC", k, cr, cm))
    }
  }
  prepared[[fold]] <- list(patient_ids = ids, gene_ids = g, genomic_standardized_genes = E,
                           seeds = transforms, inference_authorized = FALSE)
}

# 7. Save distribution-shift audit and patient-level flags ---------------------
check_table <- do.call(rbind, checks)
shift_table <- do.call(rbind, shifts)
score_table <- do.call(rbind, scores)
stopifnot(nrow(check_table) == 15L, all(check_table$patients == 132L),
  nrow(shift_table) == 5L * (2000L + 50L + 8L),
  nrow(subset(score_table, cohort == "CPTAC")) == 660L)
save_csv(check_table, "frozen_transformation_audit")
save_csv(shift_table, "feature_distribution_shift")
save_csv(score_table, "PC_patient_shift_scores")
summarize_group <- function(d) data.frame(outer_fold = d$outer_fold[1],
  cohort = d$cohort[1], n = nrow(d), median_PC_RMS = median(d$PC_RMS),
  RMS_flag_n = sum(d$above_training_RMS_q95), RMS_flag_rate = mean(d$above_training_RMS_q95),
  max_flag_n = sum(d$above_training_max_q95), max_flag_rate = mean(d$above_training_max_q95))
score_summary <- do.call(rbind, lapply(split(score_table,
  interaction(score_table$outer_fold, score_table$cohort, drop = TRUE)), summarize_group))
save_csv(score_summary, "PC_shift_summary")
ext_scores <- subset(score_table, cohort == "CPTAC")
flag_summary <- aggregate(cbind(above_training_RMS_q95, above_training_max_q95) ~ patient_id,
                          data = ext_scores, FUN = sum)
names(flag_summary)[2:3] <- c("folds_RMS_flagged", "folds_max_flagged")
flag_summary$folds_assessed <- 5L
flag_summary$excluded <- FALSE
save_csv(flag_summary, "CPTAC_patient_shift_flags")

# 8. Diagnostic plots (descriptive only) ---------------------------------------
pdf(file.path(results, paste0(prefix, "distribution_shift_diagnostics.pdf")), width = 10, height = 7)
par(mfrow = c(2, 2), mar = c(5, 4, 3, 1))
for (mod in c("gene", "PC", "clinical")) {
  d <- subset(shift_table, modality == mod)
  boxplot(abs(CPTAC_minus_training) ~ outer_fold, data = d, col = "steelblue",
    xlab = "Outer fold", ylab = "Absolute mean shift (frozen units)", main = mod)
}
d <- subset(score_summary, cohort %in% c("TCGA_heldout", "CPTAC"))
v <- rbind(d$RMS_flag_rate[d$cohort == "TCGA_heldout"][order(d$outer_fold[d$cohort == "TCGA_heldout"])],
           d$RMS_flag_rate[d$cohort == "CPTAC"][order(d$outer_fold[d$cohort == "CPTAC"])])
barplot(v, beside = TRUE, names.arg = 1:5, col = c("grey65", "steelblue"),
  ylim = c(0, 1), ylab = "Fraction above training RMS q95", xlab = "Outer fold",
  legend.text = c("TCGA held-out", "CPTAC"), main = "Descriptive novelty")
abline(h = .05, lty = 2)
par(mfrow = c(2, 3))
for (k in 1:5) {
  d <- subset(score_table, outer_fold == k & cohort != "TCGA_training")
  boxplot(PC_RMS ~ cohort, data = d, col = c("steelblue", "grey65"),
    main = paste("Fold", k), ylab = "PC RMS")
  abline(h = d$training_RMS_q95[1], col = "firebrick", lty = 2)
}
dev.off()

# 9. Maintain all scientific validation restrictions ---------------------------
update_gate <- function(g, status, detail) {
  stopifnot(sum(gates$gate == g) == 1L)
  gates$status[gates$gate == g] <<- status
  gates$detail[gates$gate == g] <<- detail
}
update_gate("Pilot exact gene coverage", "FULL_CANDIDATE_PASS",
  "All 132 candidate files match the complete 60,660-gene TCGA reference and 2,156 required genes")
update_gate("Original preprocessing and expression units", "TECHNICAL_FULL_PASS",
  "132 candidate RNA files transformed with frozen parameters; biological/platform equivalence unverified")
update_gate("External inference", "BLOCKED",
  "PFI definition/censoring, predictor timing, clinical equivalence and cohort independence remain unresolved")
gates <- rbind(gates, data.frame(gate = "Distribution shift", status = "DESCRIPTIVE_AUDIT_COMPLETE",
  detail = "Training-reference novelty diagnostics; no patient excluded or model adapted"))
summary <- data.frame(metric = c("Frozen candidate patients", "RNA files passed",
  "Complete gene universe", "Required gene union", "Outer folds transformed",
  "Frozen checkpoints verified", "Patients excluded by shift flags", "Verified PFI outcomes"),
  n = c(length(ids), sum(download_audit$status == "PASS"), length(ref_genes), length(genes),
    length(prepared), nrow(check_table), 0, 0))
save_csv(summary, "acquisition_summary")
save_csv(gates, "external_validation_gates")
save_csv(data.frame(file = files_used, md5 = md5(files_used)), "input_manifest")
saveRDS(list(stage = "18C2", inference_authorized = FALSE, patient_ids = ids,
  prepared = prepared, acquisition = download_audit, transformation_checks = check_table,
  patient_shift_flags = flag_summary, gates = gates, summary = summary),
  file.path(ext, "CPTAC_18C2_frozen_multimodal_AUDIT_ONLY.rds"))
writeLines(capture.output(sessionInfo()), file.path(results, paste0(prefix, "sessionInfo.txt")))
run_status("COMPLETE_AUDIT_ONLY", "All 132 files and 15 metadata objects verified; inference blocked")
cat("\n================ SCRIPT 18C.2 COMPLETED ================\n")
print(summary, row.names = FALSE)
print(score_summary, row.names = FALSE)
cat("\nResults:", results, "\nRDS and RNA files:", ext, "\nExternal inference remains BLOCKED.\n")
