# ==============================================================================
# SCRIPT 18C.3 - GENOMIC DISTRIBUTION-SHIFT ATTRIBUTION AND TRANSPORTABILITY AUDIT
# Enock Kumi Ackaah | TCGA-KIRC Multimodal Transformer
# Descriptive, outcome-independent audit. No model adaptation or inference.
# ==============================================================================
rm(list = ls())
options(stringsAsFactors = FALSE)

# 1. Configuration ------------------------------------------------------------
root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(root))
setwd(root)
results <- file.path(root, "results")
ext <- file.path(root, "data", "external_validation", "CPTAC_CCRCC")
analysis_dir <- file.path(root, "data", "analysis")
p <- "TCGA_KIRC_external_CPTAC_"
prefix <- paste0(p, "18C3_")
tol <- 1e-6
inputs <- character()
track <- function(f) {
  if (!file.exists(f)) stop("Missing input: ", f)
  inputs <<- unique(c(inputs, f))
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
err <- function(x, y) {
  stopifnot(identical(dim(x), dim(y)), length(x) == length(y),
            all(is.finite(x)), all(is.finite(y)))
  max(abs(x - y))
}
stamp <- format(Sys.time(), tz = "UTC", usetz = TRUE)
run_status <- function(status) save_csv(data.frame(started_UTC = stamp,
  status = status, inference_authorized = FALSE), "run_status")
run_status("INCOMPLETE")

# 2. Verify frozen acquisition and previous audit ------------------------------
prior <- old("18C2_input_manifest")
stopifnot(!anyDuplicated(prior$file), all(file.exists(prior$file)),
          all(md5(prior$file) == prior$md5))
inputs <- unique(c(inputs, prior$file))
status <- old("18C2_run_status")
stopifnot(identical(status$status, "COMPLETE_AUDIT_ONLY"))
a <- rds(file.path(ext, "CPTAC_18C2_frozen_multimodal_AUDIT_ONLY.rds"))
e <- rds(file.path(ext, "CPTAC_18C2_expression_matrices.rds"))
acq <- old("18C2_RNA_acquisition_audit")
prev <- old("18C2_feature_distribution_shift")
prev_scores <- old("18C2_PC_patient_shift_scores")
checks <- old("18C2_frozen_transformation_audit")
gates <- old("18C2_external_validation_gates")
tcga <- csv(file.path(results, "TCGA_KIRC_legacy_procurement_audit_529.csv"))
part <- rds(file.path(root, "data", "experimental_design",
                     "TCGA_KIRC_nested_cv_partitions.rds"))
stopifnot(identical(a$stage, "18C2"), identical(a$inference_authorized, FALSE),
  identical(e$inference_authorized, FALSE), nrow(acq) == 132L,
  uid(acq$patient_id), uid(acq$file_id), all(acq$status == "PASS"),
  all(acq$expected_md5 == acq$actual_md5), all(acq$bytes == acq$expected_bytes),
  nrow(tcga) == 529L, uid(tcga$patient_id), length(part) == 5L,
  nrow(checks) == 15L, all(checks$pilot_reproduction_error < tol),
  identical(gates$status[gates$gate == "External inference"], "BLOCKED"))
ids <- as.character(a$patient_ids)
ref <- as.character(tcga$patient_id)
g_all <- rownames(e$required_log2TPM)
gene_ids <- as.character(e$gene_ids)
stopifnot(uid(ids), length(ids) == 132L, uid(g_all), length(g_all) == 2156L,
  uid(gene_ids), length(gene_ids) == 60660L, setequal(ids, acq$patient_id),
  identical(rownames(e$TPM), gene_ids), identical(colnames(e$TPM), ids),
  identical(colnames(e$required_log2TPM), ids),
  all(is.finite(e$TPM)), all(e$TPM >= 0),
  err(log2(e$TPM[g_all, , drop = FALSE] + 1), e$required_log2TPM) < tol)
acq <- acq[match(ids, acq$patient_id), , drop = FALSE]

# 3. Recover gene symbols and biotypes from the actual CPTAC STAR files ---------
# All 132 files are checked, not just an annotation downloaded separately.
# CPTAC annotation is used as a label on exactly matched TCGA Ensembl IDs.
anno <- NULL
annotation_audit <- list()
ext_depth <- rep(NA_real_, length(ids))
for (i in seq_along(ids)) {
  cat("\nAnnotation verification", i, "of", length(ids), "\n")
  f <- track(acq$path[i])
  stopifnot(md5(f) == acq$expected_md5[i], file.info(f)$size == acq$expected_bytes[i])
  lines <- readLines(f, n = 12L, warn = FALSE)
  h <- which(grepl("^gene_id\\t", lines))
  stopifnot(length(h) == 1L, identical(lines[1], "# gene-model: GENCODE v36"))
  d <- read.delim(f, skip = h - 1L, check.names = FALSE, quote = "", comment.char = "")
  stopifnot(all(c("gene_id", "gene_name", "gene_type", "unstranded", "tpm_unstranded") %in% names(d)))
  d <- d[grepl("^ENSG", d$gene_id), , drop = FALSE]
  stopifnot(uid(d$gene_id), setequal(d$gene_id, gene_ids))
  d <- d[match(gene_ids, d$gene_id), , drop = FALSE]
  z <- data.frame(gene_id = as.character(d$gene_id), gene_name = as.character(d$gene_name),
                  gene_type = as.character(d$gene_type))
  z$gene_type[is.na(z$gene_type) | !nzchar(z$gene_type)] <- "UNKNOWN"
  if (is.null(anno)) anno <- z
  stopifnot(identical(z, anno))
  tpm <- num(d$tpm_unstranded)
  count <- num(d$unstranded)
  stopifnot(all(is.finite(tpm) & tpm >= 0), all(is.finite(count) & count >= 0))
  raw_error <- err(tpm, e$TPM[, i])
  stopifnot(raw_error < tol)
  ext_depth[i] <- sum(count)
  annotation_audit[[i]] <- data.frame(patient_id = ids[i], md5_pass = TRUE,
    gene_count = nrow(z), annotation_consistent = TRUE, TPM_reproduction_error = raw_error,
    gene_assigned_unstranded_count_sum = ext_depth[i])
}
save_csv(do.call(rbind, annotation_audit), "annotation_integrity")
save_csv(anno, "GENCODE_v36_gene_annotation")

# 4. Recover raw TCGA TPM and compare sample-level technical summaries ----------
Traw <- as.matrix(rds(file.path(analysis_dir, "TCGA_KIRC_RNA_TPM_modeling_529.rds")))
tid <- substr(colnames(Traw), 1, 12)
stopifnot(uid(tid), setequal(tid, ref), uid(rownames(Traw)),
  setequal(rownames(Traw), gene_ids), all(is.finite(Traw)), all(Traw >= 0))
Traw <- Traw[match(gene_ids, rownames(Traw)), match(ref, tid), drop = FALSE]
colnames(Traw) <- ref
stopifnot(identical(rownames(Traw), gene_ids))
logT <- log2(Traw[g_all, , drop = FALSE] + 1)
logE <- e$required_log2TPM
rawT <- Traw[g_all, , drop = FALSE]
rawE <- e$TPM[g_all, , drop = FALSE]

# Published labels are study subcohorts, not confirmed laboratory batches.
pub <- old("18B3_patient_endpoint_reconciliation")[, c("patient_id", "published_2023_cohort")]
stopifnot(uid(pub$patient_id), setequal(pub$patient_id, ids))
cohort_label <- as.character(pub$published_2023_cohort[match(ids, pub$patient_id)])
stopifnot(!anyNA(cohort_label), all(cohort_label %in% c("INI", "EXP")))

# Gene-assigned count totals are not the same as total sequenced reads.
# The original TCGA counts matrix is optional and its count-column provenance
# must be established independently before comparing these totals as read depth.
tcga_depth <- rep(NA_real_, length(ref))
count_status <- "TCGA_COUNT_MATRIX_NOT_AVAILABLE"
count_path <- file.path(analysis_dir, "TCGA_KIRC_RNA_counts_modeling_529.rds")
if (file.exists(count_path)) {
  cnt <- as.matrix(rds(count_path))
  ci <- substr(colnames(cnt), 1, 12)
  stopifnot(uid(ci), setequal(ci, ref), uid(rownames(cnt)),
    setequal(rownames(cnt), gene_ids), all(is.finite(cnt)), all(cnt >= 0))
  tcga_depth <- colSums(cnt)[match(ref, ci)]
  count_status <- "TCGA_SAVED_COUNTS_PRESENT_COLUMN_PROVENANCE_UNVERIFIED"
  rm(cnt); gc()
}
sample_qc <- function(M, study, label, depth) data.frame(
  patient_id = colnames(M), dataset = study, published_subcohort = label,
  TPM_sum = colSums(M), detected_genes = colSums(M > 0),
  zero_fraction = colMeans(M == 0), gene_assigned_count_sum = depth)
qc <- rbind(sample_qc(Traw, "TCGA", rep("TCGA", length(ref)), tcga_depth),
            sample_qc(e$TPM, "CPTAC", cohort_label, ext_depth))
save_csv(qc, "sample_expression_QC")
qc_summary <- do.call(rbind, lapply(split(qc, qc$dataset), function(d) data.frame(
  dataset = d$dataset[1], n = nrow(d), median_TPM_sum = median(d$TPM_sum),
  median_detected_genes = median(d$detected_genes), median_zero_fraction = median(d$zero_fraction),
  count_total_available = sum(is.finite(d$gene_assigned_count_sum)),
  median_gene_assigned_count_sum = if (any(is.finite(d$gene_assigned_count_sum)))
    median(d$gene_assigned_count_sum, na.rm = TRUE) else NA_real_)))
save_csv(qc_summary, "sample_expression_QC_summary")
save_csv(data.frame(source = c("TCGA", "CPTAC"),
  expression_evidence = c("Saved TCGA TPM matrix; original source pipeline metadata not proven",
                          "132 STAR-Counts files; GENCODE v36; tpm_unstranded"),
  count_evidence = c(count_status, "Sum of unstranded gene-assigned counts"),
  sequencing_protocol_equivalence = "UNVERIFIED"), "source_evidence")
# Inventory potential source artifacts for later manual verification; presence
# alone does not establish patient linkage or platform equivalence.
source_files <- list.files(file.path(root, "data"), recursive = TRUE, full.names = TRUE)
source_files <- source_files[!grepl("/external_validation/", gsub("\\\\", "/", source_files)) &
  grepl("manifest|augmented_star_gene_counts|rna.*(tpm|counts)|gdc.*query",
        basename(source_files), ignore.case = TRUE)]
save_csv(data.frame(path = source_files), "TCGA_source_inventory")

# Global biotype TPM composition is descriptive and not library normalization.
type_qc <- function(M, dataset) {
  totals <- colSums(M)
  stopifnot(all(totals > 0))
  B <- rowsum(M, group = anno$gene_type, reorder = TRUE)
  prop <- sweep(B, 2, totals, "/")
  data.frame(dataset = dataset, gene_type = rownames(B),
    n_genes = as.integer(table(factor(anno$gene_type, levels = rownames(B)))),
    median_TPM_fraction = apply(prop, 1, median),
    mean_TPM_fraction = rowMeans(prop))
}
save_csv(rbind(type_qc(Traw, "TCGA"), type_qc(e$TPM, "CPTAC")), "biotype_TPM_composition")
rm(Traw); e$TPM <- NULL; gc()

# 5. Global gene comparison on the required union ------------------------------
an <- anno[match(g_all, anno$gene_id), , drop = FALSE]
gene_global <- data.frame(an,
  TCGA_mean_TPM = rowMeans(rawT), CPTAC_mean_TPM = rowMeans(rawE),
  TCGA_median_TPM = apply(rawT, 1, median), CPTAC_median_TPM = apply(rawE, 1, median),
  TCGA_zero_fraction = rowMeans(rawT == 0), CPTAC_zero_fraction = rowMeans(rawE == 0),
  TCGA_mean_log2TPM = rowMeans(logT), CPTAC_mean_log2TPM = rowMeans(logE),
  log2TPM_mean_difference = rowMeans(logE) - rowMeans(logT))
save_csv(gene_global, "required_gene_raw_expression_comparison")

# 6. Exact PCA attribution functions -------------------------------------------
scale_frozen <- function(X, mu, sdv) {
  stopifnot(ncol(X) == length(mu), length(mu) == length(sdv),
            all(is.finite(mu)), all(is.finite(sdv) & sdv > 0))
  Y <- sweep(sweep(X, 2, mu, "-"), 2, sdv, "/")
  stopifnot(all(is.finite(Y)))
  Y
}
energy <- function(P, cohort, fold) {
  mu <- colMeans(P)
  spread <- mean(colMeans(sweep(P, 2, mu, "-")^2))
  location <- mean(mu^2)
  total <- mean(P^2)
  stopifnot(abs(total - location - spread) < tol)
  data.frame(outer_fold = fold, cohort = cohort, n = nrow(P),
    mean_PC_RMS_squared = total, location_component = location,
    within_cohort_spread_component = spread, identity_error = abs(total - location - spread))
}
# PC delta_j = sum_g(delta_gene_g * rotation_gj / original_PC_SD_j).
# Absolute contribution mass describes magnitude, not explained variance;
# signed contributions can cancel. All 50 PCs and all 2,000 genes are retained.

# 7. Reconstruct training, held-out and external fold-wise representations ------
gene_rows <- pc_rows <- top_rows <- type_rows <- concentration <- energy_rows <-
  cohort_rows <- verification <- contributions <- list()
for (k in 1:5) {
  cat("\nAttribution: outer fold", k, "\n")
  fold <- paste0("outer_fold_", k)
  tr <- as.character(part[[k]]$development_ids)
  te <- as.character(part[[k]]$test_ids)
  stopifnot(uid(tr), uid(te), !length(intersect(tr, te)), setequal(c(tr, te), ref))
  gd <- file.path(root, "data", "genomic_preprocessing", fold, "outer_refit")
  gp <- rds(file.path(gd, "genomic_preprocessor.rds"))
  g <- as.character(gp$selected_genes)
  stopifnot(uid(g), length(g) == 2000L, all(g %in% g_all),
    setequal(gp$training_patient_ids, tr), identical(names(gp$gene_means), g),
    identical(names(gp$gene_sds), g))
  # Seed 0 is sufficient for decomposition because 18C.2 verified
  # the same preprocessing parameters across all seeds within each fold.
  md <- file.path(root, "data", "models", "transformer_long_training_ablation",
    fold, "14A_full_S12", "seed_0")
  mp <- track(file.path(md, "model_metadata.rds"))
  sp <- track(file.path(md, "model_state.pt"))
  z <- checks[checks$outer_fold == k & checks$seed_offset == 0L, ]
  meta <- rds(mp)
  R <- meta$pca_rotation
  ps <- meta$pca_summary
  stopifnot(nrow(z) == 1L, md5(mp) == z$metadata_md5, md5(sp) == z$state_md5,
    setequal(meta$training_ids, tr), identical(as.character(meta$genes), g),
    identical(dim(R), c(2000L, 50L)), identical(rownames(R), g),
    identical(as.character(ps$component), colnames(R)),
    all(is.finite(R)), all(is.finite(ps$training_SD) & ps$training_SD > 0))
  GT <- scale_frozen(t(logT[g, tr, drop = FALSE]), gp$gene_means, gp$gene_sds)
  GH <- scale_frozen(t(logT[g, te, drop = FALSE]), gp$gene_means, gp$gene_sds)
  GE <- scale_frozen(t(logE[g, , drop = FALSE]), gp$gene_means, gp$gene_sds)
  savedG <- a$prepared[[fold]]$genomic_standardized_genes
  savedP <- a$prepared[[fold]]$seeds[["0"]]$genomic_standardized_PCs
  stopifnot(identical(dimnames(GE), dimnames(savedG)), err(GE, savedG) < tol)
  PT <- scale_frozen(GT %*% R, ps$training_mean, ps$training_SD)
  PH <- scale_frozen(GH %*% R, ps$training_mean, ps$training_SD)
  PE <- scale_frozen(GE %*% R, ps$training_mean, ps$training_SD)
  stopifnot(identical(dimnames(PE), dimnames(savedP)), err(PE, savedP) < tol)

  dg <- colMeans(GE) - colMeans(GT)
  dh <- colMeans(GH) - colMeans(GT)
  dp <- colMeans(PE) - colMeans(PT)
  coeff <- sweep(R, 2, ps$training_SD, "/")
  C <- sweep(coeff, 1, dg, "*")
  Cheld <- sweep(coeff, 1, dh, "*")
  reconstruction_error <- max(abs(colSums(C) - dp))
  heldout_error <- max(abs(colSums(Cheld) - (colMeans(PH) - colMeans(PT))))
  stopifnot(reconstruction_error < tol, heldout_error < tol)
  # Verify earlier exported feature shifts by exact feature names.
  pg <- prev[prev$outer_fold == k & prev$modality == "gene", ]
  pp <- prev[prev$outer_fold == k & prev$modality == "PC", ]
  stopifnot(uid(pg$feature), uid(pp$feature), setequal(pg$feature, g),
            setequal(pp$feature, colnames(R)))
  stopifnot(max(abs(dg - pg$CPTAC_minus_training[match(g, pg$feature)])) < tol,
            max(abs(dp - pp$CPTAC_minus_training[match(colnames(R), pp$feature)])) < tol)
  verification[[k]] <- data.frame(outer_fold = k,
    standardized_gene_reproduction_error = err(GE, savedG),
    standardized_PC_reproduction_error = err(PE, savedP),
    PCA_shift_attribution_error = reconstruction_error, heldout_attribution_error = heldout_error)

  # Compare the full signed and absolute mean-shift contributions.
  az <- anno[match(g, anno$gene_id), , drop = FALSE]
  mass <- rowSums(abs(C))
  total_mass <- sum(mass)
  stopifnot(total_mass > 0)
  gene_rows[[k]] <- data.frame(outer_fold = k, az, training_log2TPM = rowMeans(logT[g, tr, drop = FALSE]),
    heldout_log2TPM = rowMeans(logT[g, te, drop = FALSE]), CPTAC_log2TPM = rowMeans(logE[g, , drop = FALSE]),
    mean_gene_shift = dg, heldout_mean_gene_shift = dh, absolute_gene_shift = abs(dg),
    absolute_PC_contribution_mass = mass, absolute_mass_share = mass / total_mass)
  den <- colSums(abs(C))
  pc_rows[[k]] <- data.frame(outer_fold = k, PC = colnames(R), original_PC_SD = ps$training_SD,
    CPTAC_mean_shift = dp, heldout_mean_shift = colMeans(PH) - colMeans(PT),
    signed_contribution_sum = colSums(C), absolute_contribution_mass = den,
    net_to_absolute_ratio = ifelse(den > 0, abs(dp) / den, NA_real_),
    share_of_squared_mean_shift = dp^2 / sum(dp^2))
  ord <- order(mass, decreasing = TRUE)
  concentration[[k]] <- data.frame(outer_fold = k, top_n = c(10, 50, 100, 200),
    absolute_mass_share = sapply(c(10, 50, 100, 200), function(n) sum(mass[ord[seq_len(n)]]) / total_mass))
  # Top 10 signed gene contributions per PC, ranked by absolute magnitude.
  for (j in 1:50) {
    ix <- head(order(abs(C[, j]), decreasing = TRUE), 10)
    top_rows[[paste(k, j)]] <- data.frame(outer_fold = k, PC = colnames(R)[j], rank = seq_along(ix),
      az[ix, ], mean_gene_shift = dg[ix], rotation = R[ix, j], contribution = C[ix, j],
      absolute_PC_mass_share = if (den[j] > 0) abs(C[ix, j]) / den[j] else NA_real_)
  }
  for (b in unique(az$gene_type)) {
    j <- which(az$gene_type == b)
    type_rows[[paste(k, b)]] <- data.frame(outer_fold = k, gene_type = b,
      panel_genes = length(j), panel_gene_share = length(j)/length(g),
      median_absolute_gene_shift = median(abs(dg[j])), genes_abs_shift_gt1 = sum(abs(dg[j]) > 1),
      absolute_contribution_mass_share = sum(mass[j])/total_mass)
  }
  contributions[[fold]] <- list(gene_ids = g, PC_ids = colnames(R), signed_CPTAC = C, signed_heldout = Cheld)
  energy_rows[[k]] <- rbind(energy(PT, "TCGA_training", k), energy(PH, "TCGA_heldout", k),
                             energy(PE, "CPTAC", k))
  # Separately report published INI and EXP study groups, not assumed batches.
  q95 <- unname(quantile(sqrt(rowMeans(PT^2)), .95))
  rms <- sqrt(rowMeans(PE^2))
  prior_p <- prev_scores[prev_scores$outer_fold == k & prev_scores$cohort == "CPTAC", ]
  stopifnot(uid(prior_p$patient_id), setequal(prior_p$patient_id, ids),
            max(abs(rms - prior_p$PC_RMS[match(ids, prior_p$patient_id)])) < tol)
  for (lab in sort(unique(cohort_label))) {
    i <- which(cohort_label == lab)
    cohort_rows[[paste(k, lab)]] <- data.frame(outer_fold = k, published_subcohort = lab,
      n = length(i), median_PC_RMS = median(rms[i]), above_training_q95 = sum(rms[i] > q95),
      fraction_above_training_q95 = mean(rms[i] > q95), confirmed_technical_batch = FALSE)
  }
}

# 8. Summaries and cross-fold gene recurrence ----------------------------------
G <- do.call(rbind, gene_rows)
P <- do.call(rbind, pc_rows)
B <- do.call(rbind, type_rows)
K <- do.call(rbind, concentration)
D <- do.call(rbind, energy_rows)
S <- do.call(rbind, cohort_rows)
V <- do.call(rbind, verification)
stopifnot(nrow(G) == 10000L, nrow(P) == 250L, nrow(V) == 5L)
recur <- do.call(rbind, lapply(split(G, G$gene_id), function(d) data.frame(
  gene_id = d$gene_id[1], gene_name = d$gene_name[1], gene_type = d$gene_type[1],
  folds_present = nrow(d), folds_abs_shift_gt1 = sum(d$absolute_gene_shift > 1),
  median_absolute_shift = median(d$absolute_gene_shift), max_absolute_shift = max(d$absolute_gene_shift),
  mean_absolute_contribution_share = mean(d$absolute_mass_share))))
recur <- recur[order(-recur$median_absolute_shift, -recur$folds_present), ]
save_csv(G, "fold_gene_shift_attribution")
save_csv(P, "PC_mean_shift_attribution")
save_csv(do.call(rbind, top_rows), "top_gene_contributions_per_PC")
save_csv(B, "biotype_shift_attribution")
save_csv(K, "contribution_concentration")
save_csv(D, "PC_energy_decomposition")
save_csv(S, "published_subcohort_shift")
save_csv(V, "attribution_reproduction_audit")
save_csv(recur, "cross_fold_gene_shift_recurrence")
save_csv(head(recur, 50), "top50_shifted_genes")

# 9. Diagnostic figures -------------------------------------------------------
pdf(file.path(results, paste0(prefix, "shift_attribution_diagnostics.pdf")), width = 11, height = 8)
par(mfrow = c(2, 2), mar = c(5, 4, 3, 1))
boxplot(detected_genes ~ dataset, data = qc, col = c("steelblue", "grey70"),
        main = "Detected genes", ylab = "Genes with TPM > 0")
boxplot(zero_fraction ~ dataset, data = qc, col = c("steelblue", "grey70"),
        main = "Zero-expression fraction", ylab = "Fraction")
boxplot(absolute_gene_shift ~ outer_fold, data = G, col = "steelblue",
        main = "Gene-level mean shift", xlab = "Fold", ylab = "Absolute frozen units")
d <- subset(D, cohort == "CPTAC")
d <- d[order(d$outer_fold), ]
barplot(rbind(d$location_component, d$within_cohort_spread_component),
        col = c("firebrick", "steelblue"), names.arg = d$outer_fold,
        legend.text = c("Mean-location", "Within-cohort spread"),
        main = "CPTAC PC energy decomposition", xlab = "Fold", ylab = "Mean squared PC score")
par(mfrow = c(1, 2), mar = c(5, 4, 3, 1))
for (k in c(4, 5)) {
  d <- P[P$outer_fold == k, ]
  plot(seq_len(nrow(d)), d$CPTAC_mean_shift, type = "h", lwd = 2, col = "steelblue",
       xlab = "PC within fold (not matched across folds)", ylab = "Signed frozen PC mean shift",
       main = paste("Fold", k))
  abline(h = 0, lty = 2)
}
par(mfrow = c(1, 1), mar = c(5, 13, 3, 1))
top <- head(recur, 15)
barplot(rev(top$median_absolute_shift), names.arg = rev(paste0(
  ifelse(is.na(top$gene_name), "", top$gene_name), " | ", top$gene_id)),
  horiz = TRUE, las = 1, col = "steelblue", cex.names = .65,
  main = "Top recurrent gene shifts (median over folds present)",
  xlab = "Median absolute standardized expression shift")
dev.off()

# 10. Preserve inference hold and save provenance ------------------------------
gates <- rbind(gates, data.frame(gate = "Genomic shift attribution", status = "DESCRIPTIVE_COMPLETE",
  detail = "Exact PCA mean-shift decomposition; technical and biological causes not separately established"))
stopifnot(identical(gates$status[gates$gate == "External inference"], "BLOCKED"))
summary <- data.frame(metric = c("CPTAC annotated RNA files", "Required gene union", "Fold-gene comparisons",
  "Fold-PC decompositions", "Max mean-shift reconstruction error", "Excluded patients", "Verified PFI outcomes"),
  value = c(nrow(acq), length(g_all), nrow(G), nrow(P), max(V$PCA_shift_attribution_error), 0, 0))
save_csv(summary, "attribution_summary")
save_csv(gates, "external_validation_gates")
save_csv(data.frame(file = inputs, md5 = md5(inputs)), "input_manifest")
saveRDS(list(stage = "18C3", inference_authorized = FALSE, gene_annotation = anno,
  signed_contributions = contributions, gene_recurrence = recur, PC_attribution = P,
  energy = D, verification = V, gates = gates, summary = summary),
  file.path(ext, "CPTAC_18C3_shift_attribution_AUDIT_ONLY.rds"))
writeLines(capture.output(sessionInfo()), file.path(results, paste0(prefix, "sessionInfo.txt")))
run_status("COMPLETE_AUDIT_ONLY")
cat("\n================ SCRIPT 18C.3 COMPLETED ================\n")
print(summary, row.names = FALSE)
print(D, row.names = FALSE)
cat("\nResults:", results, "\nExternal inference remains BLOCKED.\n")
