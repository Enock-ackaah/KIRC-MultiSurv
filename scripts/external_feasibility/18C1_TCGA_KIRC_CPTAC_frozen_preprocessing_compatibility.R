# ==============================================================================
# SCRIPT 18C.1 - CPTAC CLINICAL HARMONIZATION AND FROZEN PREPROCESSING AUDIT
# Enock Kumi Ackaah | TCGA-KIRC Multimodal Transformer
# NO external fitting, model scoring, PFI labels or performance calculation.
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
prefix <- paste0(p, "18C1_")
features <- c("age_z", "gender_Male", "stage_II", "stage_III",
              "stage_IV", "grade_G2", "grade_G3", "grade_G4")
offsets <- c(0L, 100000L, 200000L)
tol <- 1e-6
input_files <- character()

track <- function(f) {
  if (!file.exists(f)) stop("Missing required input: ", f)
  input_files <<- unique(c(input_files, f))
  f
}
csv <- function(f) read.csv(track(f), check.names = FALSE,
                            na.strings = c("", "NA"))
rds <- function(f) readRDS(track(f))
old <- function(s) csv(file.path(results, paste0(p, s, ".csv")))
save_csv <- function(x, s) write.csv(x, file.path(results,
  paste0(prefix, s, ".csv")), row.names = FALSE, na = "")
md5 <- function(f) unname(tools::md5sum(f))
uid <- function(x) !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
upper <- function(x) toupper(trimws(as.character(x)))
err <- function(a, b) {
  stopifnot(identical(dim(a), dim(b)), length(a) == length(b))
  max(abs(a - b))
}

# 2. Verify frozen patient and model identities --------------------------------
cand <- old("18A2_preliminary_candidates")
manifest <- old("18A2_candidate_RNA_manifest")
recon <- rds(file.path(ext, "CPTAC_18B3_published_endpoint_reconciliation.rds"))
routes <- old("18B3_endpoint_review_routes")
gates <- old("18B3_external_validation_gates")
inv <- old("frozen_model_inventory")
panels <- old("frozen_gene_panels")
config <- old("analysis_config")
prior_inputs <- old("18B3_input_manifest")
stopifnot(all(file.exists(prior_inputs$file)),
          all(md5(prior_inputs$file) == prior_inputs$md5))
input_files <- unique(c(input_files, prior_inputs$file))
ref_path <- file.path(results, "TCGA_KIRC_legacy_procurement_audit_529.csv")
tcga <- csv(ref_path)
part <- rds(file.path(root, "data", "experimental_design",
                     "TCGA_KIRC_nested_cv_partitions.rds"))
stopifnot(nrow(cand) == 132L, uid(cand$patient_id), uid(cand$case_id),
  uid(manifest$selected_file_id), uid(manifest$case_id), nrow(manifest) == 132L,
  uid(recon$clinical$case_id), uid(routes$case_id),
  setequal(cand$case_id, manifest$case_id),
  setequal(cand$case_id, recon$clinical$case_id),
  setequal(cand$case_id, routes$case_id),
  all(is.na(routes$PFI_time_days)), all(is.na(routes$PFI_event)),
  nrow(tcga) == 529L, uid(tcga$patient_id), length(part) == 5L,
  identical(md5(ref_path), as.character(config$TCGA_reference_md5)),
  nrow(inv) == 15L, nrow(panels) == 30000L,
  !anyDuplicated(inv[, c("outer_fold", "seed_offset")]),
  !anyDuplicated(panels[, c("outer_fold", "seed_offset", "gene_order")]))
test_union <- unlist(lapply(part, function(f) as.character(f$test_ids)), use.names = FALSE)
stopifnot(uid(test_union), setequal(test_union, tcga$patient_id))
reorder_cases <- function(x) {
  x <- x[match(cand$case_id, x$case_id), , drop = FALSE]
  stopifnot(identical(as.character(x$patient_id), as.character(cand$patient_id)))
  x
}
m <- reorder_cases(manifest)
cc <- reorder_cases(recon$clinical)
stopifnot(all(m$selected_file_id == cand$selected_file_id),
  all(m$sample_id == cand$selected_sample_id), all(m$exact_link),
  all(m$primary_tumor), all(cand$preliminary_metadata_candidate),
  all(m$access == "open"),
  all(upper(m$workflow) == "STAR - COUNTS"))
overlap <- data.frame(
  identifier = c("Patient submitter ID", "GDC case UUID", "GDC sample UUID"),
  n_overlap = c(length(intersect(upper(cand$patient_id), upper(tcga$patient_id))),
    length(intersect(upper(cand$case_id), upper(tcga$gdc_case_id))),
    length(intersect(upper(cand$selected_sample_id), upper(tcga$gdc_sample_id)))))
stopifnot(all(overlap$n_overlap == 0L))
save_csv(overlap, "identifier_overlap")

# 3. Deterministic clinical coding: replicate Scripts 05 and 08 -----------------
stage <- function(x) {
  z <- gsub("[[:space:]]", "", sub("^STAGE[[:space:]]*", "", upper(x)))
  out <- rep(NA_character_, length(z))
  for (i in 1:4) {
    roman <- c("I", "II", "III", "IV")[i]
    out[which(grepl(paste0("^(", roman, "|", i, ")[ABC]?$"), z))] <- roman
  }
  out
}
grade <- function(x) {
  z <- sub("^GRADE[[:space:]]*", "", upper(x))
  z[z %in% as.character(1:4)] <- paste0("G", z[z %in% as.character(1:4)])
  z[!z %in% paste0("G", 1:4)] <- NA_character_
  z
}
sex <- function(x) ifelse(upper(x) %in% c("MALE", "M"), "Male",
  ifelse(upper(x) %in% c("FEMALE", "F"), "Female", NA_character_))
dev <- as.data.frame(rds(file.path(analysis_dir, "TCGA_KIRC_clinical_modeling_529.rds")))
stopifnot(uid(dev$patient_id), setequal(dev$patient_id, tcga$patient_id))
dev$age <- num(dev$age)
dev$gender <- sex(dev$gender)
dev$pathological_stage <- stage(dev$pathological_stage)
dev$histological_grade <- grade(dev$histological_grade)
# CDR age is recorded in years. Use completed years provisionally; preserve
# fractional age as sensitivity. Do not use outcomes to select a convention.
stopifnot(all(is.na(dev$age) | abs(dev$age - round(dev$age)) < tol))
age_year <- num(cand$age_at_diagnosis_days) / 365.25
primary <- data.frame(patient_id = cand$patient_id, age = floor(age_year),
  gender = sex(cand$sex_at_birth), pathological_stage = stage(cand$pathologic_stage_raw),
  histological_grade = grade(cand$tumor_grade_raw))
alternate <- primary
alternate$pathological_stage <- stage(cc$stage_2023)
alternate$histological_grade <- grade(cc$grade_2023)
fractional <- primary
fractional$age <- age_year
stopifnot(!anyNA(primary), !anyNA(alternate), all(is.finite(age_year)),
          all(age_year > 0 & age_year <= 120))
disagreement <- primary$pathological_stage != alternate$pathological_stage |
                primary$histological_grade != alternate$histological_grade
clinical <- data.frame(case_id = cand$case_id, primary,
  age_days = cand$age_at_diagnosis_days, age_fractional = age_year,
  stage_2023 = alternate$pathological_stage, grade_2023 = alternate$histological_grade,
  staging_edition = cand$staging_edition, discrepancy = disagreement,
  source_rule = "GDC primary; published 2023 stage/grade sensitivity only",
  coding_equivalence = "PROVISIONAL")
save_csv(clinical, "clinical_harmonization")
save_csv(clinical[disagreement, ], "clinical_disagreements")

# 4. Prediction-time evidence (not endpoint adjudication) ----------------------
timing <- data.frame(patient_id = cand$patient_id,
  collection_days = num(cand$days_to_collection),
  procurement_days = num(cand$days_to_sample_procurement),
  prior_treatment = cand$prior_treatment, index_date = cand$index_date)
timing$collection_known <- is.finite(timing$collection_days)
timing$procurement_known <- is.finite(timing$procurement_days)
timing$prior_treatment_explicit_no <- upper(timing$prior_treatment) == "NO" &
  !is.na(timing$prior_treatment)
timing$predictor_availability <- "UNVERIFIED"
save_csv(timing, "predictor_timing")

# 5. Recover exact Script 07 expression transformation -------------------------
# Read only required genes into retained memory. No external centering.
genes_all <- unique(as.character(panels$gene_id))
read_expression <- function(name) {
  x <- as.matrix(rds(file.path(analysis_dir, name)))
  ids <- substr(colnames(x), 1, 12)
  stopifnot(nrow(x) == 60660L, uid(rownames(x)), uid(ids),
    setequal(ids, tcga$patient_id), all(genes_all %in% rownames(x)))
  full_gene_ids <- rownames(x)
  x <- x[genes_all, match(tcga$patient_id, ids), drop = FALSE]
  colnames(x) <- tcga$patient_id
  stopifnot(all(is.finite(x)), all(x >= 0))
  list(x = x, gene_ids = full_gene_ids)
}
raw <- read_expression("TCGA_KIRC_RNA_TPM_modeling_529.rds")
gc()
logrna <- read_expression("TCGA_KIRC_RNA_log2TPM_modeling_529.rds")
gc()
expression_error <- err(log2(raw$x + 1), logrna$x)
stopifnot(identical(raw$gene_ids, logrna$gene_ids), expression_error < tol)
save_csv(data.frame(required_gene_union = length(genes_all),
  patients = ncol(raw$x), max_log2_TPM_error = expression_error,
  transformation = "log2(TPM + 1)", status = "NUMERICALLY_REPRODUCED"),
  "expression_transformation")
rm(raw)
gc()

# 6. Frozen encoding helpers --------------------------------------------------
encode <- function(d, cp) {
  d$age[is.na(d$age)] <- cp$age_median
  d$gender[is.na(d$gender)] <- cp$gender_mode
  d$pathological_stage[is.na(d$pathological_stage)] <- cp$stage_mode
  d$histological_grade[is.na(d$histological_grade)] <- cp$grade_mode
  C <- cbind(age_z = (d$age - cp$age_mean) / cp$age_sd,
    gender_Male = as.integer(d$gender == "Male"),
    stage_II = as.integer(d$pathological_stage == "II"),
    stage_III = as.integer(d$pathological_stage == "III"),
    stage_IV = as.integer(d$pathological_stage == "IV"),
    grade_G2 = as.integer(d$histological_grade == "G2"),
    grade_G3 = as.integer(d$histological_grade == "G3"),
    grade_G4 = as.integer(d$histological_grade == "G4"))
  rownames(C) <- d$patient_id
  stopifnot(identical(colnames(C), features), all(is.finite(C)))
  C
}
apply_scale <- function(x, mu, sigma) {
  stopifnot(ncol(x) == length(mu), length(mu) == length(sigma),
    all(is.finite(mu)), all(is.finite(sigma) & sigma > 0))
  sweep(sweep(x, 2, mu, "-"), 2, sigma, "/")
}
gene_scale <- function(x, gp) {
  g <- as.character(gp$selected_genes)
  stopifnot(identical(names(gp$gene_means), g), identical(names(gp$gene_sds), g))
  apply_scale(t(x[g, , drop = FALSE]), gp$gene_means, gp$gene_sds)
}

# 7. Verify the three previously downloaded CPTAC pilot expression files -------
pilot <- old("18A2_pilot_expression_audit")
stopifnot(nrow(pilot) == 3L, uid(pilot$file_id),
  all(pilot$file_id %in% m$selected_file_id),
  all(pilot$download_md5_pass), all(pilot$parsed))
px <- matrix(NA_real_, nrow = length(genes_all), ncol = nrow(pilot),
  dimnames = list(genes_all, as.character(pilot$patient_id)))
pilot_audit <- list()
for (i in seq_len(nrow(pilot))) {
  j <- match(pilot$file_id[i], m$selected_file_id)
  stopifnot(pilot$patient_id[i] == m$patient_id[j])
  f <- track(file.path(ext, "pilot_expression", paste0(pilot$file_id[i], ".tsv")))
  stopifnot(tolower(md5(f)) == tolower(m$md5sum[j]))
  lines <- readLines(f, n = 12L, warn = FALSE)
  h <- which(grepl("^gene_id\\t", lines))
  stopifnot(length(h) == 1L)
  d <- read.delim(f, skip = h - 1L, check.names = FALSE,
                  quote = "", comment.char = "")
  stopifnot(all(c("gene_id", "tpm_unstranded") %in% names(d)))
  d <- d[grepl("^ENSG", d$gene_id), , drop = FALSE]
  stopifnot(uid(d$gene_id), all(genes_all %in% d$gene_id))
  tpm <- num(d$tpm_unstranded[match(genes_all, d$gene_id)])
  stopifnot(all(is.finite(tpm) & tpm >= 0))
  px[, i] <- log2(tpm + 1)
  pilot_audit[[i]] <- data.frame(patient_id = pilot$patient_id[i],
    file_id = pilot$file_id[i], md5_pass = TRUE, required_genes = length(genes_all),
    exact_matches = length(genes_all), identical_full_gene_set =
      setequal(d$gene_id, logrna$gene_ids), annotation_header = lines[1],
    expression_column = "tpm_unstranded", transform = "log2(TPM + 1)")
}
save_csv(do.call(rbind, pilot_audit), "pilot_TPM_compatibility")

# 8. Reproduce all five preprocessing pipelines and 15 frozen metadata objects --
audit <- param <- pilot_stats <- list()
prepared <- list()
for (k in 1:5) {
  cat("\nOuter fold", k, "\n")
  tr <- as.character(part[[k]]$development_ids)
  te <- as.character(part[[k]]$test_ids)
  stopifnot(uid(tr), uid(te), !length(intersect(tr, te)),
            setequal(c(tr, te), tcga$patient_id))
  fold <- paste0("outer_fold_", k)
  gdir <- file.path(root, "data", "genomic_preprocessing", fold, "outer_refit")
  cdir <- file.path(root, "data", "multimodal_modeling", fold, "outer_refit")
  gp <- rds(file.path(gdir, "genomic_preprocessor.rds"))
  cp <- rds(file.path(cdir, "clinical_preprocessor.rds"))
  stopifnot(uid(gp$training_patient_ids), uid(cp$training_patient_ids),
    setequal(gp$training_patient_ids, tr),
    setequal(cp$training_patient_ids, tr), identical(cp$feature_names, features),
    identical(gp$config$expression_transformation, "log2(TPM + 1)"),
    length(gp$selected_genes) == 2000L)
  C <- G <- list()
  for (split in c("training", "evaluation")) {
    ids <- if (split == "training") tr else te
    saved <- rds(file.path(cdir, split, "modeling_predictors.rds"))
    idx <- match(ids, saved$patient_ids)
    stopifnot(uid(saved$patient_ids), setequal(ids, saved$patient_ids),
      identical(colnames(saved$clinical), features),
      identical(colnames(saved$genomic_genes), as.character(gp$selected_genes)))
    C[[split]] <- encode(dev[match(ids, dev$patient_id), ], cp)
    G[[split]] <- gene_scale(logrna$x[, ids, drop = FALSE], gp)
    ce <- err(C[[split]], saved$clinical[idx, , drop = FALSE])
    ge <- err(G[[split]], saved$genomic_genes[idx, , drop = FALSE])
    stopifnot(ce < tol, ge < tol)
    audit[[length(audit) + 1L]] <- data.frame(outer_fold = k,
      split = split, n = length(ids), clinical_error = ce, genomic_error = ge)
  }
  param[[k]] <- data.frame(outer_fold = k, age_mean = cp$age_mean,
    age_sd = cp$age_sd, age_median = cp$age_median, genes = length(gp$selected_genes))
  Gpilot <- gene_scale(px, gp)
  Cp <- encode(primary, cp)
  Ca <- encode(alternate, cp)
  Cf <- encode(fractional, cp)
  for (off in offsets) {
    z <- inv[inv$outer_fold == k & inv$seed_offset == off, ]
    stopifnot(nrow(z) == 1L)
    md <- file.path(root, "data", "models", "transformer_long_training_ablation",
      fold, "14A_full_S12", paste0("seed_", off))
    mp <- file.path(md, "model_metadata.rds")
    state <- track(file.path(md, "model_state.pt"))
    meta <- rds(mp)
    panel <- panels[panels$outer_fold == k & panels$seed_offset == off, ]
    panel <- panel[order(panel$gene_order), ]
    R <- meta$pca_rotation
    s <- meta$clinical_scaling
    ps <- meta$pca_summary
    stopifnot(md5(mp) == z$metadata_md5, setequal(meta$training_ids, tr),
      !anyDuplicated(meta$training_ids), identical(as.character(meta$genes),
        as.character(gp$selected_genes)), identical(as.character(panel$gene_id),
        as.character(gp$selected_genes)), all(panel$gene_order == seq_len(2000L)),
      identical(dim(R), c(2000L, 50L)),
      identical(rownames(R), as.character(gp$selected_genes)),
      identical(as.character(s$feature), features),
      identical(as.character(ps$component), colnames(R)),
      all(is.finite(R)), max(abs(crossprod(R) - diag(50))) < tol)
    P <- G$training %*% R
    sd_C <- apply(C$training, 2, sd)
    sd_C[sd_C == 0] <- 1
    c_error <- max(abs(colMeans(C$training) - s$training_mean),
                   abs(sd_C - s$applied_SD))
    pc_error <- max(abs(colMeans(P) - ps$training_mean),
                    abs(apply(P, 2, sd) - ps$training_SD))
    stopifnot(c_error < tol, pc_error < tol)
    Ppilot <- apply_scale(Gpilot %*% R, ps$training_mean, ps$training_SD)
    key <- paste(k, off, sep = "_")
    prepared[[key]] <- list(outer_fold = k, seed_offset = off,
      clinical_primary_provisional = apply_scale(Cp, s$training_mean, s$applied_SD),
      clinical_published_sensitivity = apply_scale(Ca, s$training_mean, s$applied_SD),
      clinical_fractional_age_sensitivity = apply_scale(Cf, s$training_mean, s$applied_SD),
      pilot_standardized_PCs = Ppilot, inference_authorized = FALSE)
    pilot_stats[[key]] <- data.frame(outer_fold = k, seed_offset = off,
      clinical_scaling_error = c_error, PC_scaling_error = pc_error,
      n_clinical = nrow(Cp), n_pilot = nrow(Ppilot), n_PC = ncol(Ppilot),
      max_abs_pilot_PC_z = max(abs(Ppilot)), metadata_md5 = md5(mp),
      state_md5 = md5(state))
  }
}
rep_audit <- do.call(rbind, audit)
model_audit <- do.call(rbind, pilot_stats)
save_csv(rep_audit, "TCGA_preprocessing_reproduction")
save_csv(do.call(rbind, param), "frozen_clinical_parameters")
save_csv(model_audit, "frozen_model_compatibility")

# 9. Validation gates: no external inference ----------------------------------
update_gate <- function(g, status, detail) {
  stopifnot(sum(gates$gate == g) == 1L)
  gates$status[gates$gate == g] <<- status
  gates$detail[gates$gate == g] <<- detail
}
update_gate("Patient independence", "IDENTIFIER_SCREEN_PASS",
  "Zero patient/case/sample ID overlap; biological and study independence not proven")
update_gate("Stage/grade/sex coding equivalence", "PROVISIONAL",
  "Exact TCGA encoding reproduced; clinical definitions and source conflicts remain")
update_gate("Original preprocessing and expression units", "TECHNICAL_PILOT_PASS",
  "TCGA TPM/log2 and 5 fold pipelines reproduced; 3 CPTAC pilots only; source/platform equivalence pending")
update_gate("External inference", "BLOCKED", "No inference or performance evaluation authorized")
save_csv(gates, "external_validation_gates")
summary <- data.frame(metric = c("Clinical candidates", "Clinical source disagreements",
  "Identifier overlaps", "Collection dates available", "Explicit no prior treatment",
  "Frozen outer pipelines reproduced", "Frozen metadata objects verified",
  "Pilot RNA files processed", "Verified PFI outcomes"),
  n = c(nrow(primary), sum(disagreement), sum(overlap$n_overlap),
    sum(timing$collection_known), sum(timing$prior_treatment_explicit_no),
    length(unique(rep_audit$outer_fold)), nrow(model_audit), ncol(px), 0))
save_csv(summary, "compatibility_summary")
save_csv(data.frame(file = input_files, md5 = md5(input_files)), "input_manifest")

# 10. Diagnostic figures and audit-only RDS -----------------------------------
pdf(file.path(results, paste0(prefix, "compatibility_diagnostics.pdf")), width = 10, height = 7)
par(mfrow = c(1, 2), mar = c(5, 4, 4, 1))
barplot(rbind(table(factor(primary$pathological_stage, levels = c("I","II","III","IV"))),
  table(factor(alternate$pathological_stage, levels = c("I","II","III","IV")))),
  beside = TRUE, col = c("steelblue", "orange"), main = "Stage source comparison",
  ylab = "Patients", legend.text = c("GDC", "Published 2023"))
barplot(rbind(table(factor(primary$histological_grade, levels = paste0("G", 1:4))),
  table(factor(alternate$histological_grade, levels = paste0("G", 1:4)))),
  beside = TRUE, col = c("steelblue", "orange"), main = "Grade source comparison",
  ylab = "Patients", legend.text = c("GDC", "Published 2023"))
par(mfrow = c(1, 1), mar = c(5, 4, 4, 1))
boxplot(lapply(prepared[seq(1, 15, by = 3)], function(x) as.vector(x$pilot_standardized_PCs)),
  names = paste("Fold", 1:5), col = "skyblue", ylab = "Frozen standardized PC score",
  main = "Pilot external genomic representations (3 patients)")
abline(h = 0, lty = 2)
dev.off()
saveRDS(list(stage = "18C1", inference_authorized = FALSE,
  clinical = clinical, prepared = prepared, pilot = do.call(rbind, pilot_audit),
  reproduction = rep_audit, model_audit = model_audit, timing = timing,
  gates = gates, summary = summary),
  file.path(ext, "CPTAC_18C1_preprocessing_audit_ONLY.rds"))
writeLines(capture.output(sessionInfo()), file.path(results, paste0(prefix, "sessionInfo.txt")))
cat("\n================ SCRIPT 18C.1 COMPLETED ================\n")
print(summary, row.names = FALSE)
print(gates, row.names = FALSE)
cat("\nResults saved in:\n", results, "\n")
cat("\nRDS saved in:\n", ext, "\n")
cat("\nExternal model inference remains BLOCKED.\n")
