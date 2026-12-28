# ==============================================================================
# SCRIPT 20: FINAL RESULTS CONSOLIDATION AND REPRODUCIBILITY
# TCGA-KIRC | Retrospective diagnosis-indexed progression-free interval
# Internal results only. No refitting, tuning, external inference or publication.
# ==============================================================================

# 1. Project configuration -----------------------------------------------------
rm(list = ls())
options(stringsAsFactors = FALSE)
project_root <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT",
  unset = getwd())
stopifnot(dir.exists(project_root))
setwd(project_root)
results_dir <- file.path(project_root, "results")
stopifnot(dir.exists(results_dir))
parent <- file.path(results_dir, "manuscript")
run_id <- format(Sys.time(), "%Y%m%d_%H%M%S")
output_dir <- file.path(parent, paste0("Script20_", run_id))
stage <- paste0(output_dir, "_INCOMPLETE")
stopifnot(!dir.exists(output_dir), !dir.exists(stage))
dir.create(stage, recursive = TRUE)
tables_dir <- file.path(stage, "tables")
figures_dir <- file.path(stage, "figures")
audit_dir <- file.path(stage, "reproducibility")
for (d in c(tables_dir, figures_dir, audit_dir)) dir.create(d)

# 2. Read-only input helpers ---------------------------------------------------
input_paths <- character()
read_result <- function(stem, required = character(), alternative = NULL) {
  paths <- file.path(results_dir, paste0("TCGA_KIRC_", c(stem, alternative), ".csv"))
  paths <- paths[file.exists(paths)]
  if (!length(paths)) stop("Missing required result: ", stem)
  z <- read.csv(paths[1], check.names = FALSE)
  if (length(paths) > 1L) {
    alt <- read.csv(paths[2], check.names = FALSE)
    if (!isTRUE(all.equal(z, alt))) stop("Conflicting versions: ", stem)
  }
  if (!nrow(z) || !all(required %in% names(z)))
    stop("Invalid result schema: ", basename(paths[1]))
  input_paths <<- unique(c(input_paths, paths))
  z
}
save_table <- function(x, name) {
  write.csv(x, file.path(tables_dir, paste0(name, ".csv")),
            row.names = FALSE, na = "")
}
key <- function(x, columns) do.call(paste, c(x[columns], sep = "|"))
check_unique <- function(x, columns) {
  if (anyDuplicated(key(x, columns))) stop("Duplicate rows: ", paste(columns, collapse = ", "))
}

# 3. Cohort, preprocessing and timing audits ----------------------------------
cohort <- read_result("final_multimodal_integration_summary",
  c("total_patients", "total_events", "total_censored", "processed_partitions",
    "inner_partitions", "outer_partitions", "clinical_features", "genomic_features",
    "PCA_features", "total_remaining_missing_values", "total_patient_overlap",
    "all_patient_alignment_checks_passed", "all_clinical_invariance_checks_passed",
    "all_categorical_invariance_checks_passed"))
genomic <- read_result("final_genomic_preprocessing_summary",
  c("total_patients", "original_genes", "fitted_preprocessing_pipelines",
    "minimum_selected_genes", "maximum_selected_genes", "minimum_PCA_components",
    "maximum_PCA_components", "mean_cumulative_PCA_variance", "mean_outer_gene_Jaccard",
    "genes_selected_in_all_outer_folds", "total_patient_overlap",
    "all_gene_invariance_checks_passed", "all_PCA_invariance_checks_passed"),
  alternative = "final_genomic_preprocessing_summary(1)")
timing <- read_result("legacy_procurement_summary",
  c("field", "category", "patients", "PFI_events", "censored"))
stopifnot(nrow(cohort) == 1L, nrow(genomic) == 1L,
  cohort$total_patients == 529L, cohort$total_events == 159L,
  cohort$total_censored == 370L, cohort$processed_partitions == 30L,
  cohort$inner_partitions == 25L, cohort$outer_partitions == 5L,
  cohort$clinical_features == 8L, cohort$genomic_features == 2000L,
  cohort$PCA_features == 50L, cohort$total_remaining_missing_values == 0L,
  cohort$total_patient_overlap == 0L, genomic$total_patient_overlap == 0L,
  genomic$total_patients == cohort$total_patients,
  genomic$fitted_preprocessing_pipelines == 30L,
  genomic$minimum_selected_genes == 2000L, genomic$maximum_selected_genes == 2000L,
  genomic$minimum_PCA_components == 50L, genomic$maximum_PCA_components == 50L,
  all(cohort$all_patient_alignment_checks_passed,
      cohort$all_clinical_invariance_checks_passed,
      cohort$all_categorical_invariance_checks_passed,
      genomic$all_gene_invariance_checks_passed,
      genomic$all_PCA_invariance_checks_passed))
q <- timing[timing$field == "legacy_status" &
            timing$category == "no_exact_numeric_procurement", ]
stopifnot(nrow(q) == 1L, q$patients == 529L)
save_table(cohort, "Table01_cohort_and_integration")
save_table(genomic, "Table01B_genomic_preprocessing")
save_table(timing, "Supplement01_prediction_time_audit")

# 4. Reconcile performance summaries across Scripts 10-14 ---------------------
ids <- c("10A_clinical_ridge_cox", "10B_genomic_elastic_net_cox",
  "10C_multimodal_elastic_net_cox", "10D_survival_forest", "10E_neural_cox",
  "11_original_transformer", "13_inner_selected", "14A_full_S12",
  "14B_no_attention", "14C_clinical_only", "14D_genomic_only")
labels <- setNames(c("Clinical ridge Cox", "Genomic elastic net Cox",
  "Multimodal elastic net Cox", "Random survival forest", "Neural Cox",
  "Original anchored transformer", "Sensitivity inner-selected transformer",
  "Long-training full transformer", "Long-training no attention",
  "Long-training clinical only", "Long-training genomic only"), ids)
stems <- c("clinical_ridge_cox", "genomic_elastic_net_cox",
  "multimodal_elastic_net_cox", "multimodal_random_survival_forest",
  "multimodal_neural_cox", "multimodal_transformer_cox")
metrics <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
  "AUC_1yr", "AUC_3yr", "AUC_5yr", "Brier_1yr", "Brier_3yr", "Brier_5yr")
standardize <- function(z, model, analysis, folds) {
  z <- z[z$metric %in% metrics, ]
  stopifnot(nrow(z) == length(metrics), setequal(z$metric, metrics),
            all(z[[folds]] == 5L), all(is.finite(z$mean)), all(is.finite(z$SD)))
  data.frame(model = model, analysis = analysis, metric = z$metric,
    valid_folds = z[[folds]], mean = z$mean, SD = z$SD)
}
performance <- lapply(seq_along(stems), function(i) {
  z <- read_result(paste0(stems[i], "_performance_summary"),
    c("metric", "valid_outer_folds", "mean", "SD"))
  standardize(z, ids[i], "fixed", "valid_outer_folds")
})
ablation <- read_result("transformer_ablation_performance_summary",
  c("variant", "analysis", "metric", "mean", "SD"))
sensitivity <- read_result("transformer_sensitivity_performance_summary",
  c("model", "metric", "n", "mean", "SD"))
long <- read_result("transformer_long_ablation_performance_summary",
  c("model", "analysis", "metric", "valid_folds", "mean", "SD"))
performance[[7]] <- standardize(
  sensitivity[sensitivity$model == "S13_inner_selected", ],
  ids[7], "fixed", "n")
for (i in 8:11) {
  performance[[i]] <- standardize(long[long$model == ids[i] &
    long$analysis == "seed_mean", ], ids[i], "seed_mean", "valid_folds")
}
perf <- do.call(rbind, performance)
check_unique(perf, c("model", "metric"))
perf$label <- unname(labels[perf$model])
perf$stage <- ifelse(perf$model %in% ids[1:5], "Benchmark",
  ifelse(perf$model == ids[6], "Initial architecture", "Exploratory follow-up"))
perf$estimand <- "Unweighted mean across five outer folds"
save_table(perf, "Table02_all_model_performance_long")
wide <- data.frame(model = ids, label = unname(labels[ids]),
                   stage = perf$stage[match(ids, perf$model)])
for (m in metrics) {
  z <- perf[perf$metric == m, ]; z <- z[match(ids, z$model), ]
  wide[[m]] <- sprintf("%.4f (%.4f)", z$mean, z$SD)
}
save_table(wide, "Table02_model_performance_mean_SD")

# 5. Conditional bootstrap inference (Script 16) -------------------------------
ci <- read_result("statistical_uncertainty_model_confidence_intervals",
  c("model", "analysis", "metric", "estimate", "lower_95", "upper_95",
    "n_requested", "n_valid", "valid_fraction", "status"))
paired <- read_result("statistical_uncertainty_paired_confidence_intervals",
  c("candidate", "comparator", "contrast_id", "metric", "estimate",
    "lower_95", "upper_95", "interval_excludes_zero", "status"))
config <- read_result("statistical_uncertainty_analysis_config", c("setting", "value"))
stopifnot(as.integer(config$value[config$setting == "B"]) == 2000L,
          as.integer(config$value[config$setting == "B_cal"]) == 1000L)
check_unique(ci, c("model", "analysis", "metric"))
check_unique(paired, c("contrast_id", "metric"))
# Script 16 uses pooled-patient Brier estimates, not unweighted fold means.
macro <- metrics[!grepl("^Brier_", metrics)]
p <- perf[perf$metric %in% macro, ]
j <- match(key(p, c("model", "analysis", "metric")),
           key(ci, c("model", "analysis", "metric")))
stopifnot(!anyNA(j), all(ci$status[j] == "ok"),
          all(ci$valid_fraction[j] >= 0.95),
          all(abs(p$mean - ci$estimate[j]) < 1e-6))
intervals <- cbind(p, ci[j, c("estimate", "lower_95", "upper_95",
                             "n_requested", "n_valid", "valid_fraction")])
save_table(intervals, "Table03_fold_macro_conditional_CI")
pooled <- ci[grepl("^Brier_", ci$metric) | ci$metric == "pooled_IBS", ]
pooled$estimand <- "Patient-weighted pooled out-of-fold probability error"
save_table(pooled, "Table03B_pooled_probability_error_CI")
paired$interpretation <- "Positive estimate favors candidate under Script 16 metric direction"
save_table(paired, "Supplement02_all_paired_comparisons")
selected <- paired[paired$contrast_id %in% c("C3", "C5", "C6", "C7") &
                   paired$metric %in% c("harrell_C", "IBS_0_to_5yr"), ]
stopifnot(nrow(selected) == 8L, all(selected$status == "ok"))
save_table(selected, "Table04_exploratory_paired_comparisons")

# 6. Ablations, sensitivity, calibration and interpretation -------------------
save_table(ablation, "Supplement03_initial_ablation")
save_table(sensitivity, "Supplement04_architectural_sensitivity")
save_table(long, "Supplement05_long_training_all_analyses")
save_table(read_result("transformer_long_ablation_design"), "Supplement06_long_training_design")
save_table(read_result("transformer_long_ablation_seed_fold_summary"),
           "Supplement07_fold_seed_robustness")
cal <- read_result("survival_calibration_seed_summary",
  c("model", "time_days", "metric", "n_seeds", "n_valid_seeds", "seed_mean"))
save_table(cal, "Table05_calibration_seed_summary")
save_table(read_result("survival_calibration_seed_variability_summary"),
           "Supplement08_calibration_seed_variability")
importance <- read_result("transformer_interpretability_importance_summary",
  c("group", "group_type", "delta_Harrell_C", "delta_IBS"))
importance <- importance[order(-importance$delta_IBS), ]
save_table(importance, "Table06_held_out_perturbation_importance")

# 7. Verify previously generated reproduction audit results --------------------
audit_stems <- c("transformer_sensitivity_reference_reproduction_audit",
  "transformer_long_ablation_S12_reproduction_audit",
  "survival_calibration_Brier_reproduction_audit",
  "statistical_uncertainty_outer_metric_reproduction_audit",
  "statistical_uncertainty_full_grid_reproduction_audit",
  "statistical_uncertainty_calibration_reproduction_audit")
audit_summary <- do.call(rbind, lapply(audit_stems, function(s) {
  a <- read_result(s, "passed")
  stopifnot(all(!is.na(a$passed)), all(a$passed))
  data.frame(audit = s, checks = nrow(a), passed = sum(a$passed))
}))
write.csv(audit_summary, file.path(audit_dir, "reproduction_audit_summary.csv"),
          row.names = FALSE)
write.csv(config, file.path(audit_dir, "bootstrap_configuration.csv"), row.names = FALSE)

# 8. Manuscript-ready figures --------------------------------------------------
pdf(file.path(figures_dir, "Figure_model_comparison_conditional_CI.pdf"),
    width = 10, height = 7)
par(mfrow = c(1, 2), mar = c(5, 12, 3, 1))
for (m in c("harrell_C", "IBS_0_to_5yr")) {
  z <- intervals[intervals$metric == m, ]; z <- z[match(ids, z$model), ]
  y <- rev(seq_len(nrow(z)))
  col <- ifelse(z$model == "14A_full_S12", "#7048A0", "#326A8D")
  plot(z$estimate, y, xlim = range(c(z$lower_95, z$upper_95)),
    ylim = c(0.5, nrow(z) + 0.5), yaxt = "n", pch = 19, col = col,
    ylab = "", xlab = if (m == "harrell_C") "Harrell's C (higher is better)"
      else "Integrated Brier score (lower is better)", main = if (m == "harrell_C")
        "Discrimination" else "Prediction error")
  axis(2, at = y, labels = z$label, las = 1, cex.axis = 0.65)
  segments(z$lower_95, y, z$upper_95, y, col = col, lwd = 1.6)
  points(z$estimate, y, pch = 19, col = col)
}
dev.off()
# Copy pre-existing aggregate figures only; no patient-level examples.
figure_names <- paste0("TCGA_KIRC_", c(
  "transformer_ablation_Harrell_C_comparison",
  "transformer_ablation_IBS_comparison",
  "transformer_sensitivity_Harrell_C_comparison",
  "transformer_sensitivity_IBS_comparison",
  "transformer_long_ablation_seed_robustness",
  "transformer_long_ablation_cross_fitted_Brier_curves",
  "survival_calibration_calibration_curves",
  "statistical_uncertainty_paired_confidence_intervals",
  "transformer_interpretability_global_importance",
  "transformer_interpretability_attention_heatmap"), ".pdf")
figure_paths <- file.path(results_dir, figure_names)
available <- file.exists(figure_paths)
if (any(available)) {
  stopifnot(all(file.copy(figure_paths[available], figures_dir)))
  input_paths <- unique(c(input_paths, figure_paths[available]))
}
write.csv(data.frame(file = figure_names, available = available),
          file.path(audit_dir, "figure_inventory.csv"), row.names = FALSE)

# 9. Reproducibility manifest and release-readiness notes -----------------------
manifest <- data.frame(file = file.path("results", basename(input_paths)),
  bytes = file.info(input_paths)$size, md5 = unname(tools::md5sum(input_paths)))
stopifnot(!anyNA(manifest$md5))
write.csv(manifest, file.path(audit_dir, "input_manifest.csv"), row.names = FALSE)
script_paths <- unique(c(list.files(project_root, pattern = "\\.R$", full.names = TRUE),
  list.files(file.path(project_root, "scripts"), pattern = "\\.R$",
             recursive = TRUE, full.names = TRUE)))
script_paths <- script_paths[grepl("^[0-9]{2}", basename(script_paths))]
if (length(script_paths)) {
  root_normal <- normalizePath(project_root, winslash = "/")
  rel <- substring(normalizePath(script_paths, winslash = "/"), nchar(root_normal) + 2L)
  write.csv(data.frame(file = rel, md5 = unname(tools::md5sum(script_paths))),
    file.path(audit_dir, "script_inventory.csv"), row.names = FALSE)
} else {
  writeLines("No numbered scripts located in project root or scripts/.",
             file.path(audit_dir, "script_inventory_missing.txt"))
}
capture.output(sessionInfo(), file = file.path(audit_dir, "sessionInfo_script20.txt"))
writeLines(c(
  "TCGA-KIRC: manuscript and reproducibility staging package",
  "Scope: retrospective, diagnosis-indexed PFI; predictor availability at diagnosis unverified.",
  "No external validation was performed. External feasibility audits remain separate.",
  "Scripts 11-14 include architectural choices informed by earlier internal results.",
  "The long-training S12 architecture and contrasts are exploratory, not confirmatory.",
  "Performance table: outer-fold means and across-fold SD; three seeds averaged within fold for Script 14.",
  "Horizon Brier CIs use patient-weighted pooled predictions; fold-mean Brier scores are separate.",
  "Bootstrap intervals condition on fitted models, fixed CV folds and censoring weights.",
  "No multiplicity adjustment; intervals are pointwise, not independent replication.",
  "Positive paired improvement follows Script 16: higher C/AUC, lower IBS/Brier or smaller calibration deviation.",
  "Perturbation importance and attention are not causal explanations or validated biomarkers.",
  "No superiority claim is justified when the paired interval includes zero.",
  "No raw data, patient identifiers, patient predictions, trained weights or patient examples copied.",
  "Before public release: review source scripts, data access terms, local paths, dependencies and licensing.",
  "Session information here documents consolidation, not all prior training environments.",
  "Source scripts/results are not changed. This is a local package, not a public release."
), file.path(stage, "README_manuscript.txt"))
outputs <- list.files(stage, recursive = TRUE, full.names = TRUE)
write.csv(data.frame(file = substring(outputs, nchar(stage) + 2L),
  bytes = file.info(outputs)$size, md5 = unname(tools::md5sum(outputs))),
  file.path(audit_dir, "output_manifest.csv"), row.names = FALSE)
writeLines("Script 20 completed; internal consolidation checks passed.",
           file.path(stage, "COMPLETE.txt"))
stopifnot(file.rename(stage, output_dir))

# 10. Final report ------------------------------------------------------------
cat("\n", paste(rep("=", 70), collapse = ""), "\n", sep = "")
cat("SCRIPT 20 COMPLETED SUCCESSFULLY\n")
cat("Patients:", cohort$total_patients, "| Events:", cohort$total_events, "\n")
cat("Models summarized:", length(ids), "| Reproduction checks:", sum(audit_summary$checks), "\n")
print(wide[, c("label", "harrell_C", "IBS_0_to_5yr")], row.names = FALSE)
cat("\nLong-training transformer versus clinical ridge Cox:\n")
print(selected[selected$contrast_id == "C3",
               c("metric", "estimate", "lower_95", "upper_95")], row.names = FALSE)
cat("\nExternal validation: NOT PERFORMED\n")
cat("Results saved in:\n", normalizePath(output_dir, winslash = "/"), "\n")
if (!all(available)) cat("Optional figures missing:", sum(!available), "\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
