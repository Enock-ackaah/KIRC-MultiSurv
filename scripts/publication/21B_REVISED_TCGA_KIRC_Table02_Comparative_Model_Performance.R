# ==============================================================================
# SCRIPT 21B: MANUSCRIPT TABLE 2 -- COMPARATIVE MODEL PERFORMANCE
# TCGA-KIRC Multimodal Transformer | Enock Kumi Ackaah
# Read-only consolidation of saved outer-fold results. No model refitting.
# ==============================================================================

# 1. PROJECT CONFIGURATION -----------------------------------------------------
options(stringsAsFactors = FALSE)
project_root <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT",
  unset = getwd())
if (!dir.exists(project_root) && dir.exists(file.path(getwd(), "results"))) {
  project_root <- getwd()
}
stopifnot(dir.exists(project_root))
project_root <- normalizePath(project_root, winslash = "/", mustWork = TRUE)
results_dir <- file.path(project_root, "results")
stopifnot(dir.exists(results_dir))

# 2. METRICS, MODEL LABELS AND INPUT HELPERS ------------------------------------
metrics <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
  "AUC_1yr", "AUC_3yr", "AUC_5yr", "Brier_1yr", "Brier_3yr", "Brier_5yr")
main_metrics <- metrics[1:6]
ids <- c("10A_clinical_ridge_cox", "10B_genomic_elastic_net_cox",
  "10C_multimodal_elastic_net_cox", "10D_survival_forest", "10E_neural_cox",
  "11_original_transformer", "13_inner_selected", "14A_full_S12",
  "14B_no_attention", "14C_clinical_only", "14D_genomic_only")
labels <- c("Clinical ridge Cox", "Genomic elastic net Cox",
  "Multimodal elastic net Cox", "Multimodal survival forest",
  "Multimodal neural Cox", "Initial anchored transformer",
  "Inner-selected transformer", "Full unanchored transformer",
  "No-attention transformer control", "Clinical-only transformer",
  "Genomic-only transformer")
stems <- c("clinical_ridge_cox", "genomic_elastic_net_cox",
  "multimodal_elastic_net_cox", "multimodal_random_survival_forest",
  "multimodal_neural_cox", "multimodal_transformer_cox")

input_paths <- character()
read_result <- function(stem, suffix, required) {
  base <- paste0("TCGA_KIRC_", stem, "_", suffix)
  p <- file.path(results_dir, paste0(base, ".csv"))
  if (!file.exists(p)) stop("Missing required result: ", p)
  d <- read.csv(p, check.names = FALSE)
  if (!nrow(d) || !all(required %in% names(d))) {
    stop("Invalid input schema: ", basename(p))
  }
  duplicate <- file.path(results_dir, paste0(base, "(1).csv"))
  if (file.exists(duplicate)) {
    alt <- read.csv(duplicate, check.names = FALSE)
    if (!isTRUE(all.equal(d, alt))) stop("Conflicting duplicate: ", duplicate)
    input_paths <<- unique(c(input_paths, duplicate))
  }
  input_paths <<- unique(c(input_paths, p))
  d
}

fold_cols <- c("outer_fold", "n_train", "train_events", "n_eval",
               "eval_events", metrics)
summary_cols <- c("metric", "mean", "SD")

# 3. VERIFY THE EXACT OUTER-FOLD COUNTS AND METRIC SUPPORT ---------------------
check_folds <- function(d, model, reference = NULL, repeated = FALSE) {
  stopifnot(
    all(d$outer_fold %in% 1:5),
    all(d$n_train + d$n_eval == 529L),
    all(d$train_events + d$eval_events == 159L),
    all(vapply(d[metrics], function(x)
      all(is.finite(x) & x >= 0 & x <= 1), logical(1)))
  )
  if (!repeated) {
    stopifnot(nrow(d) == 5L, !anyDuplicated(d$outer_fold))
  } else {
    stopifnot(nrow(d) == 15L, "seed_offset" %in% names(d),
              !anyDuplicated(d[c("outer_fold", "seed_offset")]))
    for (k in 1:5) {
      stopifnot(setequal(d$seed_offset[d$outer_fold == k],
                        c(0, 100000, 200000)))
    }
  }
  counts <- unique(d[c("outer_fold", "n_eval", "eval_events")])
  counts <- counts[order(counts$outer_fold), , drop = FALSE]
  rownames(counts) <- NULL
  stopifnot(nrow(counts) == 5L, sum(counts$n_eval) == 529L,
            sum(counts$eval_events) == 159L)
  if (!is.null(reference)) {
    if (!isTRUE(all.equal(counts, reference, check.attributes = FALSE))) {
      stop("Outer-fold patient/event counts differ for ", model)
    }
  }
  counts
}

# 4. RECALCULATE EACH SUMMARY AND COMPARE WITH THE SAVED RESULTS ---------------
reconcile <- function(d, s, id, label, stage, count_col, seeds) {
  stopifnot(nrow(d) == 5L, setequal(d$outer_fold, 1:5))
  d <- d[order(d$outer_fold), ]
  s <- s[s$metric %in% metrics, , drop = FALSE]
  stopifnot(nrow(s) == length(metrics), !anyDuplicated(s$metric),
            setequal(s$metric, metrics))
  s <- s[match(metrics, s$metric), ]
  means <- vapply(d[metrics], mean, numeric(1))
  sds <- vapply(d[metrics], sd, numeric(1))
  stopifnot(all(s[[count_col]] == 5L),
            all(is.finite(s$mean)), all(is.finite(s$SD)),
            all(abs(means - s$mean) < 1e-8),
            all(abs(sds - s$SD) < 1e-8))
  cat("Verified:", label, "| 5 folds |", seeds, "seed(s) per fold\n")
  data.frame(
    model = id, label = label, stage = stage,
    metric = metrics, n_outer_folds = 5L, seeds_per_fold = seeds,
    mean = unname(means), SD = unname(sds),
    reported = sprintf("%.4f (%.4f)", means, sds),
    estimand = if (seeds == 3L)
      "Mean of 5 fold-level seed means" else "Mean of 5 outer-fold estimates"
  )
}

# 5. PRIMARY BENCHMARKS AND ORIGINAL ANCHORED TRANSFORMER -----------------------
performance <- list()
folds <- list()
ref_counts <- NULL
for (i in seq_along(stems)) {
  d <- read_result(stems[i], "outer_performance", fold_cols)
  s <- read_result(stems[i], "performance_summary",
                   c(summary_cols, "valid_outer_folds"))
  counts <- check_folds(d, ids[i], ref_counts)
  if (is.null(ref_counts)) ref_counts <- counts
  performance[[i]] <- reconcile(d, s, ids[i], labels[i],
    if (i <= 5) "Benchmark" else "Initial transformer", "valid_outer_folds", 1L)
  folds[[i]] <- data.frame(model = ids[i], seeds_per_fold = 1L,
                          d[c("outer_fold", metrics)])
}

# 6. EXPLORATORY INNER-SELECTED TRANSFORMER ------------------------------------
d13 <- read_result("transformer_sensitivity", "outer_performance",
                   c("model", fold_cols))
s13 <- read_result("transformer_sensitivity", "performance_summary",
                   c("model", summary_cols, "n"))
d13 <- d13[d13$model == "S13_inner_selected", , drop = FALSE]
s13 <- s13[s13$model == "S13_inner_selected", , drop = FALSE]
# Script 13 did not record train_events for the inner-selected rows.
# Reconstruct only missing counts from verified patient-level fold complements.
oof_cols <- c("patient_id", "outer_fold", "PFI_time_days", "PFI_event")
baseline_oof <- read_result("clinical_ridge_cox", "out_of_fold_predictions", oof_cols)
s13_oof <- read_result("transformer_sensitivity", "out_of_fold_predictions",
                       c("model", oof_cols))
s13_oof <- s13_oof[s13_oof$model == "S13_inner_selected", , drop = FALSE]
stopifnot(nrow(baseline_oof) == 529L, nrow(s13_oof) == 529L,
          !anyNA(baseline_oof[oof_cols]), !anyNA(s13_oof[oof_cols]),
          !anyDuplicated(baseline_oof$patient_id), !anyDuplicated(s13_oof$patient_id),
          setequal(baseline_oof$patient_id, s13_oof$patient_id))
baseline_oof <- baseline_oof[match(s13_oof$patient_id, baseline_oof$patient_id), ]
stopifnot(all(s13_oof$patient_id == baseline_oof$patient_id),
          all(s13_oof$outer_fold == baseline_oof$outer_fold),
          all(s13_oof$PFI_time_days == baseline_oof$PFI_time_days),
          all(s13_oof$PFI_event == baseline_oof$PFI_event),
          all(s13_oof$outer_fold %in% 1:5), all(s13_oof$PFI_event %in% 0:1),
          sum(s13_oof$PFI_event) == 159L,
          nrow(d13) == 5L, setequal(d13$outer_fold, 1:5))
reconstructed <- vapply(d13$outer_fold, function(k) {
  test <- s13_oof$outer_fold == k
  i <- match(k, d13$outer_fold)
  stopifnot(sum(test) == d13$n_eval[i],
            sum(s13_oof$PFI_event[test]) == d13$eval_events[i],
            sum(!test) == d13$n_train[i])
  as.integer(sum(s13_oof$PFI_event[!test]))
}, integer(1))
recorded <- !is.na(d13$train_events)
stopifnot(all(d13$train_events[recorded] == reconstructed[recorded]))
d13$train_events[!recorded] <- reconstructed[!recorded]
cat("S13: verified patient-level outer-fold alignment; recovered train_events for",
    sum(!recorded), "folds.\n")
invisible(check_folds(d13, ids[7], ref_counts))
performance[[7]] <- reconcile(d13, s13, ids[7], labels[7], "Exploratory",
                              "n", 1L)
folds[[7]] <- data.frame(model = ids[7], seeds_per_fold = 1L,
                        d13[c("outer_fold", metrics)])

# 7. LONG-TRAINING ARCHITECTURES: AVERAGE SEEDS WITHIN EACH OUTER FOLD ----------
d14 <- read_result("transformer_long_ablation", "outer_performance",
                   c("variant", "seed_offset", fold_cols))
s14 <- read_result("transformer_long_ablation", "performance_summary",
                   c("model", "analysis", "valid_folds", summary_cols))
for (i in 8:11) {
  x <- d14[d14$variant == ids[i], , drop = FALSE]
  invisible(check_folds(x, ids[i], ref_counts, repeated = TRUE))
  fold_mean <- aggregate(x[metrics],
    by = list(outer_fold = x$outer_fold), FUN = mean)
  s <- s14[s14$model == ids[i] & s14$analysis == "seed_mean", , drop = FALSE]
  performance[[i]] <- reconcile(fold_mean, s, ids[i], labels[i],
                                "Exploratory", "valid_folds", 3L)
  folds[[i]] <- data.frame(model = ids[i], seeds_per_fold = 3L, fold_mean)
}

# 8. CREATE FULL AND MANUSCRIPT-SELECTED TABLES --------------------------------
table_long <- do.call(rbind, performance)
fold_audit <- do.call(rbind, folds)
rownames(table_long) <- rownames(fold_audit) <- NULL
stopifnot(nrow(table_long) == 11L * length(metrics),
          nrow(fold_audit) == 55L,
          !anyDuplicated(table_long[c("model", "metric")]))
table_wide <- data.frame(model = ids, label = labels,
  stage = c(rep("Benchmark", 5), "Initial transformer", rep("Exploratory", 5)))
for (m in metrics) {
  x <- table_long[table_long$metric == m, ]
  table_wide[[m]] <- x$reported[match(ids, x$model)]
}
table_main <- table_wide[c("model", "label", "stage", main_metrics)]

# 9. GENERATE LATEX TABLE (MEAN ON FIRST LINE, SD ON SECOND) -------------------
latex_cell <- function(model, metric) {
  x <- table_long[table_long$model == model & table_long$metric == metric, ]
  stopifnot(nrow(x) == 1L)
  sprintf("\\shortstack{%.4f\\\\(%.4f)}", x$mean, x$SD)
}
latex_rows <- character()
for (i in seq_along(ids)) {
  if (i == 1L) latex_rows <- c(latex_rows,
    "\\multicolumn{7}{l}{\\textbf{Primary comparison}} \\\\")
  if (i == 7L) latex_rows <- c(latex_rows, "\\midrule",
    "\\multicolumn{7}{l}{\\textbf{Exploratory follow-up}} \\\\")
  cells <- vapply(main_metrics, function(m) latex_cell(ids[i], m), character(1))
  latex_rows <- c(latex_rows, paste0(
    labels[i], " & ", paste(cells, collapse = " & "), " \\\\"))
}
latex_table <- c(
  "\\begin{table}[htbp]", "\\centering",
  "\\caption{Comparative survival prediction performance across five outer folds.}",
  "\\label{tab:model_performance}",
  "\\begingroup", "\\scriptsize", "\\setlength{\\tabcolsep}{3pt}",
  "\\begin{tabular}{l*{6}{c}}", "\\toprule",
  paste0("Model & \\shortstack{Harrell\\\\$C$} & ",
         "\\shortstack{IPCW $C$\\\\5 years} & \\shortstack{IBS\\\\0--5 years} & ",
         "\\shortstack{AUC\\\\1 year} & \\shortstack{AUC\\\\3 years} & ",
         "\\shortstack{AUC\\\\5 years} \\\\"),
  "\\midrule", latex_rows, "\\bottomrule", "\\end{tabular}", "\\endgroup",
  "\\par\\smallskip", "\\begin{minipage}{0.98\\linewidth}\\footnotesize",
  "Values are unweighted outer-fold means (across-fold standard deviations).",
  "For the four long-training architectures, results are averaged across three seeds within each fold before summarizing five folds.",
  "The exploratory follow-up reused the original outer folds; it is not independent validation.",
  "Higher concordance and AUC and lower IBS are favorable.",
  "IPCW, inverse probability of censoring weighting; IBS, integrated Brier score;",
  "AUC, time-dependent area under the receiver operating characteristic curve.",
  "\\end{minipage}", "\\end{table}"
)

# 10. SAVE TABLES, VALIDATION AUDITS AND REPRODUCIBILITY INFORMATION -------------
output_dir <- file.path(results_dir, "manuscript", "Table02",
                        format(Sys.time(), "%Y%m%d_%H%M%S"))
if (dir.exists(output_dir)) stop("Output directory already exists; run again.")
dir.create(output_dir, recursive = TRUE)
save_csv <- function(x, name) {
  write.csv(x, file.path(output_dir, paste0(name, ".csv")),
            row.names = FALSE, na = "")
}
save_csv(table_main, "Table02_Comparative_Model_Performance")
save_csv(table_wide, "Table02_All_Performance_Metrics")
save_csv(table_long, "Table02_Performance_Mean_SD_Long")
save_csv(fold_audit, "Table02_Outer_Fold_Metric_Audit")
save_csv(ref_counts, "Table02_Outer_Fold_Counts")
save_csv(data.frame(file = basename(input_paths),
                    md5 = unname(tools::md5sum(input_paths))),
         "Table02_Input_Manifest")
writeLines(latex_table, file.path(output_dir, "Table02_Comparative_Model_Performance.tex"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "Table02_sessionInfo.txt"))

# 11. CONSOLE REPORT ----------------------------------------------------------
cat("\n============================================================\n")
cat("TABLE 2: COMPARATIVE MODEL PERFORMANCE\n")
cat("============================================================\n")
print(table_main[c("label", "harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr")],
      row.names = FALSE)
cat("\nAll 11 models and 9 metrics reconciled with saved summaries.\n")
cat("All results evaluated on 5 outer folds; 529 patients, 159 PFI events.\n")
cat("Long-training metrics averaged over 3 seeds within each fold.\n")
cat("No model refitting or external inference performed.\n")
cat("\nResults saved in:\n", normalizePath(output_dir, winslash = "/"), "\n")
print(list.files(output_dir))
