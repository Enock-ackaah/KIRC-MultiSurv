# ==============================================================================
# SCRIPT 21C: MANUSCRIPT TABLE 3 -- ABLATION STUDIES
# TCGA-KIRC Multimodal Transformer | Enock Kumi Ackaah
# Reuse saved Scripts 12 and 14 results; no fitting or external inference.
# ==============================================================================
options(stringsAsFactors = FALSE)
root <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT",
  unset = getwd())
if (!dir.exists(root) && dir.exists(file.path(getwd(), "results"))) root <- getwd()
stopifnot(dir.exists(root))
results_dir <- file.path(normalizePath(root, winslash = "/"), "results")
stopifnot(dir.exists(results_dir))

# 1. INPUTS AND PERFORMANCE METRICS --------------------------------------------
metrics <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
  "AUC_1yr", "AUC_3yr", "AUC_5yr", "Brier_1yr", "Brier_3yr", "Brier_5yr")
is_error <- metrics %in% c("IBS_0_to_5yr", "Brier_1yr", "Brier_3yr", "Brier_5yr")
ids12 <- c("11_full_transformer", "12A_no_attention", "12B_no_anchor",
  "12C_clinical_only", "12D1_genomic_with_anchor", "12D2_genomic_only")
labels12 <- c("Full anchored transformer", "No attention", "No clinical anchor",
  "Clinical tokens only", "Genomic tokens + clinical anchor", "Genomic only")
ids14 <- c("14A_full_S12", "14B_no_attention", "14C_clinical_only", "14D_genomic_only")
labels14 <- c("Full unanchored transformer", "No attention", "Clinical only", "Genomic only")
flags <- c("attention", "clinical_tokens", "genomic_tokens", "anchor")
counts <- c("outer_fold", "n_train", "train_events", "n_eval", "eval_events")
oof_cols <- c("patient_id", "outer_fold", "PFI_time_days", "PFI_event")
input_paths <- character()
rd <- function(stem, suffix, required) {
  base <- paste0("TCGA_KIRC_", stem, "_", suffix)
  p <- file.path(results_dir, paste0(base, ".csv"))
  if (!file.exists(p)) stop("Missing input: ", p)
  x <- read.csv(p, check.names = FALSE)
  stopifnot(nrow(x) > 0L, all(required %in% names(x)))
  dup <- file.path(results_dir, paste0(base, "(1).csv"))
  if (file.exists(dup)) {
    stopifnot(isTRUE(all.equal(x, read.csv(dup, check.names = FALSE))))
    input_paths <<- unique(c(input_paths, dup))
  }
  input_paths <<- unique(c(input_paths, p))
  x
}

base <- rd("clinical_ridge_cox", "out_of_fold_predictions", oof_cols)
d12 <- rd("transformer_ablation", "outer_performance",
          c("variant", "analysis", flags, counts, metrics))
s12 <- rd("transformer_ablation", "performance_summary",
          c("variant", "analysis", "metric", "valid_outer_folds", "mean", "SD"))
p12 <- rd("transformer_ablation", "paired_comparison_summary",
          c("variant", "analysis", "metric", "valid_folds", "mean_full_advantage",
            "SD", "full_better_folds", "ablated_better_folds", "ties"))
o12 <- rd("transformer_ablation", "out_of_fold_predictions",
          c("variant", "analysis", oof_cols))
des12 <- rd("transformer_ablation", "design", c("variant", flags))
d14 <- rd("transformer_long_ablation", "outer_performance",
          c("variant", "seed_offset", flags, counts, metrics))
s14 <- rd("transformer_long_ablation", "performance_summary",
          c("model", "analysis", "metric", "valid_folds", "mean", "SD"))
p14 <- rd("transformer_long_ablation", "paired_comparison_summary",
          c("variant", "baseline", "analysis", "metric", "valid_folds",
            "mean_improvement", "SD", "better_folds", "worse_folds", "ties"))
o14 <- rd("transformer_long_ablation", "out_of_fold_predictions",
          c("variant", "seed_offset", oof_cols))
des14 <- rd("transformer_long_ablation", "design",
            c("variant", "outer_fold", "seed_offset", flags, "epochs"))
stopifnot(nrow(base) == 529L, !anyNA(base[oof_cols]),
          !anyDuplicated(base$patient_id),
          all(base$outer_fold %in% 1:5), all(base$PFI_event %in% 0:1),
          all(is.finite(base$PFI_time_days) & base$PFI_time_days > 0),
          sum(base$PFI_event) == 159L)

# 2. VERIFY PATIENT ALIGNMENT, FOLD COUNTS AND ARCHITECTURE ----------------------
verify_oof <- function(x) {
  stopifnot(nrow(x) == 529L, !anyNA(x[oof_cols]),
            !anyDuplicated(x$patient_id), setequal(x$patient_id, base$patient_id))
  b <- base[match(x$patient_id, base$patient_id), ]
  for (nm in oof_cols) stopifnot(all(x[[nm]] == b[[nm]]))
}
verify_folds <- function(x, seeds) {
  stopifnot(nrow(x) == 5L * seeds, all(x$outer_fold %in% 1:5),
            all(vapply(x[metrics], function(z)
              all(is.finite(z) & z >= 0 & z <= 1), logical(1))))
  if (seeds == 1L) stopifnot(!anyDuplicated(x$outer_fold))
  if (seeds == 3L) {
    stopifnot(!anyDuplicated(x[c("outer_fold", "seed_offset")]))
    for (k in 1:5) stopifnot(setequal(x$seed_offset[x$outer_fold == k],
                                       c(0, 100000, 200000)))
  }
  for (i in seq_len(nrow(x))) {
    test <- base$outer_fold == x$outer_fold[i]
    stopifnot(x$n_eval[i] == sum(test), x$n_train[i] == sum(!test),
              x$eval_events[i] == sum(base$PFI_event[test]),
              x$train_events[i] == sum(base$PFI_event[!test]))
  }
}

key <- function(x, cols) do.call(paste, c(x[cols], sep = "|"))
stopifnot(nrow(d12) == 55L, nrow(o12) == 5819L,
          nrow(des12) == 5L, !anyDuplicated(des12$variant),
          setequal(des12$variant, ids12[-1]),
          nrow(d14) == 60L, nrow(o14) == 6348L, nrow(des14) == 60L)
k14 <- c("variant", "outer_fold", "seed_offset")
stopifnot(!anyDuplicated(key(des14, k14)), !anyDuplicated(key(d14, k14)),
          setequal(key(des14, k14), key(d14, k14)))
z14 <- des14[match(key(d14, k14), key(des14, k14)), ]
for (f in flags) stopifnot(all(d14[[f]] == z14[[f]]))
stopifnot(all(z14$epochs == 200L), all(d14$epochs == 200L), !any(d14$anchor))

# 3. RECONCILE MEAN / SD AGAINST THE ORIGINAL SUMMARIES ------------------------
rows <- list()
fold_rows <- list()
pair_rows <- list()
add_model <- function(x, s, panel, variant, analysis, label, seeds, count_col, design) {
  x <- x[order(x$outer_fold), ]
  stopifnot(nrow(x) == 5L, setequal(x$outer_fold, 1:5))
  s <- s[s$metric %in% metrics, , drop = FALSE]
  stopifnot(nrow(s) == length(metrics), !anyDuplicated(s$metric),
            setequal(s$metric, metrics))
  s <- s[match(metrics, s$metric), ]
  mu <- vapply(x[metrics], mean, numeric(1))
  SD <- vapply(x[metrics], sd, numeric(1))
  stopifnot(all(s[[count_col]] == 5L), all(is.finite(s$mean)), all(is.finite(s$SD)),
            all(abs(mu - s$mean) < 1e-8), all(abs(SD - s$SD) < 1e-8))
  rows[[length(rows) + 1L]] <<- data.frame(panel, variant, analysis, label,
    n_folds = 5L, seeds_per_fold = seeds,
    attention = design$attention, clinical_tokens = design$clinical_tokens,
    genomic_tokens = design$genomic_tokens, clinical_anchor = design$anchor,
    metric = metrics, mean = unname(mu), SD = unname(SD),
    reported = sprintf("%.4f (%.4f)", mu, SD))
  fold_rows[[length(fold_rows) + 1L]] <<- data.frame(panel, variant, analysis,
    seeds_per_fold = seeds, x[c("outer_fold", metrics)])
  cat("Verified:", panel, "|", label, "|", analysis, "\n")
  x
}

# 4. PAIRED DIFFERENCES: POSITIVE VALUES FAVOR THE FULL MODEL -----------------
add_pair <- function(full, ablated, s, panel, variant, analysis, reference, reversed) {
  full <- full[order(full$outer_fold), ]
  ablated <- ablated[order(ablated$outer_fold), ]
  stopifnot(all(full$outer_fold == ablated$outer_fold))
  dif <- full[metrics] - ablated[metrics]
  dif[is_error] <- -dif[is_error]
  mu <- vapply(dif, mean, numeric(1))
  SD <- vapply(dif, sd, numeric(1))
  wins <- vapply(dif, function(x) sum(x > 1e-10), integer(1))
  losses <- vapply(dif, function(x) sum(x < -1e-10), integer(1))
  ties <- vapply(dif, function(x) sum(abs(x) <= 1e-10), integer(1))
  s <- s[s$metric %in% metrics, , drop = FALSE]
  stopifnot(nrow(s) == length(metrics), !anyDuplicated(s$metric),
            setequal(s$metric, metrics))
  s <- s[match(metrics, s$metric), ]
  if (reversed) {
    stored <- -s$mean_improvement
    stored_wins <- s$worse_folds
    stored_losses <- s$better_folds
  } else {
    stored <- s$mean_full_advantage
    stored_wins <- s$full_better_folds
    stored_losses <- s$ablated_better_folds
  }
  stopifnot(all(s$valid_folds == 5L), all(abs(mu - stored) < 1e-8),
            all(abs(SD - s$SD) < 1e-8),
            all(wins == stored_wins), all(losses == stored_losses),
            all(ties == s$ties))
  pair_rows[[length(pair_rows) + 1L]] <<- data.frame(panel, variant, analysis,
    reference, metric = metrics, n_folds = 5L, mean_full_advantage = unname(mu),
    SD = unname(SD), full_better_folds = unname(wins),
    ablated_better_folds = unname(losses), ties = unname(ties))
}

# 5. SCRIPT 12: ORIGINAL ANCHORED REFERENCE -----------------------------------
panel_a <- "A. Original anchored - matched configuration"
panel_b <- "B. Original anchored - separately retuned"
panel_c <- "C. Unanchored long training - three seeds"
full12 <- d12[d12$variant == ids12[1] & d12$analysis == "reference", ]
verify_folds(full12, 1L)
verify_oof(o12[o12$variant == ids12[1] & o12$analysis == "reference", ])
stopifnot(all(as.matrix(full12[flags])))
full12 <- add_model(full12,
  s12[s12$variant == ids12[1] & s12$analysis == "reference", ],
  panel_a, ids12[1], "reference", labels12[1], 1L, "valid_outer_folds",
  full12[1, flags, drop = FALSE])

# 6. SCRIPT 12: MATCHED CONFIGURATION AND RETUNED ABLATIONS --------------------
for (analysis in c("matched_config", "retuned")) {
  panel <- if (analysis == "matched_config") panel_a else panel_b
  for (i in 2:6) {
    id <- ids12[i]
    x <- d12[d12$variant == id & d12$analysis == analysis, ]
    verify_folds(x, 1L)
    verify_oof(o12[o12$variant == id & o12$analysis == analysis, ])
    design <- des12[des12$variant == id, , drop = FALSE]
    stopifnot(nrow(design) == 1L)
    for (f in flags) stopifnot(all(x[[f]] == design[[f]]))
    x <- add_model(x, s12[s12$variant == id & s12$analysis == analysis, ],
      panel, id, analysis, labels12[i], 1L, "valid_outer_folds", design)
    add_pair(full12, x, p12[p12$variant == id & p12$analysis == analysis, ],
      panel, id, analysis, ids12[1], reversed = FALSE)
  }
}

# 7. SCRIPT 14: AVERAGE THREE SEEDS WITHIN EACH FOLD ---------------------------
long_folds <- list()
for (i in seq_along(ids14)) {
  id <- ids14[i]
  x <- d14[d14$variant == id, ]
  verify_folds(x, 3L)
  for (seed in c(0, 100000, 200000)) {
    verify_oof(o14[o14$variant == id & o14$seed_offset == seed, ])
  }
  design <- unique(x[flags])
  stopifnot(nrow(design) == 1L, !design$anchor)
  fm <- aggregate(x[metrics], by = list(outer_fold = x$outer_fold), FUN = mean)
  long_folds[[id]] <- add_model(fm,
    s14[s14$model == id & s14$analysis == "seed_mean", ],
    panel_c, id, "seed_mean", labels14[i], 3L, "valid_folds", design)
}
for (id in ids14[-1]) {
  add_pair(long_folds[[ids14[1]]], long_folds[[id]],
    p14[p14$variant == id & p14$baseline == ids14[1] & p14$analysis == "seed_mean", ],
    panel_c, id, "seed_mean", ids14[1], reversed = TRUE)
}

# 8. CONSTRUCT MAIN TABLE AND AUDIT TABLES ------------------------------------
perf <- do.call(rbind, rows)
pair <- do.call(rbind, pair_rows)
fold_audit <- do.call(rbind, fold_rows)
rownames(perf) <- rownames(pair) <- rownames(fold_audit) <- NULL
stopifnot(nrow(perf) == 15L * length(metrics),
          nrow(pair) == 13L * length(metrics), nrow(fold_audit) == 75L,
          !anyDuplicated(perf[c("variant", "analysis", "metric")]),
          !anyDuplicated(pair[c("variant", "analysis", "metric")]))

main <- unique(perf[c("panel", "variant", "analysis", "label", "attention",
                       "clinical_tokens", "genomic_tokens", "clinical_anchor")])
for (m in c("harrell_C", "IBS_0_to_5yr")) {
  sel <- perf[perf$metric == m, ]
  j <- match(key(main, c("variant", "analysis")), key(sel, c("variant", "analysis")))
  stopifnot(!anyNA(j))
  main[[m]] <- sel$reported[j]
  cp <- pair[pair$metric == m, ]
  j <- match(key(main, c("variant", "analysis")), key(cp, c("variant", "analysis")))
  stopifnot(sum(is.na(j)) == 2L) # two reference models
  main[[paste0("full_advantage_", m)]] <- cp$mean_full_advantage[j]
}
# Retuned variants share the original anchored reference in Panel A.

# 9. CREATE LATEX TABLE -------------------------------------------------------
delta <- function(x) if (is.na(x)) "--" else sprintf("%+.5f", x)
latex_rows <- character()
last <- ""
for (i in seq_len(nrow(main))) {
  if (main$panel[i] != last) {
    if (i > 1L) latex_rows <- c(latex_rows, "\\midrule")
    latex_rows <- c(latex_rows,
      sprintf("\\multicolumn{5}{l}{\\textbf{%s}} \\\\", main$panel[i]))
    last <- main$panel[i]
  }
  latex_rows <- c(latex_rows, paste0(main$label[i], " & ", main$harrell_C[i],
    " & ", main$IBS_0_to_5yr[i], " & ", delta(main$full_advantage_harrell_C[i]),
    " & ", delta(main$full_advantage_IBS_0_to_5yr[i]), " \\\\"))
}
tex <- c("\\begin{table}[htbp]", "\\centering",
  "\\caption{Ablation studies under the initial anchored and exploratory unanchored training regimes.}",
  "\\label{tab:ablation_studies}", "\\begingroup\\small",
  "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{lcccc}", "\\toprule",
  "Configuration & Harrell $C$ & IBS & $\\Delta C$ & $\\Delta$IBS \\\\",
  "\\midrule", latex_rows, "\\bottomrule", "\\end{tabular}", "\\endgroup",
  "\\par\\smallskip\\begin{minipage}{0.98\\linewidth}\\footnotesize",
  "Values are outer-fold means (SD). Panels A and B use the same full anchored reference.",
  "Panel C averages metrics across three fixed seeds within each outer fold before summarizing five folds.",
  "Differences are paired fold means: $\\Delta C=C_{full}-C_{ablated}$;",
  "$\\Delta$IBS $=IBS_{ablated}-IBS_{full}$. Positive differences favor the corresponding full model.",
  "The genomic-tokens-plus-clinical-anchor configuration still uses clinical information.",
  "The follow-up analyses reused the original outer folds; differences are descriptive, not independent validation.",
  "IBS, integrated Brier score over 0--5 years.", "\\end{minipage}", "\\end{table}")

# 10. SAVE ALL OUTPUTS --------------------------------------------------------
output_dir <- file.path(results_dir, "manuscript", "Table03",
                       format(Sys.time(), "%Y%m%d_%H%M%S"))
if (dir.exists(output_dir)) stop("Output directory exists; run again.")
dir.create(output_dir, recursive = TRUE)
save_csv <- function(x, name) write.csv(x,
  file.path(output_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
save_csv(main, "Table03_Ablation_Studies")
save_csv(perf, "Table03_Ablation_Performance_Long")
save_csv(pair, "Table03_Paired_Full_Advantage")
save_csv(fold_audit, "Table03_Outer_Fold_Metric_Audit")
save_csv(data.frame(file = basename(input_paths), md5 = unname(tools::md5sum(input_paths))),
         "Table03_Input_Manifest")
writeLines(tex, file.path(output_dir, "Table03_Ablation_Studies.tex"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "Table03_sessionInfo.txt"))
cat("\n============================================================\nTABLE 3: ABLATION STUDIES\n")
print(main[c("panel", "label", "harrell_C", "IBS_0_to_5yr",
             "full_advantage_harrell_C", "full_advantage_IBS_0_to_5yr")], row.names = FALSE)
cat("\n15 configurations, 135 performance summaries, 117 paired differences verified.\n")
cat("No model refitting. Saved in:\n", normalizePath(output_dir, winslash = "/"), "\n")
print(list.files(output_dir))
cat("\nSCRIPT 21C COMPLETED SUCCESSFULLY\n")
