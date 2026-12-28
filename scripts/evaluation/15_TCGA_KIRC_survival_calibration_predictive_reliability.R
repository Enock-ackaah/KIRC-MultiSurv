# =============================================================================
# SCRIPT 15: TCGA-KIRC SURVIVAL CALIBRATION AND PREDICTIVE RELIABILITY
# Retrospective diagnosis-indexed progression-free interval (PFI)
# Frozen outer-fold predictions; no model retraining, tuning or recalibration.
# =============================================================================

# 1. Setup --------------------------------------------------------------------
rm(list = ls())
options(stringsAsFactors = FALSE)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
results_dir <- file.path(project_root, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("survival", quietly = TRUE))
  stop("Install survival using install.packages('survival').")
library(survival)
library(splines)

prefix <- "TCGA_KIRC_survival_calibration_"
horizons <- c(365, 1095, 1825)
horizon_labels <- c("1yr", "3yr", "5yr")
min_G <- 0.05
eps <- 1e-6
tol <- 1e-7
n_groups <- 5L
spline_df <- 3L
seed_offsets <- c(0L, 100000L, 200000L)

read_result <- function(stem, suffix = "out_of_fold_predictions") {
  f <- file.path(results_dir, paste0("TCGA_KIRC_", stem, "_", suffix, ".csv"))
  if (!file.exists(f)) stop("Missing required input: ", f)
  read.csv(f, check.names = FALSE)
}
write_result <- function(x, suffix) {
  write.csv(x, file.path(results_dir, paste0(prefix, suffix, ".csv")),
            row.names = FALSE, na = "")
}
bind <- function(x) do.call(rbind, x)
need <- function(d, cols) {
  if (!all(cols %in% names(d))) stop("Missing columns: ",
                                    paste(setdiff(cols, names(d)), collapse = ", "))
}

# 2. Frozen cohort and outer partitions ---------------------------------------
cohort_path <- file.path(results_dir, "TCGA_KIRC_legacy_procurement_audit_529.csv")
partition_path <- file.path(project_root, "data", "experimental_design",
                            "TCGA_KIRC_nested_cv_partitions.rds")
cohort <- read.csv(cohort_path)
core <- c("patient_id", "PFI_time_days", "PFI_event")
need(cohort, core)
cohort <- cohort[, core]
cohort$patient_id <- as.character(cohort$patient_id)
cohort$PFI_event <- as.integer(cohort$PFI_event)
cohort$PFI_time_days <- as.numeric(cohort$PFI_time_days)
stopifnot(nrow(cohort) == 529L, !anyDuplicated(cohort$patient_id),
          !anyNA(cohort), all(is.finite(cohort$PFI_time_days)),
          all(cohort$PFI_time_days > 0), all(cohort$PFI_event %in% 0:1),
          sum(cohort$PFI_event) == 159L)
parts <- readRDS(partition_path)
stopifnot(length(parts) == 5L)
test_ids <- lapply(parts, function(p) as.character(p$test_ids))
all_ids <- unlist(test_ids, use.names = FALSE)
stopifnot(length(all_ids) == 529L, !anyDuplicated(all_ids),
          setequal(all_ids, cohort$patient_id))
cohort$outer_fold <- rep(NA_integer_, nrow(cohort))
for (k in 1:5) {
  cohort$outer_fold[match(test_ids[[k]], cohort$patient_id)] <- k
  dev <- as.character(parts[[k]]$development_ids)
  stopifnot(length(dev) > 0L, !anyDuplicated(dev),
            setequal(dev, setdiff(cohort$patient_id, test_ids[[k]])))
}
stopifnot(!anyNA(cohort$outer_fold))

# 3. Register and audit all fixed held-out predictions ------------------------
base_stems <- c(
  "clinical_ridge_cox", "genomic_elastic_net_cox",
  "multimodal_elastic_net_cox", "multimodal_random_survival_forest",
  "multimodal_neural_cox", "multimodal_transformer_cox")
base_names <- c(
  "10A_clinical_ridge_cox", "10B_genomic_elastic_net_cox",
  "10C_multimodal_elastic_net_cox", "10D_survival_forest",
  "10E_neural_cox", "11_original_transformer")
variants <- c("14A_full_S12", "14B_no_attention",
              "14C_clinical_only", "14D_genomic_only")
labels <- c("Clinical Ridge Cox", "Genomic elastic net Cox",
            "Multimodal elastic net Cox", "Survival forest",
            "Neural Cox", "Original transformer",
            "S13 inner-selected transformer", "Full multimodal",
            "Without attention", "Clinical only", "Genomic only")
model_order <- c(base_names, "13_inner_selected", variants)
names(labels) <- model_order
surv_cols <- paste0("survival_", horizon_labels)
risk_cols <- paste0("risk_", horizon_labels)

# Normalize schema; never re-estimate the held-out probabilities.
standardize <- function(d, model, family, offset = 0L) {
  need(d, c(core, "outer_fold", surv_cols))
  stopifnot(nrow(d) == 529L, !anyDuplicated(d$patient_id),
            setequal(d$patient_id, cohort$patient_id))
  d <- d[match(cohort$patient_id, d$patient_id), , drop = FALSE]
  stopifnot(all(d$PFI_time_days == cohort$PFI_time_days),
            all(d$PFI_event == cohort$PFI_event),
            all(d$outer_fold == cohort$outer_fold))
  S <- as.matrix(d[, surv_cols])
  stopifnot(all(is.finite(S)), all(S >= 0 & S <= 1),
            all(S[, 1] + tol >= S[, 2]),
            all(S[, 2] + tol >= S[, 3]))
  if (all(risk_cols %in% names(d)))
    stopifnot(max(abs(as.matrix(d[, risk_cols]) + S - 1)) < tol)
  x <- d[, c(core, "outer_fold", surv_cols)]
  x[, risk_cols] <- 1 - S
  x$model <- model
  x$family <- family
  x$seed_offset <- as.integer(offset)
  x
}
pred_list <- list()
input_files <- c(cohort_path, partition_path)
for (i in seq_along(base_stems)) {
  st <- base_stems[i]
  pred_list[[base_names[i]]] <- standardize(read_result(st), base_names[i], "fixed")
  input_files <- c(input_files, file.path(results_dir,
                    paste0("TCGA_KIRC_", st, "_out_of_fold_predictions.csv")))
}
s13 <- read_result("transformer_sensitivity")
need(s13, c("model", "run", "seed_offset"))
s13 <- s13[s13$model == "S13_inner_selected" & s13$run == "inner_selected" &
             s13$seed_offset == 0L, ]
pred_list[["13_inner_selected"]] <- standardize(s13, "13_inner_selected", "fixed")
input_files <- c(input_files, file.path(results_dir,
                "TCGA_KIRC_transformer_sensitivity_out_of_fold_predictions.csv"))
s14 <- read_result("transformer_long_ablation")
need(s14, c("variant", "seed_offset"))
stopifnot(nrow(s14) == 529L * 4L * 3L,
          setequal(s14$variant, variants),
          setequal(s14$seed_offset, seed_offsets))
for (v in variants) for (s in seed_offsets) {
  z <- s14[s14$variant == v & s14$seed_offset == s, ]
  pred_list[[paste(v, s, sep = "|")]] <- standardize(z, v, "long_ablation", s)
}
input_files <- c(input_files, file.path(results_dir,
                 "TCGA_KIRC_transformer_long_ablation_out_of_fold_predictions.csv"))
pred <- bind(pred_list)
rownames(pred) <- NULL
stopifnot(length(pred_list) == 19L, nrow(pred) == 10051L,
          !anyDuplicated(pred[, c("model", "seed_offset", "patient_id")]))
audit <- bind(lapply(pred_list, function(d) data.frame(
  model = d$model[1], family = d$family[1], seed_offset = d$seed_offset[1],
  n_patients = nrow(d), n_events = sum(d$PFI_event),
  cohort_alignment = TRUE, fold_alignment = TRUE,
  probabilities_valid = TRUE, survival_monotone = TRUE)))
write_result(audit, "prediction_audit")

# 4. Reconstruct training-fold censoring distributions ------------------------
# Cases: observed PFI event at or before horizon t -> 1 / G(T-).
# Controls: observed time strictly after t -> 1 / G(t).
# Censored at/before t: zero weight; horizon outcome unknown.
# Exactly the same conventions and minimum G as Scripts 10A-14.
step_value <- function(times, values, at, initial = 1, left = FALSE) {
  i <- vapply(at, function(t) {
    if (left) sum(times < t) else sum(times <= t)
  }, numeric(1))
  c(initial, values)[i + 1L]
}
get_G <- function(fit, at, left = FALSE) {
  step_value(fit$time, fit$surv, at, initial = 1, left = left)
}
km_risk <- function(d, t) {
  if (!nrow(d) || max(d$PFI_time_days) < t) return(NA_real_)
  fit <- survfit(Surv(PFI_time_days, PFI_event) ~ 1, data = d)
  1 - step_value(fit$time, fit$surv, t)
}
censor_fits <- vector("list", 5L)
weights_list <- list()
support_list <- list()
for (k in 1:5) {
  tr <- cohort[cohort$outer_fold != k, ]
  te <- cohort[cohort$outer_fold == k, ]
  cf <- survfit(Surv(PFI_time_days, 1L - PFI_event) ~ 1, data = tr)
  censor_fits[[k]] <- cf
  for (t in horizons) {
    cases <- te$PFI_event == 1L & te$PFI_time_days <= t
    controls <- te$PFI_time_days > t
    g_t <- get_G(cf, t)
    g_case <- get_G(cf, te$PFI_time_days[cases], left = TRUE)
    supported <- t <= max(tr$PFI_time_days) &&
      is.finite(g_t) && g_t >= min_G &&
      all(is.finite(g_case) & g_case >= min_G)
    if (!supported) stop("Unsupported censoring horizon: fold ", k, " time ", t)
    w <- numeric(nrow(te))
    y <- rep(NA_integer_, nrow(te))
    w[cases] <- 1 / g_case
    w[controls] <- 1 / g_t
    y[cases] <- 1L
    y[controls] <- 0L
    weights_list[[length(weights_list) + 1L]] <- data.frame(
      patient_id = te$patient_id, outer_fold = k, time_days = t,
      horizon_outcome = y, IPCW = w)
    support_list[[length(support_list) + 1L]] <- data.frame(
      outer_fold = k, time_days = t, n_train = nrow(tr),
      n_eval = nrow(te), cases = sum(cases), controls = sum(controls),
      censored_before_or_at_t = sum(!cases & !controls),
      G_training_t = g_t,
      min_G_cases = if (length(g_case)) min(g_case) else NA_real_,
      max_IPCW = max(w), sum_IPCW = sum(w),
      effective_n = sum(w)^2 / sum(w^2), supported = supported)
  }
}
weights <- bind(weights_list)
support <- bind(support_list)
stopifnot(nrow(weights) == 529L * 3L,
          !anyDuplicated(weights[, c("patient_id", "time_days")]),
          all(is.finite(weights$IPCW)), all(weights$IPCW >= 0),
          all(is.na(weights$horizon_outcome) == (weights$IPCW == 0)))
write_result(weights, "patient_IPCW")
write_result(support, "censoring_support")

# 5. Patient-horizon evaluation table -----------------------------------------
# Risk = 1 - predicted PFI survival. All models share weights and outcomes.
long_list <- list()
for (d in pred_list) for (j in seq_along(horizons)) {
  t <- horizons[j]
  z <- weights[weights$time_days == t, ]
  z <- z[match(d$patient_id, z$patient_id), ]
  stopifnot(all(z$outer_fold == d$outer_fold))
  x <- d[, c(core, "outer_fold", "model", "family", "seed_offset")]
  x$time_days <- t
  x$horizon <- horizon_labels[j]
  x$predicted_risk <- d[[risk_cols[j]]]
  x$predicted_survival <- d[[surv_cols[j]]]
  x$horizon_outcome <- z$horizon_outcome
  x$IPCW <- z$IPCW
  x$Brier_contribution <- 0
  known <- x$IPCW > 0
  x$Brier_contribution[known] <- x$IPCW[known] *
    (x$horizon_outcome[known] - x$predicted_risk[known])^2
  long_list[[length(long_list) + 1L]] <- x
}
long <- bind(long_list)
stopifnot(nrow(long) == 19L * 529L * 3L,
          !anyDuplicated(long[, c("model", "seed_offset", "patient_id", "time_days")]))
write_result(long, "patient_horizon_predictions")

# 6. Audit IPCW against original Brier contributions --------------------------
# For Scripts 10A-11, compare original patient contributions directly.
# Script 14: compare its time-grid survival file at the three horizons.
brier_audit <- list()
check_Brier <- function(x, original, model, offset, t) {
  stopifnot(length(original) == nrow(x), all(is.finite(original)))
  err <- max(abs(x$Brier_contribution - original))
  data.frame(model = model, seed_offset = offset, time_days = t,
             n_patients = nrow(x), max_abs_difference = err, passed = err < tol)
}
for (i in seq_along(base_stems)) {
  d <- read_result(base_stems[i])
  for (j in seq_along(horizons)) {
    x <- long[long$model == base_names[i] & long$time_days == horizons[j], ]
    d2 <- d[match(x$patient_id, d$patient_id), ]
    nm <- paste0("IPCW_Brier_contribution_", horizon_labels[j])
    need(d2, nm)
    brier_audit[[length(brier_audit) + 1L]] <-
      check_Brier(x, d2[[nm]], base_names[i], 0L, horizons[j])
  }
}
s14_curves <- read_result("transformer_long_ablation", "out_of_fold_survival_curves")
need(s14_curves, c("variant", "seed_offset", "patient_id", "time_days",
                   "outer_fold", "survival_probability", "IPCW_Brier_contribution"))
input_files <- c(input_files, file.path(results_dir,
                 "TCGA_KIRC_transformer_long_ablation_out_of_fold_survival_curves.csv"))
for (v in variants) for (s in seed_offsets) for (t in horizons) {
  x <- long[long$model == v & long$seed_offset == s & long$time_days == t, ]
  d <- s14_curves[s14_curves$variant == v & s14_curves$seed_offset == s &
                    abs(s14_curves$time_days - t) < tol, ]
  stopifnot(nrow(d) == 529L, !anyDuplicated(d$patient_id))
  d <- d[match(x$patient_id, d$patient_id), ]
  stopifnot(all(d$outer_fold == x$outer_fold),
            max(abs(d$survival_probability - x$predicted_survival)) < tol)
  brier_audit[[length(brier_audit) + 1L]] <-
    check_Brier(x, d$IPCW_Brier_contribution, v, s, t)
}
# Script 13: compare the independently saved survival grid as well.
s13_curves <- read_result("transformer_sensitivity", "out_of_fold_survival_curves")
need(s13_curves, c("model", "seed_offset", "patient_id", "time_days",
                   "outer_fold", "survival_probability", "IPCW_Brier_contribution"))
input_files <- c(input_files, file.path(results_dir,
                "TCGA_KIRC_transformer_sensitivity_out_of_fold_survival_curves.csv"))
for (t in horizons) {
  x <- long[long$model == "13_inner_selected" & long$time_days == t, ]
  d <- s13_curves[s13_curves$model == "S13_inner_selected" &
                    s13_curves$seed_offset == 0L & abs(s13_curves$time_days - t) < tol, ]
  stopifnot(nrow(d) == 529L, !anyDuplicated(d$patient_id))
  d <- d[match(x$patient_id, d$patient_id), ]
  stopifnot(all(d$outer_fold == x$outer_fold),
            max(abs(d$survival_probability - x$predicted_survival)) < tol)
  brier_audit[[length(brier_audit) + 1L]] <-
    check_Brier(x, d$IPCW_Brier_contribution, "13_inner_selected", 0L, t)
}
brier_audit <- bind(brier_audit)
write_result(brier_audit, "Brier_reproduction_audit")
stopifnot(nrow(brier_audit) == 57L, all(brier_audit$passed))
rm(s13_curves, s14_curves)

# 7. Censoring-adjusted calibration regressions --------------------------------
# Horizon-specific (not Cox) logistic diagnostics:
# intercept-only with offset logit(p): ideal intercept 0.
# joint intercept and slope: ideal slope 1.
# IPCW quasibinomial GLM: accommodates noninteger inverse censoring weights.
# No inferential SEs / p-values from the working GLM. The same patients and
# overlapping training folds are reused. These curves describe held-out
# prediction behavior; they are NOT validated recalibration models.
clip <- function(p) pmin(pmax(p, eps), 1 - eps)
safe_glm <- function(formula, d) {
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(
    glm(formula, data = d, weights = w, family = quasibinomial(),
        control = glm.control(maxit = 200, epsilon = 1e-9)),
    warning = function(e) {
      warnings <<- c(warnings, conditionMessage(e))
      invokeRestart("muffleWarning")
    }), error = function(e) e)
  if (inherits(fit, "error"))
    return(list(fit = NULL, status = paste("error:", conditionMessage(fit))))
  if (!isTRUE(fit$converged) || any(!is.finite(coef(fit))) ||
      !is.null(fit$boundary) && isTRUE(fit$boundary) || length(warnings))
    return(list(fit = NULL, status = paste(c("unstable_or_warning", warnings),
                                          collapse = "; ")))
  list(fit = fit, status = "ok")
}

calibrate <- function(x, scope = "pooled", smooth = TRUE) {
  known <- x$IPCW > 0
  d <- data.frame(y = x$horizon_outcome[known],
                  w = x$IPCW[known], p = x$predicted_risk[known])
  d$lp <- qlogis(clip(d$p))
  # Normalization leaves coefficients unchanged and helps numerics.
  d$w <- d$w / mean(d$w)
  norm_risk <- weighted.mean(d$y, d$w)
  weighted_predicted <- weighted.mean(d$p, d$w)
  mean_risk <- mean(x$predicted_risk)
  slope <- int <- joint_int <- NA_real_
  status_i <- status_s <- status_curve <- "insufficient_support"
  ici <- e50 <- e90 <- emax <- coverage <- NA_real_
  curve <- NULL
  if (sum(d$y == 1) >= 5L && sum(d$y == 0) >= 5L) {
    a <- safe_glm(y ~ 1 + offset(lp), d)
    status_i <- a$status
    if (!is.null(a$fit)) int <- unname(coef(a$fit)[1])
    if (length(unique(d$lp)) >= 2L && sd(d$lp) > 1e-8) {
      b <- safe_glm(y ~ lp, d)
      status_s <- b$status
      if (!is.null(b$fit)) {
        joint_int <- unname(coef(b$fit)[1])
        slope <- unname(coef(b$fit)[2])
      }
    }
  }
  if (smooth && sum(d$y == 1) >= 10L && sum(d$y == 0) >= 10L &&
      length(unique(d$lp)) >= 8L) {
    cfit <- safe_glm(y ~ ns(lp, df = spline_df), d)
    status_curve <- cfit$status
    if (!is.null(cfit$fit)) {
      pr <- range(d$p)
      p_all <- x$predicted_risk
      supported <- p_all >= pr[1] & p_all <= pr[2]
      coverage <- mean(supported)
      grid <- seq(pr[1], pr[2], length.out = 100L)
      estimated <- as.numeric(predict(cfit$fit,
                                      newdata = data.frame(lp = qlogis(clip(grid))),
                                      type = "response"))
      at_patient <- as.numeric(predict(cfit$fit,
                            newdata = data.frame(lp = qlogis(clip(p_all[supported]))),
                            type = "response"))
      if (all(is.finite(c(estimated, at_patient))) && length(at_patient)) {
        diff <- abs(at_patient - p_all[supported])
        ici <- mean(diff)
        e50 <- median(diff)
        e90 <- unname(quantile(diff, 0.90))
        emax <- max(diff)
        curve <- data.frame(model = x$model[1], family = x$family[1],
                  seed_offset = x$seed_offset[1], time_days = x$time_days[1],
                  predicted_risk = grid, estimated_observed_risk = estimated)
      } else status_curve <- "nonfinite_prediction"
    }
  }
  data <- data.frame(model = x$model[1], family = x$family[1],
    seed_offset = x$seed_offset[1], time_days = x$time_days[1],
    scope = scope, outer_fold = if (scope == "fold") x$outer_fold[1] else NA_integer_,
    n = nrow(x), n_known = sum(known), n_cases = sum(d$y == 1),
    n_controls = sum(d$y == 0), n_unknown = sum(!known),
    effective_n = sum(x$IPCW)^2 / sum(x$IPCW^2),
    mean_predicted_risk = mean_risk,
    mean_IPCW_predicted_risk = weighted_predicted,
    observed_IPCW_risk = norm_risk,
    observed_KM_risk = km_risk(x, x$time_days[1]),
    risk_gap_IPCW_minus_mean_prediction = norm_risk - mean_risk,
    weighted_risk_gap = norm_risk - weighted_predicted,
    calibration_intercept = int, joint_intercept = joint_int,
    calibration_slope = slope, ICI = ici, E50 = e50, E90 = e90, Emax = emax,
    ICI_supported_fraction = coverage,
    Brier = mean(x$Brier_contribution), n_logit_clipped = sum(clip(x$predicted_risk) != x$predicted_risk),
    intercept_status = status_i, slope_status = status_s,
    curve_status = if (smooth) status_curve else "not_estimated_within_fold")
  list(metrics = data, curve = curve)
}

# 8. Pooled OOF and within-fold diagnostics -----------------------------------
# Pool only absolute risks, never fold-centered linear predictors.
groups <- split(long, interaction(long$model, long$seed_offset,
                                  long$time_days, drop = TRUE))
metrics <- list()
smooth_curves <- list()
fold_metrics <- list()
group_calibration <- list()
for (x in groups) {
  cat("Calibration: ", x$model[1], " seed ", x$seed_offset[1],
      " time ", x$time_days[1], "\n", sep = "")
  z <- calibrate(x)
  metrics[[length(metrics) + 1L]] <- z$metrics
  if (!is.null(z$curve)) smooth_curves[[length(smooth_curves) + 1L]] <- z$curve
  for (k in 1:5) {
    zz <- calibrate(x[x$outer_fold == k, ], scope = "fold", smooth = FALSE)
    fold_metrics[[length(fold_metrics) + 1L]] <- zz$metrics
  }

  # Equal-frequency risk strata; identical predicted risks are never split.
  # Duplicate quantile cutpoints are removed, so fewer than five groups
  # are possible. These are descriptive diagnostics, not risk thresholds.
  cuts <- unique(as.numeric(quantile(x$predicted_risk,
                                     probs = seq(0, 1, length.out = n_groups + 1L),
                                     type = 7)))
  g <- if (length(cuts) < 2L) rep(1L, nrow(x)) else
    as.integer(cut(x$predicted_risk, breaks = cuts, include.lowest = TRUE))
  for (a in sort(unique(g))) {
    q <- x[g == a, ]
    kn <- q$IPCW > 0
    sw <- sum(q$IPCW)
    group_calibration[[length(group_calibration) + 1L]] <- data.frame(
      model = q$model[1], family = q$family[1], seed_offset = q$seed_offset[1],
      time_days = q$time_days[1], risk_group = a, n = nrow(q),
      n_known = sum(kn), n_cases = sum(q$horizon_outcome == 1, na.rm = TRUE),
      min_predicted_risk = min(q$predicted_risk),
      max_predicted_risk = max(q$predicted_risk),
      mean_predicted_risk = mean(q$predicted_risk),
      mean_IPCW_predicted_risk = if (sw > 0) weighted.mean(q$predicted_risk[kn], q$IPCW[kn]) else NA_real_,
      observed_IPCW_risk = if (sw > 0) weighted.mean(q$horizon_outcome[kn], q$IPCW[kn]) else NA_real_,
      observed_KM_risk = km_risk(q, q$time_days[1]),
      effective_n = if (sw > 0) sw^2 / sum(q$IPCW^2) else NA_real_)
  }
}
metrics <- bind(metrics)
fold_metrics <- bind(fold_metrics)
group_calibration <- bind(group_calibration)
smooth_curves <- if (length(smooth_curves)) bind(smooth_curves) else
  data.frame(model = character(), family = character(), seed_offset = integer(),
             time_days = numeric(), predicted_risk = numeric(),
             estimated_observed_risk = numeric())
stopifnot(nrow(metrics) == 57L, nrow(fold_metrics) == 285L)
write_result(metrics, "pooled_metrics")
write_result(fold_metrics, "outer_fold_metrics")
write_result(group_calibration, "grouped_calibration")
write_result(smooth_curves, "smooth_calibration_curves")

# 9. Three-seed summary and paired comparisons ---------------------------------
# No treating the 15 matched seed-fold combinations as independent samples.
# Metrics averaged across seeds, not an ensemble of predictions.
metric_names <- c("mean_predicted_risk", "observed_IPCW_risk",
                  "risk_gap_IPCW_minus_mean_prediction", "weighted_risk_gap",
                  "calibration_intercept", "calibration_slope", "ICI",
                  "E50", "E90", "Emax", "ICI_supported_fraction", "Brier")
summarize_seeds <- function(d) {
  keys <- if (all(d$scope == "fold"))
    c("model", "time_days", "outer_fold") else c("model", "time_days")
  sp <- split(d, interaction(d[, keys, drop = FALSE], drop = TRUE))
  bind(lapply(sp, function(q) bind(lapply(metric_names, function(m) {
    a <- q[[m]]
    valid <- is.finite(a)
    row <- q[1, keys, drop = FALSE]
    row$metric <- m
    row$n_seeds <- nrow(q)
    row$n_valid_seeds <- sum(valid)
    row$seed_mean <- if (all(valid)) mean(a) else NA_real_
    row$seed_SD <- if (all(valid) && length(a) > 1L) sd(a) else NA_real_
    row$seed_min <- if (all(valid)) min(a) else NA_real_
    row$seed_max <- if (all(valid)) max(a) else NA_real_
    row
  }))))
}
seed_summary <- summarize_seeds(metrics)
fold_seed_summary <- summarize_seeds(fold_metrics)
write_result(seed_summary, "seed_summary")
write_result(fold_seed_summary, "outer_fold_seed_summary")

# Clinically anchored comparisons are descriptive; do not label an ICI
# difference as pure model accuracy. Lower absolute calibration error is better.
paired <- list()
for (i in seq_len(nrow(metrics))) {
  x <- metrics[i, ]
  for (b in c("10A_clinical_ridge_cox", "11_original_transformer", "14A_full_S12")) {
    if (x$model == b) next
    if (b == "14A_full_S12" && x$family != "long_ablation") next
    off <- if (b == "14A_full_S12") x$seed_offset else 0L
    y <- metrics[metrics$model == b & metrics$time_days == x$time_days &
                   metrics$seed_offset == off, ]
    stopifnot(nrow(y) == 1L)
    for (m in c("Brier", "ICI", "risk_gap_IPCW_minus_mean_prediction",
                "calibration_intercept", "calibration_slope")) {
      ideal <- if (m == "calibration_slope") 1 else 0
      vx <- x[[m]]; vy <- y[[m]]
      # Positive values mean closer to ideal / lower error than comparator.
      paired[[length(paired) + 1L]] <- data.frame(
        model = x$model, baseline = b, seed_offset = x$seed_offset,
        baseline_seed_offset = off, time_days = x$time_days, metric = m,
        value = vx, baseline_value = vy,
        improvement = abs(vy - ideal) - abs(vx - ideal))
    }
  }
}
write_result(bind(paired), "paired_calibration_comparison")

# 10. Patient-level random initialization reliability -------------------------
# Variability is computed within patient over the same three held-out seeds.
# No patient-level prediction interval is claimed from three seeds.
p_seed <- long[long$family == "long_ablation", ]
patient_groups <- split(p_seed, interaction(p_seed$model, p_seed$patient_id,
                                          p_seed$time_days, drop = TRUE))
patient_variability <- bind(lapply(patient_groups, function(q) {
  stopifnot(nrow(q) == 3L, setequal(q$seed_offset, seed_offsets))
  p <- q$predicted_risk
  data.frame(model = q$model[1], patient_id = q$patient_id[1],
             outer_fold = q$outer_fold[1], time_days = q$time_days[1],
             n_seeds = length(p), mean_risk = mean(p), SD_risk = sd(p),
             min_risk = min(p), max_risk = max(p), range_risk = max(p) - min(p))
}))
stopifnot(nrow(patient_variability) == 4L * 529L * 3L)
var_summary <- bind(lapply(split(patient_variability,
                      interaction(patient_variability$model, patient_variability$time_days)),
  function(q) data.frame(model = q$model[1], time_days = q$time_days[1],
      n_patients = nrow(q), mean_SD = mean(q$SD_risk), median_SD = median(q$SD_risk),
      P90_SD = unname(quantile(q$SD_risk, 0.90)), maximum_SD = max(q$SD_risk),
      mean_range = mean(q$range_risk),
      P90_range = unname(quantile(q$range_risk, 0.90)),
      fraction_range_gt_0.10 = mean(q$range_risk > 0.10))))
write_result(patient_variability, "patient_seed_variability")
write_result(var_summary, "seed_variability_summary")

# 11. Publication-quality diagnostic plots ------------------------------------
# Each calibration panel uses risk on both axes, the same 0-1 scale,
# grouped IPCW estimates and smoothed estimates over supported score range.
# Seed 0 shown in the main plot; additional seeds shown on separate pages.
plot_calibration <- function(model, t, offset) {
  d <- smooth_curves[smooth_curves$model == model &
                    smooth_curves$time_days == t & smooth_curves$seed_offset == offset, ]
  g <- group_calibration[group_calibration$model == model &
                        group_calibration$time_days == t &
                        group_calibration$seed_offset == offset, ]
  z <- metrics[metrics$model == model & metrics$time_days == t &
                metrics$seed_offset == offset, ]
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), asp = 1,
       xlab = "Predicted event risk", ylab = "IPCW observed event risk",
       main = paste(labels[model], paste0(t / 365, " year"), sep = " | "),
       cex.main = 0.86, las = 1)
  abline(0, 1, lty = 2, col = "grey55")
  if (nrow(d)) lines(d$predicted_risk, d$estimated_observed_risk,
                    col = "#2563EB", lwd = 2)
  points(g$mean_IPCW_predicted_risk, g$observed_IPCW_risk,
         pch = 19, col = "#047857", cex = 0.8)
  mtext(sprintf("Slope: %.3f | ICI: %.3f", z$calibration_slope, z$ICI),
        side = 3, line = 0.12, cex = 0.68)
}
pdf(file.path(results_dir, paste0(prefix, "calibration_curves.pdf")),
    width = 11, height = 10, onefile = TRUE)
for (model in model_order) {
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.5, 1), oma = c(0, 0, 1, 0))
  for (t in horizons) plot_calibration(model, t, 0L)
  plot.new()
  legend("center", legend = c("Ideal calibration", "IPCW spline diagnostic",
                              "Grouped IPCW event rate"),
         col = c("grey55", "#2563EB", "#047857"),
         lty = c(2, 1, NA), pch = c(NA, NA, 19), lwd = c(1, 2, NA),
         bty = "n", cex = 0.9)
}
dev.off()
pdf(file.path(results_dir, paste0(prefix, "calibration_seed_robustness.pdf")),
    width = 12, height = 11, onefile = TRUE)
for (v in variants) {
  par(mfrow = c(3, 3), mar = c(3.8, 3.8, 3, 1), oma = c(0, 0, 2, 0))
  for (s in seed_offsets) for (t in horizons) plot_calibration(v, t, s)
  mtext(paste(labels[v], "| rows: seeds 0, 100000, 200000"),
        outer = TRUE, side = 3, line = 0.3, font = 2)
}
dev.off()

# Main comparison plots use the mean of three seed metrics for S14.
# Baselines and S13 are fixed single-run metrics.
pdf(file.path(results_dir, paste0(prefix, "calibration_metric_comparison.pdf")),
    width = 10, height = 7, onefile = TRUE)
for (m in c("calibration_intercept", "calibration_slope", "ICI",
             "risk_gap_IPCW_minus_mean_prediction", "Brier")) {
  for (t in horizons) {
    d <- seed_summary[seed_summary$metric == m & seed_summary$time_days == t, ]
    d <- d[match(model_order, d$model), ]
    ideal <- if (m == "calibration_slope") 1 else 0
    y <- rev(d$seed_mean)
    labs <- rev(unname(labels[d$model]))
    yy <- range(c(y, ideal), na.rm = TRUE)
    if (diff(yy) < 1e-8) yy <- yy + c(-0.05, 0.05)
    pad <- diff(yy) * .12
    par(mar = c(4.6, 15, 4, 2), las = 1)
    plot(y, seq_along(y), xlim = yy + c(-pad, pad), ylim = c(.5, length(y) + .5),
         yaxt = "n", pch = 19, col = "#2563EB",
         xlab = m, ylab = "", main = paste(m, "|", t / 365, "year"))
    axis(2, at = seq_along(y), labels = labs, las = 1, cex.axis = .82)
    abline(v = ideal, lty = 2, col = "grey45")
    if (anyNA(y)) text(rep(mean(yy), sum(is.na(y))), which(is.na(y)),
                      "Not estimable", cex = 0.7)
    mtext("Fixed baselines; three-seed mean for Script 14", side = 3,
          line = 0.25, cex = .8)
  }
}
dev.off()
pdf(file.path(results_dir, paste0(prefix, "patient_seed_variability.pdf")),
    width = 10, height = 7, onefile = TRUE)
cols <- c("#2563EB", "#64748B", "#059669", "#DC2626")
for (t in horizons) {
  d <- patient_variability[patient_variability$time_days == t, ]
  d$model <- factor(d$model, levels = variants)
  par(mar = c(6.5, 5, 4, 2))
  boxplot(SD_risk ~ model, data = d, names = unname(labels[variants]),
          col = cols, ylab = "Within-patient SD of predicted event risk",
          xlab = "", main = paste("Random seed variability at", t / 365, "year"),
          las = 2, cex.axis = 0.78, outline = TRUE)
}
dev.off()

# 12. Reproducibility metadata and final checks --------------------------------
input_files <- unique(input_files)
stopifnot(all(file.exists(input_files)))
manifest <- data.frame(file = basename(input_files),
                       bytes = file.info(input_files)$size,
                       MD5 = unname(tools::md5sum(input_files)))
write_result(manifest, "input_manifest")
write_result(data.frame(
  setting = c("n_patients", "n_events", "outer_folds", "horizons_days",
              "min_training_G", "logit_epsilon", "risk_groups", "spline_df",
              "seed_offsets", "estimand", "purpose", "limitations"),
  value = c("529", "159", "5", paste(horizons, collapse = ";"),
            as.character(min_G), as.character(eps), as.character(n_groups),
            as.character(spline_df), paste(seed_offsets, collapse = ";"),
            "Retrospective diagnosis-indexed PFI event risk",
            "Descriptive held-out calibration; no recalibration or model selection",
            paste("Marginal training-fold censoring KM assumes appropriate independent censoring;",
                  "spline ICI is apparent diagnostic error on the same OOF data;",
                  "supported-risk restriction reported; temporal availability unverified;",
                  "same cohort reused; external validation not performed"))), "analysis_config")
saveRDS(list(censor_fits = censor_fits, horizons = horizons,
             min_G = min_G, cohort = cohort),
        file.path(results_dir, paste0(prefix, "censoring_metadata.rds")))
capture.output(sessionInfo(), file = file.path(results_dir,
                       "sessionInfo_survival_calibration.txt"))

cat("\n============================================================\n")
cat("SCRIPT 15 COMPLETED: SURVIVAL CALIBRATION\n")
cat("============================================================\n")
cat("Patients:", nrow(cohort), "| PFI events:", sum(cohort$PFI_event), "\n")
cat("Prediction sets:", length(pred_list), "\n")
cat("Patient-horizon rows:", nrow(long), "\n")
cat("Brier reproduction audits passed:", sum(brier_audit$passed), "/", nrow(brier_audit), "\n")
cat("Pooled calibration rows:", nrow(metrics), "\n")
cat("Outer-fold calibration rows:", nrow(fold_metrics), "\n")
cat("Patient seed variability rows:", nrow(patient_variability), "\n")
cat("Pooled slope diagnostics:", sum(metrics$slope_status == "ok"), "/", nrow(metrics), "\n")
cat("Pooled spline diagnostics:", sum(metrics$curve_status == "ok"), "/", nrow(metrics), "\n")
print(metrics[metrics$seed_offset == 0L,
              c("model", "time_days", "calibration_intercept", "calibration_slope",
                "ICI", "ICI_supported_fraction", "Brier")], row.names = FALSE)
cat("\nResults saved in: ", results_dir, "\n", sep = "")
