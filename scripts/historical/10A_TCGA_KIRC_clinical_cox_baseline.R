# ==============================================================================
# SCRIPT 10A — CLINICAL COX PROPORTIONAL HAZARDS BASELINE
# TCGA-KIRC | Fixed model | Frozen 5 x 5 nested cross-validation
# Retrospective prediction of diagnosis-based progression-free interval (PFI)
# ==============================================================================

options(stringsAsFactors = FALSE)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
results_dir <- file.path(project_root, "results")
model_dir <- file.path(project_root, "data", "models", "clinical_cox")
modeling_dir <- file.path(project_root, "data", "multimodal_modeling")
partition_path <- file.path(project_root, "data", "experimental_design",
                            "TCGA_KIRC_nested_cv_partitions.rds")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("survival", quietly = TRUE)) stop("Missing dependency. Run scripts/tools/install_dependencies.R first.")
library(survival)

# 1. Freeze the model and evaluation specification -----------------------------
features <- c("age_z", "gender_Male", "stage_II", "stage_III", "stage_IV",
              "grade_G2", "grade_G3", "grade_G4")
horizons <- c(365, 1095, 1825)
horizon_labels <- c("1yr", "3yr", "5yr")
tau <- 1825
time_grid <- (0:60) * 365 / 12
min_G <- 0.05
tie_tol <- 1e-8
model_formula <- as.formula(paste(
  "Surv(PFI_time_days, PFI_event) ~", paste(features, collapse = " + ")))
specification <- list(model = "clinical_cox", features = features,
  formula = deparse(model_formula), ties = "efron", horizons_days = horizons,
  time_grid_days = time_grid, concordance_tau_days = tau,
  min_censoring_survival = min_G, tie_tolerance = tie_tol,
  inner_folds = "diagnostic only; no hyperparameter tuning",
  estimand = "retrospective diagnosis-based PFI benchmark; clinical prediction-time availability unverified")
saveRDS(specification, file.path(model_dir, "clinical_cox_specification.rds"))
write_result <- function(x, suffix) write.csv(
  x, file.path(results_dir, paste0("TCGA_KIRC_clinical_cox_", suffix, ".csv")),
  row.names = FALSE, na = "")

# 2. Load frozen outcomes and partitions ---------------------------------------
cohort <- read.csv(file.path(results_dir, "TCGA_KIRC_legacy_procurement_audit_529.csv"),
                   check.names = FALSE)
cohort$patient_id <- as.character(cohort$patient_id)
cohort$PFI_time_days <- as.numeric(cohort$PFI_time_days)
cohort$PFI_event <- as.integer(cohort$PFI_event)
stopifnot(nrow(cohort) == 529, !anyDuplicated(cohort$patient_id),
  !anyNA(cohort[, c("patient_id", "PFI_time_days", "PFI_event")]),
  all(cohort$PFI_time_days > 0), all(cohort$PFI_event %in% c(0L, 1L)),
  sum(cohort$PFI_event) == 159, sum(cohort$PFI_event == 0) == 370)
partitions <- readRDS(partition_path)
stopifnot(length(partitions) == 5L)
outer_ids <- unlist(lapply(partitions, function(x) as.character(x$test_ids)),
                    use.names = FALSE)
stopifnot(length(outer_ids) == 529, !anyDuplicated(outer_ids),
          setequal(outer_ids, cohort$patient_id))

# 3. Load fold-specific PREPROCESSED clinical features and separate outcomes -----
load_split <- function(folder, ids) {
  ids <- as.character(ids)
  predictors <- readRDS(file.path(folder, "modeling_predictors.rds"))
  outcomes <- as.data.frame(readRDS(file.path(folder, "survival_outcomes.rds")))
  pid <- as.character(predictors$patient_ids)
  oid <- as.character(outcomes$patient_id)
  stopifnot(!anyDuplicated(ids), !anyDuplicated(pid), !anyDuplicated(oid),
    setequal(pid, ids), setequal(oid, ids),
    all(c("patient_id", "PFI_time_days", "PFI_event") %in% names(outcomes)))
  X <- as.matrix(predictors$clinical)
  if (nrow(X) != length(pid) || !setequal(colnames(X), features)) {
    stop("Unexpected clinical representation in ", folder,
         ". Found columns: ", paste(colnames(X), collapse = ", "))
  }
  if (!is.null(rownames(X)) && any(rownames(X) %in% pid)) {
    stopifnot(identical(as.character(rownames(X)), pid))
  }
  X <- X[match(ids, pid), features, drop = FALSE]
  storage.mode(X) <- "double"
  stopifnot(all(is.finite(X)), all(X[, features[-1], drop = FALSE] %in% c(0, 1)))
  stopifnot(all(rowSums(X[, c("stage_II", "stage_III", "stage_IV")]) <= 1),
            all(rowSums(X[, c("grade_G2", "grade_G3", "grade_G4")]) <= 1))
  y <- outcomes[match(ids, oid), , drop = FALSE]
  d <- data.frame(patient_id = ids,
    PFI_time_days = as.numeric(as.character(y$PFI_time_days)),
    PFI_event = as.integer(as.character(y$PFI_event)), X, check.names = FALSE)
  ref <- cohort[match(ids, cohort$patient_id), ]
  stopifnot(!anyNA(d), all(d$PFI_time_days == ref$PFI_time_days),
            all(d$PFI_event == ref$PFI_event))
  d
}

# 4. Training-only step functions and survival predictions ---------------------
step_value <- function(times, values, at, initial = 1, left = FALSE) {
  i <- vapply(at, function(t) {
    if (left) sum(times < t) else sum(times <= t)
  }, numeric(1))
  c(initial, values)[i + 1L]
}
make_censor_KM <- function(train) {
  survfit(Surv(PFI_time_days, 1L - PFI_event) ~ 1, data = train)
}
get_G <- function(censor_fit, at, left = FALSE) {
  step_value(censor_fit$time, censor_fit$surv, at, initial = 1, left = left)
}
predict_survival <- function(fit, train, eval, grid) {
  # Centered baseline cumulative hazard matches the fitted sample reference.
  bh <- basehaz(fit, centered = TRUE)
  beta <- coef(fit)
  stopifnot(identical(names(beta), features), all(is.finite(beta)))
  X <- as.matrix(eval[, features, drop = FALSE])
  lp <- as.vector(X %*% beta - sum(fit$means[features] * beta))
  stopifnot(all(is.finite(lp)), all(is.finite(exp(lp))))
  H <- step_value(bh$time, bh$hazard, grid, initial = 0)
  S <- exp(-outer(exp(lp), H, "*"))
  stopifnot(all(is.finite(S)), all(S >= 0 & S <= 1))
  if (ncol(S) > 1L) stopifnot(all(S[, -1, drop = FALSE] <=
    S[, -ncol(S), drop = FALSE] + 1e-12))
  null_fit <- survfit(Surv(PFI_time_days, PFI_event) ~ 1, data = train)
  null_S <- step_value(null_fit$time, null_fit$surv, grid, initial = 1)
  list(lp = lp, survival = S, null_survival = null_S, baseline = bh)
}

# 5. Prespecified held-out evaluation metrics ----------------------------------
pair_score <- function(x) ifelse(abs(x) <= tie_tol, 0.5, as.numeric(x > 0))

harrell <- function(eval, lp) {
  d <- data.frame(time = eval$PFI_time_days, event = eval$PFI_event, lp = lp)
  cc <- concordance(Surv(time, event) ~ lp, data = d, reverse = TRUE, timewt = "n")
  count <- cc$count
  data.frame(harrell_C = unname(cc$concordance),
    comparable_pairs = unname(sum(count[c("concordant", "discordant", "tied.x")])))
}

ipcw_concordance <- function(train, eval, lp, censor_fit) {
  # Uno-style truncated IPCW concordance, using strictly later observed times.
  if (tau > max(train$PFI_time_days) || get_G(censor_fit, tau) < min_G)
    return(NA_real_)
  ev <- which(eval$PFI_event == 1L & eval$PFI_time_days <= tau)
  numerator <- denominator <- 0
  for (i in ev) {
    j <- which(eval$PFI_time_days > eval$PFI_time_days[i])
    if (!length(j)) next
    g <- get_G(censor_fit, eval$PFI_time_days[i], left = TRUE)
    if (!is.finite(g) || g < min_G) return(NA_real_)
    w <- 1 / g^2
    numerator <- numerator + w * sum(pair_score(lp[i] - lp[j]))
    denominator <- denominator + w * length(j)
  }
  if (denominator == 0) NA_real_ else numerator / denominator
}

evaluate_time <- function(train, eval, pred, censor_fit, eval_KM, j) {
  t <- time_grid[j]
  case <- which(eval$PFI_event == 1L & eval$PFI_time_days <= t)
  control <- which(eval$PFI_time_days > t)
  gt <- get_G(censor_fit, t)
  gi <- get_G(censor_fit, eval$PFI_time_days[case], left = TRUE)
  support <- t <= max(train$PFI_time_days) && is.finite(gt) && gt >= min_G &&
    all(is.finite(gi) & gi >= min_G)
  S <- pred$survival[, j]
  S0 <- pred$null_survival[j]
  bs <- bs0 <- auc <- NA_real_
  contribution <- rep(NA_real_, nrow(eval))
  if (support) {
    # Censored at/before t: zero IPCW contribution.
    contribution <- null_contribution <- rep(0, nrow(eval))
    contribution[case] <- S[case]^2 / gi
    contribution[control] <- (1 - S[control])^2 / gt
    null_contribution[case] <- S0^2 / gi
    null_contribution[control] <- (1 - S0)^2 / gt
    bs <- mean(contribution)
    bs0 <- mean(null_contribution)
    if (length(case) && length(control)) {
      pair_mat <- outer(pred$lp[case], pred$lp[control], "-")
      auc <- weighted.mean(rowMeans(pair_score(pair_mat)), w = 1 / gi)
    }
  }
  observed <- if (t <= max(eval$PFI_time_days))
    step_value(eval_KM$time, eval_KM$surv, t, initial = 1) else NA_real_
  list(metrics = data.frame(time_days = t, supported = support,
    G_training = gt, n_cases = length(case), n_controls = length(control),
    AUC = auc, Brier = bs, null_Brier = bs0, observed_KM = observed,
    mean_predicted_survival = mean(S)), contribution = contribution)
}
integrate_Brier <- function(t, bs) {
  if (any(!is.finite(bs))) return(NA_real_)
  sum(diff(t) * (head(bs, -1) + tail(bs, -1)) / 2) / (max(t) - min(t))
}

# 6. Fit one fixed model (training only), then evaluate its held-out partition --
fit_partition <- function(root, train_ids, eval_ids, outer, inner = NA_integer_) {
  stopifnot(!length(intersect(train_ids, eval_ids)))
  label <- if (is.na(inner)) "outer_refit" else paste0("inner_fold_", inner)
  cat("\nOuter", outer, "-", label, "\n")
  train <- load_split(file.path(root, "training"), train_ids)
  eval <- load_split(file.path(root, "evaluation"), eval_ids)
  stopifnot(sum(train$PFI_event) > 0, sum(eval$PFI_event) > 0)
  warnings <- character()
  fit <- withCallingHandlers(
    coxph(model_formula, data = train, ties = "efron", singular.ok = FALSE,
          x = TRUE, y = TRUE, model = TRUE, control = coxph.control(iter.max = 50)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  if (length(warnings) || any(!is.finite(coef(fit))) || fit$iter >= 50)
    stop("Review Cox convergence in outer ", outer, " ", label, ": ",
         paste(warnings, collapse = "; "))
  pred <- predict_survival(fit, train, eval, time_grid)
  censor_fit <- make_censor_KM(train)
  eval_KM <- survfit(Surv(PFI_time_days, PFI_event) ~ 1, data = eval)
  tm <- lapply(seq_along(time_grid), function(j)
    evaluate_time(train, eval, pred, censor_fit, eval_KM, j))
  curves <- do.call(rbind, lapply(tm, function(z) z$metrics))
  curves$outer_fold <- outer
  curves$inner_fold <- inner
  ix <- match(horizons, time_grid)
  stopifnot(!anyNA(ix))
  cc <- harrell(eval, pred$lp)
  ibs <- integrate_Brier(time_grid, curves$Brier)
  null_ibs <- integrate_Brier(time_grid, curves$null_Brier)
  metrics <- data.frame(model = "clinical_cox", outer_fold = outer, inner_fold = inner,
    n_train = nrow(train), train_events = sum(train$PFI_event),
    n_eval = nrow(eval), eval_events = sum(eval$PFI_event),
    harrell_C = cc$harrell_C, comparable_pairs = cc$comparable_pairs,
    ipcw_C_5yr = ipcw_concordance(train, eval, pred$lp, censor_fit),
    IBS_0_to_5yr = ibs, null_IBS_0_to_5yr = null_ibs,
    IBS_skill = if (is.finite(null_ibs) && null_ibs > 0) 1 - ibs / null_ibs else NA_real_)
  for (h in seq_along(horizons)) {
    metrics[[paste0("AUC_", horizon_labels[h])]] <- curves$AUC[ix[h]]
    metrics[[paste0("Brier_", horizon_labels[h])]] <- curves$Brier[ix[h]]
    metrics[[paste0("null_Brier_", horizon_labels[h])]] <- curves$null_Brier[ix[h]]
    metrics[[paste0("G_", horizon_labels[h])]] <- curves$G_training[ix[h]]
  }
  oof <- eval[, c("patient_id", "PFI_time_days", "PFI_event")]
  oof$outer_fold <- outer
  oof$inner_fold <- inner
  oof$linear_predictor <- pred$lp
  oof$relative_risk <- exp(pred$lp)
  for (h in seq_along(horizons)) {
    oof[[paste0("survival_", horizon_labels[h])]] <- pred$survival[, ix[h]]
    oof[[paste0("risk_", horizon_labels[h])]] <- 1 - pred$survival[, ix[h]]
    oof[[paste0("IPCW_Brier_contribution_", horizon_labels[h])]] <- tm[[ix[h]]]$contribution
  }
  long <- data.frame(patient_id = rep(eval$patient_id, times = length(time_grid)),
    outer_fold = outer, inner_fold = inner,
    time_days = rep(time_grid, each = nrow(eval)),
    survival_probability = as.vector(pred$survival),
    IPCW_Brier_contribution = unlist(lapply(tm, function(z) z$contribution), use.names = FALSE))
  beta <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  coefficients <- data.frame(outer_fold = outer, inner_fold = inner,
    feature = names(beta), coefficient = unname(beta), SE = unname(se),
    HR = unname(exp(beta)), HR_lower_95 = unname(exp(beta - 1.96 * se)),
    HR_upper_95 = unname(exp(beta + 1.96 * se)))
  # Training-only PH diagnostic; no model is changed in response to test data.
  ph <- tryCatch({
    z <- cox.zph(fit, transform = "km")
    data.frame(outer_fold = outer, inner_fold = inner, term = rownames(z$table),
      chisq = z$table[, "chisq"], df = z$table[, "df"], p = z$table[, "p"],
      status = "computed", row.names = NULL)
  }, error = function(e) data.frame(outer_fold = outer, inner_fold = inner,
    term = NA_character_, chisq = NA_real_, df = NA_real_, p = NA_real_,
    status = conditionMessage(e)))
  path <- file.path(model_dir, paste0("outer_fold_", outer), label)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(model = fit, training_ids = train$patient_id,
    features = features, baseline_cumulative_hazard = pred$baseline,
    training_censor_KM = censor_fit, specification = specification),
    file.path(path, "clinical_cox_fit.rds"))
  write.csv(oof, file.path(path, "held_out_predictions.csv"), row.names = FALSE, na = "")
  cat("Harrell C:", round(metrics$harrell_C, 4),
      "| IBS:", round(ibs, 4), "\n")
  list(metrics = metrics, curves = curves, predictions = oof, long = long,
       coefficients = coefficients, ph = ph)
}

# 7. Run all 25 inner validation fits and 5 outer held-out refits ----------------
inner_results <- outer_results <- list()
for (k in seq_len(5L)) {
  fold <- partitions[[k]]
  dev <- as.character(fold$development_ids)
  test <- as.character(fold$test_ids)
  stopifnot(!anyDuplicated(dev), !anyDuplicated(test),
            !length(intersect(dev, test)), setequal(c(dev, test), cohort$patient_id),
            length(fold$inner_partitions) == 5L)
  val_all <- unlist(lapply(fold$inner_partitions,
    function(x) as.character(x$validation_ids)), use.names = FALSE)
  stopifnot(!anyDuplicated(val_all), setequal(val_all, dev))
  fold_root <- file.path(modeling_dir, paste0("outer_fold_", k))
  for (j in seq_len(5L)) {
    subfold <- fold$inner_partitions[[j]]
    tr <- as.character(subfold$train_ids)
    va <- as.character(subfold$validation_ids)
    stopifnot(!anyDuplicated(tr), !anyDuplicated(va), !length(intersect(tr, va)),
              setequal(c(tr, va), dev), !length(intersect(c(tr, va), test)))
    key <- paste(k, j, sep = "_")
    inner_results[[key]] <- fit_partition(
      file.path(fold_root, paste0("inner_fold_", j)), tr, va, k, j)
  }
  # Fixed model: no tuning or model selection is performed using inner scores.
  outer_results[[k]] <- fit_partition(file.path(fold_root, "outer_refit"), dev, test, k)
}

# 8. Consolidate outputs and check one outer prediction per patient ------------
bind_field <- function(results, field) do.call(rbind, lapply(results, function(x) x[[field]]))
outer_metrics <- bind_field(outer_results, "metrics")
inner_metrics <- bind_field(inner_results, "metrics")
oof <- bind_field(outer_results, "predictions")
curves <- bind_field(outer_results, "curves")
oof_long <- bind_field(outer_results, "long")
coefs <- bind_field(outer_results, "coefficients")
ph <- bind_field(outer_results, "ph")
stopifnot(nrow(outer_metrics) == 5L, nrow(inner_metrics) == 25L,
  nrow(oof) == 529L, !anyDuplicated(oof$patient_id), setequal(oof$patient_id, cohort$patient_id),
  sum(oof$PFI_event) == 159L, nrow(oof_long) == 529L * length(time_grid),
  !anyDuplicated(oof_long[, c("patient_id", "time_days")]))
oof <- oof[match(cohort$patient_id, oof$patient_id), ]
stopifnot(all(oof$PFI_time_days == cohort$PFI_time_days),
          all(oof$PFI_event == cohort$PFI_event))
for (k in seq_len(5L)) {
  stopifnot(setequal(oof$patient_id[oof$outer_fold == k], partitions[[k]]$test_ids))
}

# 9. Outer-fold summaries (no naive independent-fold confidence intervals) -----
metrics_to_summarize <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
  "null_IBS_0_to_5yr", "IBS_skill", paste0("AUC_", horizon_labels),
  paste0("Brier_", horizon_labels), paste0("null_Brier_", horizon_labels))
summary_tbl <- do.call(rbind, lapply(metrics_to_summarize, function(m) {
  x <- outer_metrics[[m]]
  n <- sum(is.finite(x))
  data.frame(metric = m, valid_outer_folds = n,
    mean = if (n) mean(x[is.finite(x)]) else NA_real_,
    SD = if (n > 1L) sd(x[is.finite(x)]) else NA_real_,
    min = if (n) min(x[is.finite(x)]) else NA_real_,
    max = if (n) max(x[is.finite(x)]) else NA_real_)
}))
# Absolute survival probabilities can be aggregated across folds. The relative
# linear predictors are NOT pooled across differently centered fitted models.
pooled_brier <- do.call(rbind, lapply(time_grid, function(t) {
  z <- oof_long[oof_long$time_days == t, ]
  stopifnot(nrow(z) == 529L)
  data.frame(time_days = t, n_supported = sum(is.finite(z$IPCW_Brier_contribution)),
    cross_fitted_Brier = if (all(is.finite(z$IPCW_Brier_contribution)))
      mean(z$IPCW_Brier_contribution) else NA_real_)
}))
pooled_ibs <- integrate_Brier(pooled_brier$time_days, pooled_brier$cross_fitted_Brier)

# 10. Save reproducible performance, predictions and diagnostic outputs --------
write_result(inner_metrics, "inner_validation_metrics")
write_result(outer_metrics, "outer_performance")
write_result(summary_tbl, "performance_summary")
write_result(oof, "out_of_fold_predictions")
write_result(oof_long, "out_of_fold_survival_curves")
write_result(curves, "outer_time_dependent_metrics")
write_result(pooled_brier, "cross_fitted_Brier_curve")
write_result(coefs, "outer_coefficients")
write_result(ph, "outer_PH_diagnostics")
write_result(data.frame(n_patients = nrow(oof), events = sum(oof$PFI_event),
  cross_fitted_IBS_0_to_5yr = pooled_ibs,
  valid_outer_folds = sum(is.finite(outer_metrics$IBS_0_to_5yr))),
  "cross_fitted_IBS")
saveRDS(list(outer = outer_metrics, inner = inner_metrics, summary = summary_tbl,
  predictions = oof, specification = specification),
  file.path(model_dir, "clinical_cox_cv_results.rds"))
capture.output(sessionInfo(), file = file.path(results_dir, "sessionInfo_clinical_cox.txt"))

# 11. Figures -----------------------------------------------------------------
pdf(file.path(results_dir, "TCGA_KIRC_clinical_cox_outer_discrimination.pdf"),
    width = 8, height = 5)
barplot(outer_metrics$harrell_C, names.arg = paste("Fold", 1:5),
  ylim = c(0, 1), col = "#2563EB", border = NA, ylab = "Harrell concordance",
  main = "Clinical Cox model: outer test folds")
abline(h = .5, lty = 2, col = "grey50")
dev.off()
pdf(file.path(results_dir, "TCGA_KIRC_clinical_cox_Brier_curves.pdf"),
    width = 8, height = 5)
plot(NA, xlim = c(0, 5), ylim = c(0, max(c(0.25, curves$Brier, curves$null_Brier), na.rm = TRUE) * 1.1),
  xlab = "Years since diagnosis", ylab = "IPCW Brier score",
  main = "Clinical Cox: held-out Brier curves")
for (k in 1:5) {
  z <- curves[curves$outer_fold == k, ]
  lines(z$time_days / 365, z$Brier, col = "#93C5FD")
  lines(z$time_days / 365, z$null_Brier, col = "grey75", lty = 2)
}
lines(pooled_brier$time_days / 365, pooled_brier$cross_fitted_Brier, col = "#1D4ED8", lwd = 3)
legend("topleft", c("Cox fold", "Training KM null fold", "Cross-fitted Cox"),
  col = c("#93C5FD", "grey75", "#1D4ED8"), lty = c(1, 2, 1), lwd = c(1, 1, 3), bty = "n")
dev.off()

cat("\n================ CLINICAL COX OUTER TEST RESULTS ================\n")
print(outer_metrics, row.names = FALSE)
cat("\n================ OUTER FOLD PERFORMANCE SUMMARY =================\n")
print(summary_tbl, row.names = FALSE)
cat("\nCross-fitted IBS:", pooled_ibs, "\n")
cat("Unique held-out patients:", nrow(oof), "| events:", sum(oof$PFI_event), "\n")
cat("No model tuning. No patient exclusions. Frozen partitions preserved.\n")
cat("Results:", results_dir, "\n")
