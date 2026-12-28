# =============================================================================
# SCRIPT 16: TCGA-KIRC STATISTICAL UNCERTAINTY AND COMPARATIVE INFERENCE
# Frozen diagnosis-indexed PFI predictions: paired, fold-stratified bootstrap.
# CONDITIONAL on the fitted models, fixed folds and training censoring weights.
# Not a new nested CV, independent validation or full development uncertainty.
# =============================================================================

# 1. Setup --------------------------------------------------------------------
rm(list = ls())
options(stringsAsFactors = FALSE)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
results_dir <- file.path(project_root, "results")
stopifnot(dir.exists(results_dir))
library(survival)

prefix <- "TCGA_KIRC_statistical_uncertainty_"
B <- 2000L
B_cal <- 1000L
bootstrap_seed <- 202716L
min_valid_fraction <- 0.95
alpha <- 0.05
min_G <- 0.05
tie_tol <- 1e-8
tol <- 1e-6
eps <- 1e-6
horizons <- c(365, 1095, 1825)
hl <- c("1yr", "3yr", "5yr")
grid <- (0:60) * 365 / 12
hidx <- match(horizons, grid)
offsets <- c(0L, 100000L, 200000L)
stopifnot(!anyNA(hidx), B_cal <= B)

input_files <- character()
read_result <- function(stem, suffix) {
  f <- file.path(results_dir, paste0("TCGA_KIRC_", stem, "_", suffix, ".csv"))
  if (!file.exists(f)) stop("Required original result missing: ", f,
    "\nRecover the original saved result; do not interpolate survival curves.")
  input_files <<- unique(c(input_files, f))
  read.csv(f, check.names = FALSE)
}
save_csv <- function(x, s) write.csv(x,
  file.path(results_dir, paste0(prefix, s, ".csv")), row.names = FALSE, na = "")
bind <- function(x) do.call(rbind, x)
need <- function(d, cols) stopifnot(all(cols %in% names(d)))
metric_names <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr", "pooled_IBS",
  paste0("AUC_", hl), paste0("Brier_", hl), paste0("risk_gap_", hl),
  paste0("calibration_intercept_", hl), paste0("calibration_slope_", hl))
cal_names <- c(paste0("calibration_intercept_", hl), paste0("calibration_slope_", hl))

# 2. Frozen cohort and Script 15 reference -------------------------------------
h <- read_result("survival_calibration", "patient_horizon_predictions")
w15 <- read_result("survival_calibration", "patient_IPCW")
m15 <- read_result("survival_calibration", "pooled_metrics")
a15 <- read_result("survival_calibration", "Brier_reproduction_audit")
s15 <- read_result("survival_calibration", "prediction_audit")
stopifnot(nrow(h) == 30153L, nrow(w15) == 1587L, nrow(m15) == 57L,
          nrow(a15) == 57L, all(a15$passed), nrow(s15) == 19L)
co <- unique(h[, c("patient_id", "outer_fold", "PFI_time_days", "PFI_event")])
co <- co[order(co$patient_id), ]
rownames(co) <- NULL
N <- nrow(co)
stopifnot(N == 529L, !anyDuplicated(co$patient_id), !anyNA(co),
          all(co$PFI_time_days > 0), all(co$PFI_event %in% 0:1),
          sum(co$PFI_event) == 159L, setequal(co$outer_fold, 1:5))
parts_path <- file.path(project_root, "data", "experimental_design",
                        "TCGA_KIRC_nested_cv_partitions.rds")
parts <- readRDS(parts_path)
input_files <- c(input_files, parts_path)
stopifnot(length(parts) == 5L)
folds <- lapply(1:5, function(k) which(co$outer_fold == k))
for (k in 1:5) {
  stopifnot(setequal(co$patient_id[folds[[k]]], parts[[k]]$test_ids),
            setequal(co$patient_id[-folds[[k]]], parts[[k]]$development_ids))
}
keys <- c("model", "seed_offset", "patient_id", "time_days")
stopifnot(!anyDuplicated(h[, keys]), all(is.finite(h$predicted_risk)),
          all(h$predicted_risk >= 0 & h$predicted_risk <= 1),
          !anyDuplicated(w15[, c("patient_id", "time_days")]))

# 3. Reconstruct and freeze censoring weights ----------------------------------
# Original training-only KM. Never refit G on resampled test outcomes.
# Time grid contributions: cases 1/G(T-), controls 1/G(t), unknown outcomes 0.
step_G <- function(fit, t, left = FALSE) {
  i <- vapply(t, function(z) if (left) sum(fit$time < z) else
    sum(fit$time <= z), numeric(1))
  c(1, fit$surv)[i + 1L]
}
W <- Y <- matrix(0, N, length(grid))
Gevent <- rep(NA_real_, N)
censor_audit <- list()
for (k in 1:5) {
  ix <- folds[[k]]
  tr <- co[-ix, ]; te <- co[ix, ]
  cf <- survfit(Surv(PFI_time_days, 1L - PFI_event) ~ 1, data = tr)
  Gevent[ix] <- step_G(cf, te$PFI_time_days, left = TRUE)
  for (j in seq_along(grid)) {
    t <- grid[j]
    ca <- te$PFI_event == 1L & te$PFI_time_days <= t
    ct <- te$PFI_time_days > t
    gt <- step_G(cf, t)
    stopifnot(t <= max(tr$PFI_time_days), is.finite(gt), gt >= min_G,
              all(is.finite(Gevent[ix][ca]) & Gevent[ix][ca] >= min_G))
    W[ix[ca], j] <- 1 / Gevent[ix][ca]
    W[ix[ct], j] <- 1 / gt
    Y[ix[ca], j] <- 1
    if (j %in% hidx) {
      z <- w15[w15$time_days == t, ]
      z <- z[match(te$patient_id, z$patient_id), ]
      err <- max(abs(W[ix, j] - z$IPCW))
      stopifnot(all(z$outer_fold == k), err < tol,
                all(is.na(z$horizon_outcome) == (W[ix, j] == 0)),
                all(z$horizon_outcome[W[ix, j] > 0] == Y[ix, j][W[ix, j] > 0]))
      censor_audit[[length(censor_audit) + 1L]] <- data.frame(
        outer_fold = k, time_days = t, G_training = gt,
        max_weight_difference = err, supported = TRUE)
    }
  }
}
save_csv(bind(censor_audit), "censoring_reproduction_audit")
stopifnot(all(is.finite(W)), all(W >= 0))

# 4. Register original risk scores, full survival grids and saved metrics -------
base_stems <- c("clinical_ridge_cox", "genomic_elastic_net_cox",
  "multimodal_elastic_net_cox", "multimodal_random_survival_forest",
  "multimodal_neural_cox", "multimodal_transformer_cox")
base_names <- c("10A_clinical_ridge_cox", "10B_genomic_elastic_net_cox",
  "10C_multimodal_elastic_net_cox", "10D_survival_forest",
  "10E_neural_cox", "11_original_transformer")
variants <- c("14A_full_S12", "14B_no_attention", "14C_clinical_only", "14D_genomic_only")
models <- c(base_names, "13_inner_selected", variants)
labels <- setNames(c("Clinical Ridge Cox", "Genomic elastic net Cox",
  "Multimodal elastic net Cox", "Survival forest", "Neural Cox",
  "Original transformer", "Inner-selected transformer",
  "Full multimodal", "Without attention", "Clinical only", "Genomic only"), models)
set_key <- function(model, seed) paste(model, seed, sep = "|")
sets <- list()
grid_audit <- list()

register <- function(p, curves, ref, ibs_ref, model, seed) {
  need(p, c("patient_id", "outer_fold", "PFI_time_days", "PFI_event"))
  need(curves, c("patient_id", "outer_fold", "time_days",
                 "survival_probability", "IPCW_Brier_contribution"))
  stopifnot(nrow(p) == N, !anyDuplicated(p$patient_id),
            setequal(p$patient_id, co$patient_id), nrow(ref) == 5L,
            setequal(ref$outer_fold, 1:5), length(ibs_ref) == 1L,
            is.finite(ibs_ref))
  p <- p[match(co$patient_id, p$patient_id), ]
  stopifnot(all(p$outer_fold == co$outer_fold),
            all(p$PFI_time_days == co$PFI_time_days), all(p$PFI_event == co$PFI_event))
  score_col <- if (model == "10D_survival_forest") "risk_score" else "linear_predictor"
  need(p, score_col)
  lp <- p[[score_col]]
  stopifnot(all(is.finite(lp)))
  gi <- round(curves$time_days / (365 / 12)) + 1L
  stopifnot(all(gi %in% seq_along(grid)),
            max(abs(curves$time_days - grid[gi])) < tol,
            nrow(curves) == N * length(grid))
  ck <- paste(curves$patient_id, gi, sep = "|")
  target <- as.vector(outer(co$patient_id, seq_along(grid), paste, sep = "|"))
  stopifnot(!anyDuplicated(ck), setequal(ck, target))
  q <- curves[match(target, ck), ]
  stopifnot(all(q$outer_fold == rep(co$outer_fold, times = length(grid))))
  S <- matrix(q$survival_probability, N, length(grid))
  C <- matrix(q$IPCW_Brier_contribution, N, length(grid))
  stopifnot(all(is.finite(S)), all(S >= 0 & S <= 1),
            all(S[, -1] <= S[, -ncol(S)] + tol))
  P <- 1 - S
  reconstructed <- W * (Y - P)^2
  err <- max(abs(reconstructed - C))
  stopifnot(all(is.finite(C)), err < tol)
  for (j in seq_along(horizons)) {
    z <- h[h$model == model & h$seed_offset == seed &
             h$time_days == horizons[j], ]
    z <- z[match(co$patient_id, z$patient_id), ]
    stopifnot(nrow(z) == N, all(z$outer_fold == co$outer_fold),
              max(abs(P[, hidx[j]] - z$predicted_risk)) < tol,
              max(abs(C[, hidx[j]] - z$Brier_contribution)) < tol)
  }
  # Trapezoidal patient contribution, same 61-point grid as previous scripts.
  ibs <- rowSums(sweep((C[, -1] + C[, -ncol(C)]) / 2,
                      2, diff(grid), "*")) / max(grid)
  stopifnot(abs(mean(ibs) - ibs_ref) < tol)
  grid_audit[[length(grid_audit) + 1L]] <<- data.frame(
    model = model, seed_offset = seed, n_patients = N, n_grid = length(grid),
    max_grid_Brier_difference = err, reconstructed_pooled_IBS = mean(ibs),
    original_pooled_IBS = ibs_ref, passed = TRUE)
  sets[[set_key(model, seed)]] <<- list(model = model, seed = seed,
    lp = lp, P = P[, hidx, drop = FALSE], C = C, ibs = ibs,
    ref = ref[order(ref$outer_fold), ], ibs_ref = ibs_ref)
}
for (i in seq_along(base_stems)) {
  stem <- base_stems[i]
  register(read_result(stem, "out_of_fold_predictions"),
           read_result(stem, "out_of_fold_survival_curves"),
           read_result(stem, "outer_performance"),
           read_result(stem, "cross_fitted_IBS")$cross_fitted_IBS_0_to_5yr,
           base_names[i], 0L)
}
s13p <- read_result("transformer_sensitivity", "out_of_fold_predictions")
s13c <- read_result("transformer_sensitivity", "out_of_fold_survival_curves")
s13m <- read_result("transformer_sensitivity", "outer_performance")
s13i <- read_result("transformer_sensitivity", "cross_fitted_IBS")
pick13 <- function(x) x[x$model == "S13_inner_selected" &
                          x$run == "inner_selected" & x$seed_offset == 0L, ]
register(pick13(s13p), pick13(s13c), pick13(s13m),
         s13i$cross_fitted_IBS_0_to_5yr[s13i$model == "S13_inner_selected"],
         "13_inner_selected", 0L)
rm(s13p, s13c, s13m, s13i)
s14p <- read_result("transformer_long_ablation", "out_of_fold_predictions")
s14c <- read_result("transformer_long_ablation", "out_of_fold_survival_curves")
s14m <- read_result("transformer_long_ablation", "outer_performance")
s14i <- read_result("transformer_long_ablation", "cross_fitted_IBS")
for (v in variants) for (s in offsets) {
  pick <- function(x) x[x$variant == v & x$seed_offset == s, ]
  register(pick(s14p), pick(s14c), pick(s14m), pick(s14i)$cross_fitted_IBS, v, s)
}
rm(s14p, s14c, s14m, s14i)
stopifnot(length(sets) == 19L)
save_csv(bind(grid_audit), "full_grid_reproduction_audit")

# 5. Shared stratified bootstrap multiplicities --------------------------------
# One row per unique patient, one column per resample.
# Sample patients WITH replacement within outer test fold. Reuse the same
# counts across every model, metric, time horizon and seed. Column 1 = original.
set.seed(bootstrap_seed)
M <- matrix(1L, N, B + 1L, dimnames = list(co$patient_id, 0:B))
for (ix in folds) {
  M[ix, -1] <- rmultinom(B, size = length(ix), prob = rep(1, length(ix)))
  stopifnot(all(colSums(M[ix, , drop = FALSE]) == length(ix)))
}
stopifnot(all(colSums(M) == N), all(M >= 0), all(M[, 1] == 1L))
saveRDS(list(patient_ids = co$patient_id, outer_fold = co$outer_fold,
             multiplicities = M, bootstrap_seed = bootstrap_seed),
        file.path(results_dir, paste0(prefix, "bootstrap_multiplicities.rds")))
save_csv(data.frame(replicate = 0:B, n_drawn = colSums(M),
                    n_unique = colSums(M > 0)), "resampling_audit")

# 6. Pairwise matrices and bootstrap metric estimators -------------------------
# Risk comparisons remain WITHIN each fold. We never rank scores across folds.
# Harrell includes event-vs-censor ties in observed time; Uno uses strict later time.
quad <- function(A, counts) colSums(counts * (A %*% counts))
ratio <- function(num, den) ifelse(is.finite(den) & den > 0, num / den, NA_real_)
pair_design <- lapply(folds, function(ix) {
  t <- co$PFI_time_days[ix]; e <- co$PFI_event[ix]
  later <- outer(t, t, "<")
  tied_time <- outer(t, t, "==")
  har <- (later | (tied_time & outer(e == 1L, e == 0L, "&"))) * (e == 1L)
  uno_weight <- numeric(length(ix))
  ca <- e == 1L & t <= max(horizons)
  uno_weight[ca] <- 1 / Gevent[ix][ca]^2
  uno <- later * uno_weight
  auc <- lapply(seq_along(horizons), function(j) {
    ca <- e == 1L & t <= horizons[j]
    ct <- t > horizons[j]
    outer(W[ix, hidx[j]] * ca, as.numeric(ct), "*")
  })
  list(har = har, uno = uno, auc = auc, counts = M[ix, , drop = FALSE])
})
# Weighted logit calibration for each resample. No naive GLM standard errors.
fit_cal <- function(p, y, w) {
  known <- w > 0
  p <- p[known]; y <- y[known]; w <- w[known]
  if (sum(y == 1) < 5L || sum(y == 0) < 5L ||
      length(unique(p)) < 2L) return(c(NA_real_, NA_real_))
  lp <- qlogis(pmin(pmax(p, eps), 1 - eps))
  w <- w / mean(w)
  do_fit <- function(X, offset) {
    flagged <- FALSE
    fit <- tryCatch(withCallingHandlers(
      glm.fit(x = X, y = y, weights = w, offset = offset,
              family = quasibinomial(), control = glm.control(maxit = 200, epsilon = 1e-9)),
      warning = function(e) { flagged <<- TRUE; invokeRestart("muffleWarning") }),
      error = function(e) NULL)
    if (is.null(fit) || flagged || !isTRUE(fit$converged) ||
        isTRUE(fit$boundary) || any(!is.finite(fit$coefficients))) return(NULL)
    fit$coefficients
  }
  a <- do_fit(matrix(1, length(y), 1L), lp)
  b <- do_fit(cbind(1, lp), rep(0, length(y)))
  c(if (is.null(a)) NA_real_ else a[1], if (is.null(b)) NA_real_ else b[2])
}

eval_set <- function(z) {
  out <- matrix(NA_real_, B + 1L, length(metric_names),
                dimnames = list(NULL, metric_names))
  fold_array <- array(NA_real_, c(B + 1L, 5L, 9L),
    dimnames = list(NULL, 1:5, c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
                                paste0("AUC_", hl), paste0("Brier_", hl))))
  for (k in 1:5) {
    ix <- folds[[k]]; D <- pair_design[[k]]; m <- D$counts
    delta <- outer(z$lp[ix], z$lp[ix], "-")
    score_h <- ifelse(delta == 0, 0.5, as.numeric(delta > 0))
    score_u <- ifelse(abs(delta) <= tie_tol, 0.5, as.numeric(delta > 0))
    fold_array[, k, "harrell_C"] <- ratio(quad(D$har * score_h, m), quad(D$har, m))
    fold_array[, k, "ipcw_C_5yr"] <- ratio(quad(D$uno * score_u, m), quad(D$uno, m))
    fold_array[, k, "IBS_0_to_5yr"] <- as.vector(crossprod(m, z$ibs[ix])) / length(ix)
    for (j in seq_along(horizons)) {
      A <- D$auc[[j]]
      # Script 10D uses horizon risk for AUC, unlike Cox score-based AUC.
      auc_score <- score_u
      if (z$model == "10D_survival_forest") {
        ad <- outer(z$P[ix, j], z$P[ix, j], "-")
        auc_score <- ifelse(abs(ad) <= tie_tol, 0.5, as.numeric(ad > 0))
      }
      fold_array[, k, paste0("AUC_", hl[j])] <- ratio(quad(A * auc_score, m), quad(A, m))
      fold_array[, k, paste0("Brier_", hl[j])] <-
        as.vector(crossprod(m, z$C[ix, hidx[j]])) / length(ix)
    }
  }
  # Fold-macro means match previous discrimination and IBS summaries.
  for (nm in c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr", paste0("AUC_", hl)))
    out[, nm] <- rowMeans(fold_array[, , nm])
  # Patient-weighted absolute probability performance, matching Script 15.
  out[, "pooled_IBS"] <- as.vector(crossprod(M, z$ibs)) / N
  for (j in seq_along(horizons)) {
    out[, paste0("Brier_", hl[j])] <- as.vector(crossprod(M, z$C[, hidx[j]])) / N
    wt <- W[, hidx[j]]; y <- Y[, hidx[j]]; p <- z$P[, j]
    obs <- ratio(as.vector(crossprod(M, wt * y)), as.vector(crossprod(M, wt)))
    out[, paste0("risk_gap_", hl[j])] <- obs - as.vector(crossprod(M, p)) / N
    # Shared first B_cal bootstrap draws; column 1 is the original sample.
    for (b in seq_len(B_cal + 1L)) {
      fit <- fit_cal(p, y, wt * M[, b])
      out[b, paste0("calibration_intercept_", hl[j])] <- fit[1]
      out[b, paste0("calibration_slope_", hl[j])] <- fit[2]
    }
  }
  # Audit original-sample calculations against earlier frozen outputs.
  fold_audit <- bind(lapply(1:5, function(k) bind(lapply(dimnames(fold_array)[[3]],
    function(nm) {
      a <- fold_array[1, k, nm]; b <- z$ref[[nm]][k]
      data.frame(model = z$model, seed_offset = z$seed, outer_fold = k,
                 metric = nm, calculated = a, reference = b,
                 abs_difference = abs(a - b), passed = is.finite(a) &&
                   is.finite(b) && abs(a - b) < tol)
    }))))
  ref_audit <- list()
  for (j in seq_along(horizons)) {
    q <- m15[m15$model == z$model & m15$seed_offset == z$seed &
               m15$time_days == horizons[j], ]
    stopifnot(nrow(q) == 1L)
    ref <- c(Brier = q$Brier, risk_gap = q$risk_gap_IPCW_minus_mean_prediction,
             calibration_intercept = q$calibration_intercept,
             calibration_slope = q$calibration_slope)
    for (nm in names(ref)) {
      a <- out[1, paste0(nm, "_", hl[j])]
      b <- ref[[nm]]
      ref_audit[[length(ref_audit) + 1L]] <- data.frame(model = z$model,
        seed_offset = z$seed, time_days = horizons[j], metric = nm,
        calculated = a, reference = b, abs_difference = abs(a - b),
        passed = is.finite(a) && is.finite(b) && abs(a - b) < tol)
    }
  }
  list(draws = out, fold_audit = fold_audit, cal_audit = bind(ref_audit))
}

# 7. Evaluate all 19 saved prediction sets -------------------------------------
draws <- list(); fa <- list(); ca <- list()
for (id in names(sets)) {
  cat("Bootstrap evaluation:", id, "\n")
  z <- eval_set(sets[[id]])
  draws[[id]] <- z$draws
  fa[[id]] <- z$fold_audit
  ca[[id]] <- z$cal_audit
  # Preserve audit evidence even if an original-sample mismatch is found.
  save_csv(bind(fa), "outer_metric_reproduction_audit")
  save_csv(bind(ca), "calibration_reproduction_audit")
  if (!all(z$fold_audit$passed) || !all(z$cal_audit$passed))
    stop("Original-metric reproduction failed: ", id, ". Inspect saved audits.")
}
stopifnot(nrow(bind(fa)) == 19L * 5L * 9L, nrow(bind(ca)) == 19L * 3L * 4L)
save_csv(bind(lapply(names(draws), function(id) {
  z <- sets[[id]]
  data.frame(model = z$model, seed_offset = z$seed, replicate = 0:B,
             as.data.frame(draws[[id]]), check.names = FALSE)
})), "seed_specific_bootstrap_draws")

# 8. Fixed-model and seed-mean estimands ---------------------------------------
# Average METRICS across the same three seed-specific resamples, not predictions.
# Retain NA if any required seed fails; do not silently change the ensemble.
combined <- setNames(vector("list", length(models)), models)
for (v in models) {
  ids <- if (v %in% variants) set_key(v, offsets) else set_key(v, 0L)
  combined[[v]] <- Reduce("+", draws[ids]) / length(ids)
}
save_csv(bind(lapply(models, function(v)
  data.frame(model = v, replicate = 0:B, as.data.frame(combined[[v]]),
             check.names = FALSE))), "model_bootstrap_draws")

interval <- function(x, metric) {
  requested <- if (metric %in% cal_names) B_cal else B
  a <- x[seq_len(requested) + 1L]
  a <- a[is.finite(a)]
  ok <- length(a) >= ceiling(min_valid_fraction * requested)
  ci <- if (ok) unname(quantile(a, c(alpha / 2, 1 - alpha / 2), type = 7)) else c(NA, NA)
  data.frame(estimate = x[1], bootstrap_SE = if (ok) sd(a) else NA_real_,
             lower_95 = ci[1], upper_95 = ci[2], n_requested = requested,
             n_valid = length(a), valid_fraction = length(a) / requested,
             status = if (ok && is.finite(x[1])) "ok" else "not_estimable")
}
summary_set <- function(z) bind(lapply(metric_names, function(nm)
  cbind(data.frame(metric = nm), interval(z[, nm], nm))))
model_summary <- bind(lapply(models, function(v)
  cbind(data.frame(model = v, analysis = if (v %in% variants) "seed_mean" else "fixed"),
        summary_set(combined[[v]]))))
seed_summary <- bind(lapply(names(draws), function(id)
  cbind(data.frame(model = sets[[id]]$model, seed_offset = sets[[id]]$seed),
        summary_set(draws[[id]]))))
save_csv(model_summary, "model_confidence_intervals")
save_csv(seed_summary, "seed_specific_confidence_intervals")

# 9. Paired exploratory contrasts ---------------------------------------------
# Positive change = better for candidate. C/AUC higher; Brier/IBS lower;
# calibration intercept and risk gap closer to 0, slope closer to 1.
# All comparisons defined here; pointwise intervals are NOT multiplicity-adjusted.
# No p-values or confirmatory superiority claims from the reused outer data.
contrasts <- data.frame(
  candidate = c("11_original_transformer", "13_inner_selected",
                "14A_full_S12", "14A_full_S12", "14A_full_S12",
                "14A_full_S12", "14A_full_S12", "14C_clinical_only"),
  comparator = c("10A_clinical_ridge_cox", "10A_clinical_ridge_cox",
                 "10A_clinical_ridge_cox", "11_original_transformer",
                 "14B_no_attention", "14C_clinical_only", "14D_genomic_only",
                 "10A_clinical_ridge_cox"))
contrasts$contrast_id <- paste0("C", seq_len(nrow(contrasts)))
save_csv(contrasts, "contrast_design")

improvement <- function(a, b, nm) {
  if (nm %in% c("harrell_C", "ipcw_C_5yr", paste0("AUC_", hl))) return(a - b)
  if (grepl("^calibration_slope_", nm)) return(abs(b - 1) - abs(a - 1))
  if (grepl("^calibration_intercept_|^risk_gap_", nm)) return(abs(b) - abs(a))
  b - a
}
compare <- function(A, D, meta) bind(lapply(metric_names, function(nm) {
  diff <- improvement(A[, nm], D[, nm], nm)
  z <- interval(diff, nm)
  cbind(meta, data.frame(metric = nm, candidate_estimate = A[1, nm],
                         comparator_estimate = D[1, nm]),
        z, data.frame(interval_excludes_zero = if (is.na(z$lower_95) ||
          is.na(z$upper_95)) NA else z$lower_95 > 0 || z$upper_95 < 0))
}))
paired_summary <- bind(lapply(seq_len(nrow(contrasts)), function(i) {
  q <- contrasts[i, ]
  compare(combined[[q$candidate]], combined[[q$comparator]], q)
}))
save_csv(paired_summary, "paired_confidence_intervals")
# Seed-specific paired contrasts: same offsets when both are long-training.
seed_pair <- list()
for (i in seq_len(nrow(contrasts))) {
  q <- contrasts[i, ]
  so <- if (q$candidate %in% variants || q$comparator %in% variants) offsets else 0L
  for (s in so) {
    a <- if (q$candidate %in% variants) s else 0L
    b <- if (q$comparator %in% variants) s else 0L
    seed_pair[[length(seed_pair) + 1L]] <-
      compare(draws[[set_key(q$candidate, a)]], draws[[set_key(q$comparator, b)]],
              cbind(q, data.frame(candidate_seed = a, comparator_seed = b)))
  }
}
save_csv(bind(seed_pair), "paired_seed_confidence_intervals")

# 10. Time-dependent Brier curves with pointwise bootstrap intervals ------------
# Only pointwise intervals; no claim of simultaneous coverage over time.
mb <- t(M) / N
curve_draws <- lapply(sets, function(z) mb %*% z$C)
combined_curve <- setNames(lapply(models, function(v) {
  ids <- if (v %in% variants) set_key(v, offsets) else set_key(v, 0L)
  Reduce("+", curve_draws[ids]) / length(ids)
}), models)
curve_ci <- function(A) bind(lapply(seq_along(grid), function(j)
  cbind(data.frame(time_days = grid[j]), interval(A[, j], "Brier"))))
curve_summary <- bind(lapply(models, function(v)
  cbind(data.frame(model = v), curve_ci(combined_curve[[v]]))))
curve_pair <- bind(lapply(seq_len(nrow(contrasts)), function(i) {
  q <- contrasts[i, ]
  cbind(q, curve_ci(combined_curve[[q$comparator]] - combined_curve[[q$candidate]]))
}))
save_csv(curve_summary, "Brier_curve_confidence_intervals")
save_csv(curve_pair, "paired_Brier_curve_confidence_intervals")

# 11. Publication-quality figures ---------------------------------------------
forest <- function(d, labs, target = NA_real_, title, xlab) {
  ix <- rev(seq_len(nrow(d))); d <- d[ix, ]; labs <- labs[ix]
  xlim <- range(c(d$lower_95, d$upper_95, d$estimate, target), finite = TRUE)
  if (diff(xlim) < 1e-9) xlim <- xlim + c(-.01, .01)
  xlim <- xlim + c(-1, 1) * diff(xlim) * .08
  par(mar = c(4.8, 14, 4, 2), las = 1)
  plot(d$estimate, seq_len(nrow(d)), xlim = xlim, ylim = c(.5, nrow(d) + .5),
       yaxt = "n", ylab = "", xlab = xlab, main = title, pch = 19, col = "#1D4ED8")
  if (is.finite(target)) abline(v = target, col = "grey50", lty = 2)
  segments(d$lower_95, seq_len(nrow(d)), d$upper_95, seq_len(nrow(d)),
           col = "#1D4ED8", lwd = 2)
  points(d$estimate, seq_len(nrow(d)), pch = 19, col = "#1D4ED8")
  axis(2, at = seq_len(nrow(d)), labels = labs, las = 1, cex.axis = .78)
  mtext("Conditional, pointwise 95% percentile intervals", side = 3, line = .2, cex = .8)
}
pdf(file.path(results_dir, paste0(prefix, "model_confidence_intervals.pdf")),
    width = 11, height = 7)
for (nm in metric_names) {
  d <- model_summary[model_summary$metric == nm, ]; d <- d[match(models, d$model), ]
  target <- if (grepl("^calibration_slope_", nm)) 1 else
    if (grepl("^calibration_intercept_|^risk_gap_", nm)) 0 else NA_real_
  forest(d, unname(labels[d$model]), target, nm, "Metric estimate")
}
dev.off()
pdf(file.path(results_dir, paste0(prefix, "paired_confidence_intervals.pdf")),
    width = 12, height = 7)
for (nm in metric_names) {
  d <- paired_summary[paired_summary$metric == nm, ]
  forest(d, paste(d$contrast_id, labels[d$candidate], "vs", labels[d$comparator]),
         0, nm, "Improvement (positive favors candidate)")
}
dev.off()
pdf(file.path(results_dir, paste0(prefix, "paired_Brier_curves.pdf")), width = 9, height = 6)
for (i in seq_len(nrow(contrasts))) {
  q <- contrasts[i, ]; d <- curve_pair[curve_pair$contrast_id == q$contrast_id, ]
  par(mar = c(4.5, 4.5, 4, 1))
  plot(d$time_days / 365, d$estimate, type = "n",
       ylim = range(c(d$lower_95, d$upper_95, 0), finite = TRUE),
       xlab = "Years since diagnosis", ylab = "Brier improvement",
       main = paste(labels[q$candidate], "vs", labels[q$comparator]))
  polygon(c(d$time_days / 365, rev(d$time_days / 365)),
          c(d$lower_95, rev(d$upper_95)), col = "#DBEAFE", border = NA)
  abline(h = 0, lty = 2, col = "grey50")
  lines(d$time_days / 365, d$estimate, col = "#1D4ED8", lwd = 2)
  mtext("Pointwise 95% conditional intervals; positive favors candidate",
        side = 3, line = .25, cex = .8)
}
dev.off()

# 12. Reproducibility and interpretation ---------------------------------------
input_files <- unique(input_files)
save_csv(data.frame(file = basename(input_files), bytes = file.info(input_files)$size,
                    MD5 = unname(tools::md5sum(input_files))), "input_manifest")
save_csv(data.frame(setting = c("patients", "events", "folds", "B", "B_cal",
  "seed", "confidence_level", "minimum_valid_fraction", "resampling",
  "estimand", "seed_handling", "calibration", "multiplicity", "limitations"),
  value = c(N, sum(co$PFI_event), 5L, B, B_cal, bootstrap_seed, 1-alpha,
  min_valid_fraction, "Paired patient multiplicity bootstrap within fixed outer folds",
  "Conditional held-out prediction performance with fixed fitted models and censoring KM",
  "Fixed three-seed metric averages; no seed resampling or seed independence",
  "IPCW offset intercept, logistic slope, observed minus predicted gap; no spline ICI CI",
  "Exploratory pointwise intervals; no multiplicity adjustment or p-values",
  paste("Does not account for model fitting, preprocessing, tuning or estimated training G",
        "uncertainty; overlapping training sets; post hoc comparisons;",
        "temporal availability unverified; no external validation"))), "analysis_config")
capture.output(sessionInfo(), file = file.path(results_dir, "sessionInfo_statistical_uncertainty.txt"))
cat("\nSCRIPT 16 COMPLETED\n")
cat("Patients:", N, "| Events:", sum(co$PFI_event), "| Prediction sets:", length(sets), "\n")
cat("Bootstrap draws:", B, "| Calibration draws:", B_cal, "\n")
cat("Outer metric audits:", nrow(bind(fa)), "| Calibration audits:", nrow(bind(ca)), "\n")
cat("Model metric intervals:", nrow(model_summary), "| Paired intervals:", nrow(paired_summary), "\n")
cat("Non-estimable model intervals:", sum(model_summary$status != "ok"), "\n")
print(model_summary[model_summary$metric %in% c("harrell_C", "ipcw_C_5yr", "pooled_IBS"),
                    c("model", "metric", "estimate", "lower_95", "upper_95", "n_valid")],
      row.names = FALSE)
cat("\nResults saved in:", results_dir, "\n")
