# ==============================================================================
# SCRIPT 10C — CLINICAL-GENOMIC ELASTIC NET COX BASELINE
# TCGA-KIRC | Frozen 5 x 5 nested CV | Diagnosis-based PFI
# ==============================================================================
options(stringsAsFactors = FALSE)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
results_dir <- file.path(project_root, "results")
modeling_dir <- file.path(project_root, "data", "multimodal_modeling")
model_dir <- file.path(project_root, "data", "models", "multimodal_elastic_net_cox")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("survival", quietly = TRUE)) stop("Missing dependency. Run scripts/tools/install_dependencies.R first.")
# glmnet >= 5.0 permits explicit Efron ties, consistent with Script 10A.
installed <- installed.packages()
if (!"glmnet" %in% rownames(installed) ||
    package_version(installed["glmnet", "Version"]) < "5.0") {
  if ("glmnet" %in% loadedNamespaces())
    stop("Restart RStudio, install.packages('glmnet'), then rerun Script 10C.")
  stop("Missing or incompatible package. Run scripts/tools/install_dependencies.R first.")
}
library(survival)
library(glmnet)
stopifnot(packageVersion("glmnet") >= "5.0")
set.seed(2027)

# 1. Freeze experimental specification -----------------------------------------
alphas <- c(0.1, 0.5, 0.9, 1)
fractions <- exp(seq(0, log(0.01), length.out = 25))
horizons <- c(365, 1095, 1825)
horizon_labels <- c("1yr", "3yr", "5yr")
tau <- 1825
time_grid <- (0:60) * 365 / 12
min_G <- 0.05
tie_tol <- 1e-8
n_genes <- 2000L
clinical_features <- c("age_z", "gender_Male", "stage_II", "stage_III", "stage_IV",
                       "grade_G2", "grade_G3", "grade_G4")
n_clinical <- length(clinical_features)
prefix <- "TCGA_KIRC_multimodal_elastic_net_cox_"
write_result <- function(x, suffix) write.csv(
  x, file.path(results_dir, paste0(prefix, suffix, ".csv")),
  row.names = FALSE, na = "")
specification <- list(model = "multimodal_elastic_net_cox",
  features = "8 clinical + 2000 fold-specific, training-selected standardized genes",
  clinical_features = clinical_features,
  fusion = "early feature concatenation",
  clinical_scaling = "center and sample SD estimated from training only; SD=1 for constant predictors",
  penalty_factors = "equal positive penalties on standardized clinical and genomic predictors",
  alphas = alphas, lambda_fractions = fractions, ties = "efron",
  standardize = FALSE, selection = "minimum mean inner validation IBS",
  tie_break = "larger lambda fraction, then larger alpha",
  horizons_days = horizons, time_grid_days = time_grid, tau = tau,
  min_G = min_G, tie_tol = tie_tol, maxit = 1000000L, thresh = 1e-7,
  estimand = "retrospective diagnosis-based PFI; prediction-time availability unverified")
saveRDS(specification, file.path(model_dir, "specification.rds"))

# 2. Load frozen cohort and partitions ----------------------------------------
cohort <- read.csv(file.path(results_dir, "TCGA_KIRC_legacy_procurement_audit_529.csv"))
cohort$patient_id <- as.character(cohort$patient_id)
cohort$PFI_time_days <- as.numeric(cohort$PFI_time_days)
cohort$PFI_event <- as.integer(cohort$PFI_event)
stopifnot(nrow(cohort) == 529L, !anyDuplicated(cohort$patient_id),
  !anyNA(cohort[, c("patient_id", "PFI_time_days", "PFI_event")]),
  all(is.finite(cohort$PFI_time_days)), all(cohort$PFI_time_days > 0),
  all(cohort$PFI_event %in% 0:1), sum(cohort$PFI_event) == 159L)
partitions <- readRDS(file.path(project_root, "data", "experimental_design",
                               "TCGA_KIRC_nested_cv_partitions.rds"))
stopifnot(length(partitions) == 5L)
test_all <- unlist(lapply(partitions, function(x) as.character(x$test_ids)), use.names = FALSE)
stopifnot(length(test_all) == 529L, !anyDuplicated(test_all),
          setequal(test_all, cohort$patient_id))

# 3. Load fold-specific predictors; standardize clinical features on training only
load_split <- function(folder, ids) {
  ids <- as.character(ids)
  p <- readRDS(file.path(folder, "modeling_predictors.rds"))
  y <- as.data.frame(readRDS(file.path(folder, "survival_outcomes.rds")))
  pid <- as.character(p$patient_ids)
  oid <- as.character(y$patient_id)
  stopifnot(!anyDuplicated(ids), !anyDuplicated(pid), !anyDuplicated(oid),
            setequal(ids, pid), setequal(ids, oid))
  G <- as.matrix(p$genomic_genes)
  C <- as.matrix(p$clinical)
  stopifnot(nrow(G) == length(pid), ncol(G) == n_genes,
    !is.null(colnames(G)), !anyNA(colnames(G)), !anyDuplicated(colnames(G)),
    nrow(C) == length(pid), ncol(C) == n_clinical,
    !anyDuplicated(colnames(C)), setequal(colnames(C), clinical_features),
    !length(intersect(colnames(G), clinical_features)))
  for (X in list(G, C)) {
    if (!is.null(rownames(X)) && any(rownames(X) %in% pid))
      stopifnot(identical(as.character(rownames(X)), pid))
  }
  G <- G[match(ids, pid), , drop = FALSE]
  C <- C[match(ids, pid), clinical_features, drop = FALSE]
  storage.mode(G) <- "double"
  storage.mode(C) <- "double"
  rownames(G) <- ids
  rownames(C) <- ids
  stopifnot(all(is.finite(G)), all(is.finite(C)),
    all(C[, clinical_features[-1], drop = FALSE] %in% c(0, 1)),
    all(rowSums(C[, c("stage_II", "stage_III", "stage_IV")]) <= 1),
    all(rowSums(C[, c("grade_G2", "grade_G3", "grade_G4")]) <= 1))
  y <- y[match(ids, oid), , drop = FALSE]
  d <- data.frame(patient_id = ids,
    PFI_time_days = as.numeric(as.character(y$PFI_time_days)),
    PFI_event = as.integer(as.character(y$PFI_event)))
  ref <- cohort[match(ids, cohort$patient_id), ]
  stopifnot(!anyNA(d), all(d$PFI_time_days == ref$PFI_time_days),
            all(d$PFI_event == ref$PFI_event))
  list(G = G, C = C, y = d)
}

load_partition <- function(folder, train_ids, eval_ids) {
  stopifnot(!length(intersect(train_ids, eval_ids)))
  tr <- load_split(file.path(folder, "training"), train_ids)
  ev <- load_split(file.path(folder, "evaluation"), eval_ids)
  stopifnot(identical(colnames(tr$G), colnames(ev$G)),
    max(abs(colMeans(tr$G))) < 1e-6,
    max(abs(apply(tr$G, 2, sd) - 1)) < 1e-6,
    sum(tr$y$PFI_event) > 0, sum(ev$y$PFI_event) > 0)
  # Gene expression is already standardized by the earlier pipeline.
  # Scale binary clinical indicators and age using this training set only.
  mu <- colMeans(tr$C)
  raw_sd <- apply(tr$C, 2, sd)
  stopifnot(all(is.finite(raw_sd)), all(raw_sd >= 0))
  sigma <- raw_sd
  sigma[sigma == 0] <- 1
  scale_C <- function(C) sweep(sweep(C, 2, mu, "-"), 2, sigma, "/")
  Xtr <- cbind(scale_C(tr$C), tr$G)
  Xev <- cbind(scale_C(ev$C), ev$G)
  stopifnot(ncol(Xtr) == 2008L, ncol(Xev) == 2008L,
    identical(colnames(Xtr), colnames(Xev)), !anyDuplicated(colnames(Xtr)),
    all(is.finite(Xtr)), all(is.finite(Xev)))
  if (any(raw_sd == 0))
    cat("Constant clinical training features:", paste(names(raw_sd)[raw_sd == 0], collapse = ", "), "\n")
  list(tr = list(X = Xtr, y = tr$y), ev = list(X = Xev, y = ev$y),
    clinical_scaling = data.frame(feature = clinical_features,
      training_mean = unname(mu), training_SD = unname(raw_sd),
      applied_SD = unname(sigma), constant_training = unname(raw_sd == 0)))
}

# 4. Training-only censoring and held-out evaluation ---------------------------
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

# 5. Fit each training-only relative lambda path -------------------------------
fit_path <- function(tr, alpha) {
  y <- with(tr$y, Surv(PFI_time_days, PFI_event))
  run <- function(...) glmnet(tr$X, y, family = "cox", alpha = alpha,
    cox.ties = "efron", standardize = FALSE,
    penalty.factor = rep(1, ncol(tr$X)), maxit = 1000000L, thresh = 1e-7, ...)
  # Automatic path supplies a training-only lambda_max for this alpha.
  pilot <- run(nlambda = 5, lambda.min.ratio = 0.1)
  stopifnot(!is.null(pilot$lambda), length(pilot$lambda) >= 3L)
  lm <- pilot$lambda[1]
  stopifnot(is.finite(lm), lm > 0)
  requested <- lm * fractions
  notes <- character()
  fit <- withCallingHandlers(run(lambda = requested),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  # Only use exact returned grid points. Never interpolate failed fits.
  index <- vapply(requested, function(l) {
    z <- which(abs(log(fit$lambda / l)) < 1e-8)
    if (length(z) == 1L) z else NA_integer_
  }, integer(1))
  stopifnot(identical(rownames(fit$beta), colnames(tr$X)))
  list(fit = fit, lambda_max = lm, requested = requested,
       index = index, warnings = paste(notes, collapse = " | "))
}

# 6. Efron training baseline and vectorized validation IBS --------------------
path_predictions <- function(tr, ev, beta) {
  beta <- as.matrix(beta)
  center <- colMeans(tr$X)
  shift <- as.vector(crossprod(center, beta))
  lp_tr <- sweep(tr$X %*% beta, 2, shift, "-")
  lp_ev <- sweep(ev$X %*% beta, 2, shift, "-")
  risk_tr <- exp(lp_tr)
  risk_ev <- exp(lp_ev)
  time <- tr$y$PFI_time_days
  event <- tr$y$PFI_event
  et <- sort(unique(time[event == 1L]))
  L <- ncol(beta)
  H <- matrix(0, nrow = length(et), ncol = L)
  valid <- apply(is.finite(risk_tr) & risk_tr > 0, 2, all) &
           apply(is.finite(risk_ev) & risk_ev > 0, 2, all)
  # Invalid numerical paths are ineligible, not replaced by another model.
  risk_tr[, !valid] <- NA_real_
  risk_ev[, !valid] <- NA_real_
  for (i in seq_along(et)) {
    cases <- time == et[i] & event == 1L
    d <- sum(cases)
    total <- colSums(risk_tr[time >= et[i], , drop = FALSE])
    tied <- colSums(risk_tr[cases, , drop = FALSE])
    den <- sweep(-outer((seq_len(d) - 1) / d, tied), 2, total, "+")
    den[!is.finite(den) | den <= 0] <- NA_real_
    inc <- colSums(1 / den)
    H[i, ] <- inc + if (i == 1L) 0 else H[i - 1L, ]
  }
  H[!is.finite(H)] <- NA_real_
  grid_H <- rbind(rep(0, L), H)[findInterval(time_grid, et) + 1L, , drop = FALSE]
  list(lp = lp_ev, risk = risk_ev, H = H, grid_H = grid_H,
       event_times = et, center = center)
}
validation_IBS <- function(tr, ev, p, censor_fit) {
  L <- ncol(p$lp)
  B <- matrix(NA_real_, length(time_grid), L)
  for (j in seq_along(time_grid)) {
    t <- time_grid[j]
    case <- which(ev$y$PFI_event == 1L & ev$y$PFI_time_days <= t)
    control <- which(ev$y$PFI_time_days > t)
    gt <- get_G(censor_fit, t)
    gi <- get_G(censor_fit, ev$y$PFI_time_days[case], left = TRUE)
    if (t > max(tr$y$PFI_time_days) || !is.finite(gt) || gt < min_G ||
        any(!is.finite(gi) | gi < min_G)) next
    S <- exp(-sweep(p$risk, 2, p$grid_H[j, ], "*"))
    loss_case <- if (length(case)) {
      colSums(sweep(S[case, , drop = FALSE]^2, 1, gi, "/"))
    } else rep(0, L)
    loss_control <- if (length(control)) {
      colSums((1 - S[control, , drop = FALSE])^2) / gt
    } else rep(0, L)
    B[j, ] <- (loss_case + loss_control) / nrow(ev$y)
    B[j, colSums(!is.finite(S)) > 0] <- NA_real_
  }
  apply(B, 2, function(b) integrate_Brier(time_grid, b))
}
tune_partition <- function(split, k, j) {
  tr <- split$tr; ev <- split$ev
  censor_fit <- make_censor_KM(tr$y)
  do.call(rbind, lapply(alphas, function(a) {
    path <- fit_path(tr, a)
    tab <- data.frame(outer_fold = k, inner_fold = j, alpha = a,
      fraction_index = seq_along(fractions), lambda_fraction = fractions,
      lambda_max = path$lambda_max, lambda = path$requested,
      IBS_0_to_5yr = NA_real_, harrell_C = NA_real_,
      nonzero_clinical = NA_integer_, nonzero_genes = NA_integer_, nonzero_total = NA_integer_,
      status = "path_not_returned", fit_warnings = path$warnings)
    ok <- which(!is.na(path$index))
    if (length(ok)) {
      beta <- as.matrix(path$fit$beta[, path$index[ok], drop = FALSE])
      p <- path_predictions(tr, ev, beta)
      tab$IBS_0_to_5yr[ok] <- validation_IBS(tr, ev, p, censor_fit)
      clin <- rownames(beta) %in% clinical_features
      tab$nonzero_clinical[ok] <- colSums(beta[clin, , drop = FALSE] != 0)
      tab$nonzero_genes[ok] <- colSums(beta[!clin, , drop = FALSE] != 0)
      tab$nonzero_total[ok] <- colSums(beta != 0)
      tab$harrell_C[ok] <- vapply(seq_along(ok), function(i) {
        if (!all(is.finite(p$lp[, i]))) return(NA_real_)
        harrell(ev$y, p$lp[, i])$harrell_C
      }, numeric(1))
      tab$status[ok] <- ifelse(is.finite(tab$IBS_0_to_5yr[ok]),
                               "valid", "invalid_IBS")
    }
    cat("Outer", k, "inner", j, "| alpha", a, "| valid:",
        sum(tab$status == "valid"), "/", nrow(tab), "\n")
    tab
  }))
}
select_parameters <- function(tab, k) {
  grid <- expand.grid(alpha = alphas, fraction_index = seq_along(fractions))
  grid$outer_fold <- k
  grid$lambda_fraction <- fractions[grid$fraction_index]
  grid$valid_inner_folds <- 0L
  grid$mean_IBS <- grid$SD_IBS <- grid$mean_Harrell_C <- NA_real_
  for (i in seq_len(nrow(grid))) {
    z <- tab[tab$alpha == grid$alpha[i] &
             tab$fraction_index == grid$fraction_index[i], ]
    stopifnot(nrow(z) == 5L, !anyDuplicated(z$inner_fold))
    valid <- is.finite(z$IBS_0_to_5yr)
    grid$valid_inner_folds[i] <- sum(valid)
    if (all(valid)) {
      grid$mean_IBS[i] <- mean(z$IBS_0_to_5yr)
      grid$SD_IBS[i] <- sd(z$IBS_0_to_5yr)
      grid$mean_Harrell_C[i] <- mean(z$harrell_C)
    }
  }
  eligible <- which(grid$valid_inner_folds == 5L)
  if (!length(eligible)) stop("No complete candidate in outer fold ", k)
  best_ibs <- min(grid$mean_IBS[eligible])
  tied <- eligible[grid$mean_IBS[eligible] <= best_ibs + 1e-10]
  best <- tied[order(-grid$lambda_fraction[tied], -grid$alpha[tied])][1]
  grid$selected <- seq_len(nrow(grid)) == best
  list(grid = grid, chosen = grid[best, , drop = FALSE])
}

# 7. Refit selected model; evaluate untouched outer test data ------------------
refit_outer <- function(split, chosen, k) {
  tr <- split$tr; ev <- split$ev
  train <- tr$y; eval <- ev$y
  path <- fit_path(tr, chosen$alpha)
  i <- chosen$fraction_index
  m <- path$index[i]
  if (is.na(m)) stop("Selected lambda not converged in outer fold ", k)
  beta <- as.matrix(path$fit$beta[, m, drop = FALSE])
  p <- path_predictions(tr, ev, beta)
  S <- exp(-outer(p$risk[, 1], p$grid_H[, 1]))
  stopifnot(all(is.finite(S)), all(S >= 0 & S <= 1),
    all(S[, -1] <= S[, -ncol(S)] + 1e-12))
  null_fit <- survfit(Surv(PFI_time_days, PFI_event) ~ 1, data = train)
  pred <- list(lp = as.vector(p$lp), survival = S,
    null_survival = step_value(null_fit$time, null_fit$surv, time_grid))
  censor_fit <- make_censor_KM(train)
  eval_KM <- survfit(Surv(PFI_time_days, PFI_event) ~ 1, data = eval)
  tm <- lapply(seq_along(time_grid), function(j)
    evaluate_time(train, eval, pred, censor_fit, eval_KM, j))
  curves <- do.call(rbind, lapply(tm, function(z) z$metrics))
  curves$outer_fold <- k
  ix <- match(horizons, time_grid)
  stopifnot(!anyNA(ix))
  cc <- harrell(eval, pred$lp)
  ibs <- integrate_Brier(time_grid, curves$Brier)
  null_ibs <- integrate_Brier(time_grid, curves$null_Brier)
  metrics <- data.frame(model = "multimodal_elastic_net_cox", outer_fold = k,
    alpha = chosen$alpha, lambda_fraction = chosen$lambda_fraction,
    lambda_max = path$lambda_max, lambda = path$fit$lambda[m],
    nonzero_clinical = sum(beta[rownames(beta) %in% clinical_features, ] != 0),
    nonzero_genes = sum(beta[!rownames(beta) %in% clinical_features, ] != 0),
    nonzero_total = sum(beta != 0), n_train = nrow(train),
    train_events = sum(train$PFI_event), n_eval = nrow(eval),
    eval_events = sum(eval$PFI_event), harrell_C = cc$harrell_C,
    comparable_pairs = cc$comparable_pairs,
    ipcw_C_5yr = ipcw_concordance(train, eval, pred$lp, censor_fit),
    IBS_0_to_5yr = ibs, null_IBS_0_to_5yr = null_ibs,
    IBS_skill = if (is.finite(null_ibs) && null_ibs > 0) 1 - ibs / null_ibs else NA_real_,
    fit_warnings = path$warnings)
  oof <- eval
  oof$outer_fold <- k
  oof$linear_predictor <- pred$lp
  oof$relative_risk <- as.vector(p$risk)
  for (h in seq_along(horizons)) {
    metrics[[paste0("AUC_", horizon_labels[h])]] <- curves$AUC[ix[h]]
    metrics[[paste0("Brier_", horizon_labels[h])]] <- curves$Brier[ix[h]]
    metrics[[paste0("null_Brier_", horizon_labels[h])]] <- curves$null_Brier[ix[h]]
    metrics[[paste0("G_", horizon_labels[h])]] <- curves$G_training[ix[h]]
    oof[[paste0("survival_", horizon_labels[h])]] <- S[, ix[h]]
    oof[[paste0("risk_", horizon_labels[h])]] <- 1 - S[, ix[h]]
    oof[[paste0("IPCW_Brier_contribution_", horizon_labels[h])]] <- tm[[ix[h]]]$contribution
  }
  long <- data.frame(patient_id = rep(eval$patient_id, times = length(time_grid)),
    outer_fold = k, time_days = rep(time_grid, each = nrow(eval)),
    survival_probability = as.vector(S),
    IPCW_Brier_contribution = unlist(lapply(tm, function(z) z$contribution)))
  coefficients <- data.frame(outer_fold = k, feature = rownames(beta),
    modality = ifelse(rownames(beta) %in% clinical_features, "clinical", "genomic"),
    coefficient = as.vector(beta), nonzero = as.vector(beta != 0))
  # Clinical coefficients are on standardized units. Convert to the original
  # already-preprocessed clinical feature scale for descriptive reporting.
  clinical_coefs <- coefficients[coefficients$modality == "clinical", ]
  clinical_coefs$applied_SD <- split$clinical_scaling$applied_SD[
    match(clinical_coefs$feature, split$clinical_scaling$feature)]
  clinical_coefs$coefficient_original_scale <-
    clinical_coefs$coefficient / clinical_coefs$applied_SD
  clinical_coefs$HR_original_scale <- exp(clinical_coefs$coefficient_original_scale)
  folder <- file.path(model_dir, paste0("outer_fold_", k))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(model = path$fit, selected = chosen, actual_lambda = path$fit$lambda[m],
    beta = beta, features = rownames(beta), clinical_features = clinical_features,
    genes = rownames(beta)[!rownames(beta) %in% clinical_features],
    clinical_scaling = split$clinical_scaling, training_ids = train$patient_id,
    training_center = p$center, training_censor_KM = censor_fit,
    baseline_cumulative_hazard = data.frame(time = p$event_times, hazard = p$H[, 1]),
    specification = specification), file.path(folder, "multimodal_elastic_net_cox_fit.rds"))
  write.csv(oof, file.path(folder, "held_out_predictions.csv"), row.names = FALSE)
  cat("OUTER", k, "| alpha:", chosen$alpha, "| lambda:", signif(path$fit$lambda[m], 4),
      "| clinical:", metrics$nonzero_clinical, "| genes:", metrics$nonzero_genes,
      "| C:", round(cc$harrell_C, 4),
      "| IBS:", round(ibs, 4), "\n")
  list(metrics = metrics, curves = curves, predictions = oof,
       long = long, coefficients = coefficients, clinical_coefficients = clinical_coefs,
       clinical_scaling = transform(split$clinical_scaling, outer_fold = k))
}

# 8. Execute frozen 5 x 5 nested cross-validation ------------------------------
inner_results <- tuning_results <- choices <- outer_results <- inner_scaling <- list()
for (k in seq_len(5L)) {
  fold <- partitions[[k]]
  dev <- as.character(fold$development_ids); test <- as.character(fold$test_ids)
  stopifnot(!anyDuplicated(dev), !anyDuplicated(test), !length(intersect(dev, test)),
    setequal(c(dev, test), cohort$patient_id), length(fold$inner_partitions) == 5L)
  val_all <- unlist(lapply(fold$inner_partitions, function(x)
    as.character(x$validation_ids)), use.names = FALSE)
  stopifnot(!anyDuplicated(val_all), setequal(val_all, dev))
  root <- file.path(modeling_dir, paste0("outer_fold_", k))
  temp <- vector("list", 5L)
  for (j in seq_len(5L)) {
    sub <- fold$inner_partitions[[j]]
    tr <- as.character(sub$train_ids); va <- as.character(sub$validation_ids)
    stopifnot(!anyDuplicated(tr), !anyDuplicated(va), !length(intersect(tr, va)),
      setequal(c(tr, va), dev), !length(intersect(c(tr, va), test)))
    split <- load_partition(file.path(root, paste0("inner_fold_", j)), tr, va)
    inner_scaling[[paste(k, j, sep = "_")]] <- transform(
      split$clinical_scaling, outer_fold = k, inner_fold = j)
    temp[[j]] <- tune_partition(split, k, j)
    rm(split)
  }
  inner_results[[k]] <- do.call(rbind, temp)
  selection <- select_parameters(inner_results[[k]], k)
  tuning_results[[k]] <- selection$grid
  choices[[k]] <- selection$chosen
  # Save the selection BEFORE reading any outer test representation.
  folder <- file.path(model_dir, paste0("outer_fold_", k))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  write.csv(inner_results[[k]], file.path(folder, "inner_tuning.csv"), row.names = FALSE)
  saveRDS(selection, file.path(folder, "inner_selection.rds"))
  outer_results[[k]] <- refit_outer(load_partition(file.path(root, "outer_refit"),
    dev, test), choices[[k]], k)
  gc()
}

# 9. Consolidate complete held-out results ------------------------------------
bind_field <- function(x, f) do.call(rbind, lapply(x, function(y) y[[f]]))
outer_metrics <- bind_field(outer_results, "metrics")
curves <- bind_field(outer_results, "curves")
oof <- bind_field(outer_results, "predictions")
oof_long <- bind_field(outer_results, "long")
coefs <- bind_field(outer_results, "coefficients")
clinical_coefs <- bind_field(outer_results, "clinical_coefficients")
clinical_scaling <- bind_field(outer_results, "clinical_scaling")
gene_coefs <- coefs[coefs$modality == "genomic", ]
gene_coefs$gene <- gene_coefs$feature
stopifnot(nrow(coefs) == 5L * 2008L, nrow(clinical_coefs) == 40L,
          nrow(gene_coefs) == 10000L, !anyDuplicated(coefs[, c("outer_fold", "feature")]))
inner <- do.call(rbind, inner_results)
tuning <- do.call(rbind, tuning_results)
selected <- do.call(rbind, choices)
stopifnot(nrow(inner) == 2500L, nrow(tuning) == 500L, nrow(selected) == 5L,
  nrow(outer_metrics) == 5L, nrow(oof) == 529L, !anyDuplicated(oof$patient_id),
  setequal(oof$patient_id, cohort$patient_id), sum(oof$PFI_event) == 159L,
  nrow(oof_long) == 529L * length(time_grid),
  !anyDuplicated(oof_long[, c("patient_id", "time_days")]))
for (k in 1:5) stopifnot(setequal(oof$patient_id[oof$outer_fold == k], partitions[[k]]$test_ids))
oof <- oof[match(cohort$patient_id, oof$patient_id), ]
stopifnot(all(oof$PFI_event == cohort$PFI_event), all(oof$PFI_time_days == cohort$PFI_time_days))
# Descriptive stability: preselection and nonzero coefficients are distinct.
stability <- aggregate(cbind(preselected = rep(1L, nrow(gene_coefs)),
  nonzero = as.integer(gene_coefs$nonzero)) ~ gene, data = gene_coefs, FUN = sum)
stability$nonzero_fraction_of_all_folds <- stability$nonzero / 5
stability$nonzero_fraction_when_preselected <- stability$nonzero / stability$preselected
stability <- stability[order(-stability$nonzero, -stability$preselected, stability$gene), ]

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

# 10. Save results and fitted models ------------------------------------------
write_result(inner, "inner_tuning_results")
write_result(tuning, "inner_tuning_summary")
write_result(selected, "selected_hyperparameters")
write_result(outer_metrics, "outer_performance")
write_result(summary_tbl, "performance_summary")
write_result(oof, "out_of_fold_predictions")
write_result(oof_long, "out_of_fold_survival_curves")
write_result(curves, "outer_time_dependent_metrics")
write_result(pooled_brier, "cross_fitted_Brier_curve")
write_result(coefs, "outer_coefficients")
write_result(clinical_coefs, "outer_clinical_coefficients")
write_result(clinical_scaling, "outer_clinical_scaling")
write_result(do.call(rbind, inner_scaling), "inner_clinical_scaling")
write_result(gene_coefs, "outer_gene_coefficients")
write_result(stability, "gene_selection_stability")
write_result(data.frame(n_patients = nrow(oof), events = sum(oof$PFI_event),
  cross_fitted_IBS_0_to_5yr = pooled_ibs,
  valid_outer_folds = sum(is.finite(outer_metrics$IBS_0_to_5yr))), "cross_fitted_IBS")
saveRDS(list(specification = specification, selected = selected,
  inner = inner, tuning = tuning, outer = outer_metrics, summary = summary_tbl,
  predictions = oof), file.path(model_dir, "multimodal_elastic_net_cox_cv_results.rds"))
capture.output(sessionInfo(), file = file.path(results_dir, "sessionInfo_multimodal_elastic_net_cox.txt"))

# 11. Compare completed baselines on exactly the same outer patients ----------
baseline_names <- c("clinical_ridge_cox", "genomic_elastic_net_cox")
comparison_metrics <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
                        paste0("AUC_", horizon_labels), paste0("Brier_", horizon_labels))
comparison <- data.frame(model = "multimodal_elastic_net_cox", summary_tbl)
paired <- list()
for (name in baseline_names) {
  stem <- file.path(results_dir, paste0("TCGA_KIRC_", name, "_"))
  files <- paste0(stem, c("outer_performance.csv", "out_of_fold_predictions.csv",
                         "performance_summary.csv"))
  if (!all(file.exists(files))) {
    warning("Baseline outputs unavailable for comparison: ", name)
    next
  }
  base <- read.csv(files[1])
  bp <- read.csv(files[2])
  bs <- read.csv(files[3])
  stopifnot(nrow(bp) == 529L, !anyDuplicated(bp$patient_id),
    setequal(bp$patient_id, oof$patient_id), nrow(base) == 5L,
    !anyDuplicated(base$outer_fold), setequal(base$outer_fold, 1:5),
    setequal(bs$metric, summary_tbl$metric), !anyDuplicated(bs$metric))
  bp <- bp[match(oof$patient_id, bp$patient_id), ]
  stopifnot(all(bp$outer_fold == oof$outer_fold),
    all(bp$PFI_time_days == oof$PFI_time_days), all(bp$PFI_event == oof$PFI_event))
  base <- base[match(outer_metrics$outer_fold, base$outer_fold), ]
  stopifnot(all(base$n_eval == outer_metrics$n_eval),
    all(base$eval_events == outer_metrics$eval_events))
  comparison <- rbind(comparison, data.frame(model = name, bs[, names(summary_tbl)]))
  paired[[name]] <- do.call(rbind, lapply(comparison_metrics, function(m) {
    delta <- outer_metrics[[m]] - base[[m]]
    data.frame(baseline = name, outer_fold = outer_metrics$outer_fold,
      metric = m, baseline_value = base[[m]], multimodal_value = outer_metrics[[m]],
      difference = delta,
      improvement = if (grepl("IBS|Brier", m)) -delta else delta)
  }))
}
write_result(comparison, "baseline_comparison")
if (length(paired)) write_result(do.call(rbind, paired), "paired_fold_comparison")
# Paired differences are descriptive; overlapping CV training sets are not independent.

# 12. Publication-ready diagnostic figures ------------------------------------
pdf(file.path(results_dir, paste0(prefix, "outer_discrimination.pdf")), width = 8, height = 5)
barplot(outer_metrics$harrell_C, names.arg = paste("Fold", 1:5),
  ylim = c(0, 1), col = "#2563EB", border = NA, ylab = "Harrell concordance",
  main = "Multimodal elastic net Cox: outer test folds")
abline(h = 0.5, lty = 2, col = "grey50")
dev.off()
pdf(file.path(results_dir, paste0(prefix, "Brier_curves.pdf")), width = 8, height = 5)
plot(NA, xlim = c(0, 5), ylim = c(0, max(c(0.25, curves$Brier, curves$null_Brier), na.rm = TRUE) * 1.1),
  xlab = "Years since diagnosis", ylab = "IPCW Brier score",
  main = "Multimodal elastic net Cox: held-out Brier curves")
for (k in 1:5) {
  z <- curves[curves$outer_fold == k, ]
  lines(z$time_days / 365, z$Brier, col = "#93C5FD")
  lines(z$time_days / 365, z$null_Brier, col = "grey75", lty = 2)
}
lines(pooled_brier$time_days / 365, pooled_brier$cross_fitted_Brier,
  col = "#1D4ED8", lwd = 3)
legend("topleft", c("Multimodal fold", "Training KM null fold", "Cross-fitted multimodal"),
  col = c("#93C5FD", "grey75", "#1D4ED8"), lty = c(1, 2, 1), lwd = c(1, 1, 3), bty = "n")
dev.off()
cat("\n============== MULTIMODAL ELASTIC NET COX RESULTS ==============\n")
print(selected, row.names = FALSE)
print(outer_metrics, row.names = FALSE)
print(summary_tbl, row.names = FALSE)
cat("\n============= BASELINE COMPARISON =============\n")
print(comparison[comparison$metric %in% comparison_metrics, ], row.names = FALSE)
cat("\nCross-fitted IBS:", pooled_ibs,
    "\nUnique outer-test patients:", nrow(oof), "| Events:", sum(oof$PFI_event),
    "\nResults:", results_dir, "\n")
