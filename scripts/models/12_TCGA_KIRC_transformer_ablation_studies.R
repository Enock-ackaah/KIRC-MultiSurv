# ==============================================================================
# SCRIPT 12 — MATCHED MULTIMODAL TRANSFORMER ABLATION STUDIES
# TCGA-KIRC | 529 patients | 159 events | Frozen 5 x 5 nested CV
# ==============================================================================
options(stringsAsFactors = FALSE)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
results_dir <- file.path(project_root, "results")
modeling_dir <- file.path(project_root, "data", "multimodal_modeling")
model_dir <- file.path(project_root, "data", "models", "transformer_ablation")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
for (pkg in c("survival", "torch")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Missing or incompatible package. Run scripts/tools/install_dependencies.R first.")
}
library(survival)
library(torch)
if (!torch_is_installed()) {

  stop("Torch backend missing. Run scripts/tools/install_dependencies.R and restart R.")
}

# 1. Frozen model and hyperparameter specification ----------------------------
threads <- 2L
torch_set_num_threads(threads)
set.seed(2027)
torch_manual_seed(2027L)
resume <- TRUE
widths <- c(8L, 16L)
decays <- c(0.001, 0.01)
epoch_grid <- c(10L, 25L, 50L)
dropout <- 0.30
learning_rate <- 0.001
path_grid <- expand.grid(width = widths, weight_decay = decays)
path_grid$path_id <- seq_len(nrow(path_grid))
grid <- do.call(rbind, lapply(seq_len(nrow(path_grid)), function(i)
  data.frame(path_grid[i, ], epochs = epoch_grid)))
grid$candidate <- seq_len(nrow(grid))
horizons <- c(365, 1095, 1825)
horizon_labels <- c("1yr", "3yr", "5yr")
tau <- 1825
time_grid <- (0:60) * 365 / 12
min_G <- 0.05
tie_tol <- 1e-8
n_genes <- 2000L
n_pcs <- 50L
pc_group_size <- 10L
n_genomic_tokens <- n_pcs %/% pc_group_size
n_heads <- 2L
residual_penalty <- 0.01
anchor_theta <- 1
stopifnot(n_pcs %% pc_group_size == 0L, all(widths %% n_heads == 0L))
clinical_features <- c("age_z", "gender_Male", "stage_II", "stage_III", "stage_IV",
                       "grade_G2", "grade_G3", "grade_G4")
n_clinical <- length(clinical_features)
prefix <- "TCGA_KIRC_transformer_ablation_"
write_result <- function(x, suffix) write.csv(
  x, file.path(results_dir, paste0(prefix, suffix, ".csv")),
  row.names = FALSE, na = "")

# Full reference: Script 11; five new models, two analyses for each.
# 12D1 preserves the clinical anchor but removes the clinical TOKEN branch.
# 12D2 is truly genomic-only: neither clinical tokens nor clinical offset.
variants <- data.frame(
  variant = c("12A_no_attention", "12B_no_anchor", "12C_clinical_only",
              "12D1_genomic_with_anchor", "12D2_genomic_only"),
  attention = c(FALSE, TRUE, TRUE, TRUE, TRUE),
  clinical_tokens = c(TRUE, TRUE, TRUE, FALSE, FALSE),
  genomic_tokens = c(TRUE, TRUE, FALSE, TRUE, TRUE),
  anchor = c(TRUE, FALSE, TRUE, TRUE, FALSE),
  stringsAsFactors = FALSE
)
full_cfg <- data.frame(variant = "11_full_transformer", attention = TRUE,
  clinical_tokens = TRUE, genomic_tokens = TRUE, anchor = TRUE)
variants <- transform(variants, variant = as.character(variant))
full_id <- full_cfg$variant[1]
analyses <- c("matched_config", "retuned")
specification <- list(
  workflow_version = "12-1", reference = "Script 11, not reselected",
  variants = variants, full_configuration = full_cfg, analyses = analyses,
  design = "Primary: same Script 11 selected width/decay/epochs per outer fold; secondary: separately tuned within frozen inner folds",
  no_attention_control = "four width-to-width linear maps, token-wise with ReLU; identical parameter count to attention sublayer; no cross-token mixing",
  clinical_only = "clinical tokens and clinical anchor; genomic tokens excluded",
  genomic_with_anchor = "genomic tokens only in neural branch; fixed clinical offset retained",
  genomic_only = "genomic tokens only; no clinical offset",
  input = "8 preprocessed clinical features, training-only 50 PCs from same 2000 selected genes",
  clinical_features = clinical_features, n_pcs = n_pcs,
  pc_group_size = pc_group_size, n_heads = n_heads,
  anchor_theta = anchor_theta, residual_penalty = residual_penalty,
  anchor_fit = "training-only clinical Ridge Cox (theta=1, scale=FALSE, Efron)",
  objective = "negative Efron partial log-likelihood per event plus 0.01 mean squared neural output; same objective and budget for every variant",
  grid = grid, dropout = dropout, learning_rate = learning_rate, threads = threads,
  selection = "minimum mean validation IBS across all 5 inner folds",
  tie_break = "fewer epochs then smaller width then larger weight decay",
  seed_rule = "same as Script 11; 2027 + 10000*k + 100*j + path_id",
  horizons_days = horizons, time_grid_days = time_grid, tau = tau,
  min_G = min_G, tie_tol = tie_tol,
  torch_version = as.character(packageVersion("torch")),
  survival_version = as.character(packageVersion("survival")),
  R_version = R.version.string,
  interpretation = "exploratory within-cohort matched ablations, not independent validation or significance testing",
  estimand = "retrospective diagnosis-based PFI; prediction-time availability unverified")
saveRDS(specification, file.path(model_dir, "specification.rds"))
write_result(variants, "design")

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


# Load the original Script 11 reference outputs. They remain unchanged.
ref_prefix <- file.path(results_dir, "TCGA_KIRC_multimodal_transformer_cox_")
read_reference <- function(suffix) {
  f <- paste0(ref_prefix, suffix, ".csv")
  if (!file.exists(f)) stop("Complete Script 11 first; missing ", f)
  read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
}
full_choices <- read_reference("selected_hyperparameters")
full_outer <- read_reference("outer_performance")
full_oof <- read_reference("out_of_fold_predictions")
full_long <- read_reference("out_of_fold_survival_curves")
full_curves <- read_reference("outer_time_dependent_metrics")
full_summary <- read_reference("performance_summary")
full_brier <- read_reference("cross_fitted_Brier_curve")
ref_inner_pc <- read_reference("inner_PCA_audit")
ref_outer_pc <- read_reference("outer_PCA_audit")
ref_inner_scale <- read_reference("inner_clinical_scaling")
ref_outer_scale <- read_reference("outer_clinical_scaling")
ref_anchor_coef <- read_reference("outer_anchor_coefficients")
stopifnot(nrow(ref_inner_pc) == 25L*n_pcs, nrow(ref_outer_pc) == 5L*n_pcs,
  nrow(ref_inner_scale) == 25L*n_clinical, nrow(ref_outer_scale) == 5L*n_clinical,
  nrow(ref_anchor_coef) == 5L*n_clinical)
stopifnot(nrow(full_choices) == 5L, nrow(full_outer) == 5L,
  !anyDuplicated(full_choices$outer_fold), !anyDuplicated(full_outer$outer_fold),
  setequal(full_choices$outer_fold, 1:5), setequal(full_outer$outer_fold, 1:5),
  all(full_choices$selected), all(full_choices$valid_inner_folds == 5L),
  nrow(full_oof) == 529L, !anyDuplicated(full_oof$patient_id),
  setequal(full_oof$patient_id, cohort$patient_id),
  nrow(full_long) == 529L * length(time_grid),
  !anyDuplicated(full_long[, c("patient_id", "time_days")]),
  all(is.finite(full_long$survival_probability)),
  all(full_long$survival_probability >= 0 & full_long$survival_probability <= 1),
  all(is.finite(full_long$IPCW_Brier_contribution)),
  nrow(full_brier) == length(time_grid), all(full_brier$n_supported == 529L),
  nrow(full_curves) == 5L * length(time_grid))
full_oof <- full_oof[match(cohort$patient_id, full_oof$patient_id), ]
stopifnot(all(full_oof$PFI_time_days == cohort$PFI_time_days),
  all(full_oof$PFI_event == cohort$PFI_event),
  all(full_oof$outer_fold %in% 1:5))
for (k in 1:5) {
  stopifnot(setequal(full_oof$patient_id[full_oof$outer_fold == k], partitions[[k]]$test_ids))
  cc <- full_choices[full_choices$outer_fold == k, ]
  fo <- full_outer[full_outer$outer_fold == k, ]
  hit <- grid[grid$candidate == cc$candidate, ]
  stopifnot(nrow(hit) == 1L, hit$path_id == cc$path_id,
    hit$width == cc$width, hit$weight_decay == cc$weight_decay,
    hit$epochs == cc$epochs, fo$width == cc$width,
    fo$weight_decay == cc$weight_decay, fo$epochs == cc$epochs,
    fo$n_eval == length(partitions[[k]]$test_ids))
}
# Prevent rounded time labels from causing failed joins: snap back to exact grid.
snap_time <- function(x) {
  idx <- vapply(x, function(t) which.min(abs(time_grid - t)), integer(1))
  stopifnot(all(abs(time_grid[idx] - x) < 1e-7))
  time_grid[idx]
}
full_long$time_days <- snap_time(full_long$time_days)
full_curves$time_days <- snap_time(full_curves$time_days)
full_brier$time_days <- snap_time(full_brier$time_days)
stopifnot(setequal(unique(full_long$time_days), time_grid),
  all(table(full_long$patient_id) == length(time_grid)),
  !anyDuplicated(full_long[, c("patient_id", "time_days")]),
  all(full_long$outer_fold == full_oof$outer_fold[match(full_long$patient_id, full_oof$patient_id)]))
reference_hashes <- unname(tools::md5sum(paste0(ref_prefix, c(
  "selected_hyperparameters.csv", "outer_performance.csv", "out_of_fold_predictions.csv",
  "out_of_fold_survival_curves.csv", "outer_time_dependent_metrics.csv",
  "performance_summary.csv", "cross_fitted_Brier_curve.csv",
  "inner_PCA_audit.csv", "outer_PCA_audit.csv", "inner_clinical_scaling.csv",
  "outer_clinical_scaling.csv", "outer_anchor_coefficients.csv"))))
stopifnot(!anyNA(reference_hashes))
specification$reference_hashes <- reference_hashes
saveRDS(specification, file.path(model_dir, "specification.rds"))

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

# Fit the same fixed clinical Ridge Cox specification used by Script 10A;
# training partition only, with no access to validation/test outcomes.
fit_clinical_anchor <- function(C, y) {
  d <- y
  d$clinical_matrix <- I(C)
  notes <- character()
  f <- withCallingHandlers(
    coxph(Surv(PFI_time_days, PFI_event) ~
      ridge(clinical_matrix, theta = anchor_theta, scale = FALSE),
      data = d, ties = "efron", singular.ok = FALSE,
      x = TRUE, y = TRUE, model = TRUE, control = coxph.control(iter.max = 100)),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  if (length(notes) || any(!is.finite(coef(f))) || any(f$iter >= 100))
    stop("Clinical anchor convergence failure: ", paste(notes, collapse = " | "))
  stopifnot(length(coef(f)) == n_clinical)
  setNames(as.numeric(coef(f)), clinical_features)
}

load_partition <- function(folder, train_ids, eval_ids) {
  stopifnot(!length(intersect(train_ids, eval_ids)))
  tr <- load_split(file.path(folder, "training"), train_ids)
  ev <- load_split(file.path(folder, "evaluation"), eval_ids)
  stopifnot(identical(colnames(tr$G), colnames(ev$G)),
    max(abs(colMeans(tr$G))) < 1e-6,
    max(abs(apply(tr$G, 2, sd) - 1)) < 1e-6,
    sum(tr$y$PFI_event) > 0, sum(ev$y$PFI_event) > 0,
    nrow(tr$G) > n_pcs)

  # Anchor uses the original preprocessed clinical values, as in 10A.
  beta <- fit_clinical_anchor(tr$C, tr$y)
  anchor_tr <- as.vector(tr$C %*% beta)
  anchor_ev <- as.vector(ev$C %*% beta)

  # Clinical tokens use training-only scaling.
  mu <- colMeans(tr$C)
  raw_sd <- apply(tr$C, 2, sd)
  stopifnot(all(is.finite(raw_sd)), all(raw_sd >= 0))
  sigma <- raw_sd
  sigma[sigma == 0] <- 1
  scale_C <- function(C) sweep(sweep(C, 2, mu, "-"), 2, sigma, "/")

  # PCA is recomputed WITHIN this training partition from its 2000 genes.
  # The validation/test matrix is projected through the fitted rotation only.
  pca <- prcomp(tr$G, center = FALSE, scale. = FALSE, rank. = n_pcs)
  rotation <- pca$rotation
  stopifnot(ncol(rotation) == n_pcs,
    identical(rownames(rotation), colnames(tr$G)),
    all(is.finite(rotation)))
  PCtr <- tr$G %*% rotation
  PCev <- ev$G %*% rotation
  pc_mu <- colMeans(PCtr)
  pc_sd <- apply(PCtr, 2, sd)
  stopifnot(all(is.finite(pc_sd) & pc_sd > 1e-8))
  scale_PC <- function(P) sweep(sweep(P, 2, pc_mu, "-"), 2, pc_sd, "/")
  Xtr <- cbind(scale_C(tr$C), scale_PC(PCtr))
  Xev <- cbind(scale_C(ev$C), scale_PC(PCev))
  stopifnot(ncol(Xtr) == n_clinical + n_pcs,
    identical(colnames(Xtr), colnames(Xev)),
    all(is.finite(Xtr)), all(is.finite(Xev)),
    max(abs(colMeans(Xtr[, n_clinical + seq_len(n_pcs)]))) < 1e-6,
    max(abs(apply(Xtr[, n_clinical + seq_len(n_pcs)], 2, sd) - 1)) < 1e-6)
  variance_fraction <- pc_sd^2 / sum(apply(tr$G, 2, var))
  list(tr = list(X = Xtr, y = tr$y, anchor = anchor_tr),
    ev = list(X = Xev, y = ev$y, anchor = anchor_ev),
    anchor_beta = beta, pca_rotation = rotation,
    pca_summary = data.frame(component = colnames(rotation),
      token_group = rep(seq_len(n_genomic_tokens), each = pc_group_size),
      training_mean = unname(pc_mu), training_SD = unname(pc_sd),
      explained_variance_fraction = unname(variance_fraction)),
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


# 5. Matched network blocks and ablation model ----------------------------------
transformer_block <- nn_module(
  initialize = function(width, heads, dropout) {
    self$width <- as.integer(width)
    self$heads <- as.integer(heads)
    self$head_dim <- as.integer(width / heads)
    self$query <- nn_linear(width, width)
    self$key <- nn_linear(width, width)
    self$value <- nn_linear(width, width)
    self$projection <- nn_linear(width, width)
    self$attention_dropout <- nn_dropout(dropout)
    self$residual_dropout <- nn_dropout(dropout)
    self$norm1 <- nn_layer_norm(width)
    self$norm2 <- nn_layer_norm(width)
    self$ffn <- nn_sequential(nn_linear(width, 2L * width),
      nn_relu(), nn_dropout(dropout), nn_linear(2L * width, width))
  },
  forward = function(x) {
    B <- x$size(1)
    T <- x$size(2)
    split_heads <- function(z) {
      torch_reshape(z, c(B, T, self$heads, self$head_dim))$transpose(2, 3)
    }
    q <- split_heads(self$query(x))
    k <- split_heads(self$key(x))
    v <- split_heads(self$value(x))
    scores <- torch_matmul(q, k$transpose(3, 4)) / sqrt(self$head_dim)
    weights <- nnf_softmax(scores, dim = 4)
    context <- torch_matmul(self$attention_dropout(weights), v)
    context <- torch_reshape(context$transpose(2, 3)$contiguous(),
      c(B, T, self$width))
    h <- self$norm1(x + self$residual_dropout(self$projection(context)))
    self$norm2(h + self$residual_dropout(self$ffn(h)))
  }
)


# Four linear maps, exactly matching the query/key/value/projection parameter
# count. They operate independently on each token; no token-token attention.
tokenwise_block <- nn_module(
  initialize = function(width, dropout) {
    self$mix <- nn_sequential(
      nn_linear(width, width), nn_relu(),
      nn_linear(width, width), nn_relu(),
      nn_linear(width, width), nn_relu(), nn_dropout(dropout),
      nn_linear(width, width))
    self$residual_dropout <- nn_dropout(dropout)
    self$norm1 <- nn_layer_norm(width)
    self$norm2 <- nn_layer_norm(width)
    self$ffn <- nn_sequential(nn_linear(width, 2L * width),
      nn_relu(), nn_dropout(dropout), nn_linear(2L * width, width))
  },
  forward = function(x) {
    h <- self$norm1(x + self$residual_dropout(self$mix(x)))
    self$norm2(h + self$residual_dropout(self$ffn(h)))
  }
)

ablation_net <- nn_module(
  initialize = function(width, dropout, cfg) {
    self$use_c <- isTRUE(cfg$clinical_tokens)
    self$use_g <- isTRUE(cfg$genomic_tokens)
    stopifnot(self$use_c || self$use_g)
    # Preserve Script 11's parameter initialization order when both modalities are present.
    if (self$use_c) self$clinical_embedding <- nn_linear(1L, width)
    if (self$use_g) self$genomic_embedding <- nn_linear(pc_group_size, width)
    if (self$use_c)
      self$clinical_identity <- nn_parameter(torch_randn(c(n_clinical, width)) * 0.05)
    if (self$use_g)
      self$genomic_identity <- nn_parameter(torch_randn(c(n_genomic_tokens, width)) * 0.05)
    self$encoder <- if (isTRUE(cfg$attention))
      transformer_block(width, n_heads, dropout) else tokenwise_block(width, dropout)
    self$head_dropout <- nn_dropout(dropout)
    self$head <- nn_linear(width * (as.integer(self$use_c) + as.integer(self$use_g)),
                           1L, bias = FALSE)
    nn_init_zeros_(self$head$weight)
  },
  forward = function(x_clinical, x_genomic) {
    # Disabled modalities are neither embedded nor pooled.
    B <- x_clinical$size(1)
    token_list <- list()
    if (self$use_c) {
      token_list[[length(token_list) + 1L]] <-
        self$clinical_embedding(x_clinical$unsqueeze(3)) +
        self$clinical_identity$unsqueeze(1)
    }
    if (self$use_g) {
      g_blocks <- torch_reshape(x_genomic, c(B, n_genomic_tokens, pc_group_size))
      token_list[[length(token_list) + 1L]] <-
        self$genomic_embedding(g_blocks) + self$genomic_identity$unsqueeze(1)
    }
    tokens <- if (length(token_list) == 1L) token_list[[1L]] else
      torch_cat(token_list, dim = 2)
    h <- self$encoder(tokens)
    pooled <- list()
    if (self$use_c)
      pooled[[length(pooled) + 1L]] <- torch_narrow(h, 2, 1, n_clinical)$mean(dim = 2)
    if (self$use_g) {
      from <- if (self$use_c) n_clinical + 1L else 1L
      pooled[[length(pooled) + 1L]] <- torch_narrow(h, 2, from, n_genomic_tokens)$mean(dim = 2)
    }
    fused <- if (length(pooled) == 1L) pooled[[1L]] else torch_cat(pooled, dim = 2)
    self$head(self$head_dropout(fused))$squeeze(2)
  }
)

as_tensors <- function(X) {
  list(clinical = torch_tensor(X[, seq_len(n_clinical), drop = FALSE],
                              dtype = torch_float()),
       genomic = torch_tensor(X[, n_clinical + seq_len(n_pcs), drop = FALSE],
                             dtype = torch_float()))
}
parameter_count <- function(model) {
  sum(vapply(model$parameters, function(p) prod(p$size()), numeric(1)))
}
# Count learnable network weights; clinical anchor coefficients reported separately.
anchor_for <- function(part, cfg) {
  if (isTRUE(cfg$anchor)) part$anchor else rep(0, nrow(part$X))
}
test_architectures <- function() {
  tests <- list()
  cfgs <- rbind(full_cfg, variants)
  for (w in widths) {
    counts <- numeric(nrow(cfgs))
    for (i in seq_len(nrow(cfgs))) {
      cfg <- cfgs[i, , drop = FALSE]
      torch_manual_seed(99L)
      model <- ablation_net(w, dropout, cfg)
      model$eval()
      xc <- torch_randn(c(3L, n_clinical))
      xg <- torch_randn(c(3L, n_pcs))
      d <- model(xc, xg)
      stopifnot(length(as.numeric(as_array(d))) == 3L,
                all(as.numeric(as_array(d)) == 0))
      opt <- optim_adam(model$parameters, lr = 0.01)
      opt$zero_grad()
      loss <- (d - torch_tensor(c(1, -1, 0.5), dtype = torch_float()))$pow(2)$mean()
      loss$backward()
      opt$step()
      with_no_grad({
        a <- as.numeric(as_array(model(xc, xg)))
        one <- as.numeric(as_array(model(torch_narrow(xc, 1, 1, 1),
                                           torch_narrow(xg, 1, 1, 1))))
        stopifnot(all(is.finite(a)), abs(a[1] - one) < 1e-5)
        if (!isTRUE(cfg$clinical_tokens))
          stopifnot(max(abs(a - as.numeric(as_array(model(xc + 100, xg))))) < 1e-6)
        if (!isTRUE(cfg$genomic_tokens))
          stopifnot(max(abs(a - as.numeric(as_array(model(xc, xg + 100))))) < 1e-6)
        if (!isTRUE(cfg$attention)) {
          tokens <- torch_randn(c(3L, 13L, w))
          out <- model$encoder(tokens)
          one_token <- model$encoder(torch_narrow(tokens, 2, 1, 1))
          stopifnot(max(abs(as.numeric(as_array(torch_narrow(out, 2, 1, 1))) -
                            as.numeric(as_array(one_token)))) < 1e-5)
        }
      })
      dummy <- list(X = matrix(0, 3, 58), anchor = c(1, 2, 3))
      stopifnot(identical(anchor_for(dummy, cfg),
        if (isTRUE(cfg$anchor)) c(1, 2, 3) else rep(0, 3)))
      counts[i] <- parameter_count(model)
      tests[[length(tests) + 1L]] <- data.frame(variant = cfg$variant, width = w,
        neural_parameters = counts[i], anchor_parameters = if (cfg$anchor) n_clinical else 0L,
        forward_backward = "passed", patient_independence = "passed",
        inactive_modality_and_anchor = "passed",
        tokenwise_isolation = if (cfg$attention) "not_applicable" else "passed")
    }
    stopifnot(counts[1] == counts[2])
  }
  # Same PC grouping order as Script 11.
  seq <- torch_tensor(matrix(seq_len(n_pcs), nrow = 1), dtype = torch_float())
  grouped <- as_array(torch_reshape(seq, c(1L, n_genomic_tokens, pc_group_size)))
  stopifnot(all(as.numeric(grouped[1, 2, ]) == 11:20))
  out <- do.call(rbind, tests)
  write_result(out, "architecture_self_tests")
  print(out, row.names = FALSE)
  cat("All architecture, inactive-modality, patient-independence and matching tests passed.\n")
}
test_architectures()

# A row for each Efron denominator, with zero weight outside its risk set.
# log(0) = -Inf; logsumexp provides stable differentiation without exponentiating
# the unconstrained neural scores directly.
efron_design <- function(y) {
  time <- y$PFI_time_days
  event <- y$PFI_event
  et <- sort(unique(time[event == 1L]))
  ne <- sum(event)
  stopifnot(ne > 0L)
  W <- matrix(0, nrow = ne, ncol = length(time))
  offset <- 0L
  for (tt in et) {
    tied <- which(time == tt & event == 1L)
    risk <- which(time >= tt)
    d <- length(tied)
    rows <- offset + seq_len(d)
    W[rows, risk] <- 1
    for (z in seq_len(d)) W[rows[z], tied] <- 1 - (z - 1) / d
    offset <- offset + d
  }
  stopifnot(offset == ne, all(rowSums(W) > 0))
  list(logW = torch_tensor(log(W), dtype = torch_float()),
       event = torch_tensor(as.numeric(event), dtype = torch_float()),
       n_events = ne)
}
cox_loss <- function(lp, design) {
  denominators <- torch_logsumexp(design$logW + lp$unsqueeze(1), dim = 2)
  (denominators$sum() - (lp * design$event)$sum()) / design$n_events
}

# Numerical self-test: tied failure times; compare analytic loss and gradient
# against direct Efron arithmetic and finite differences.
test_efron_loss <- function() {
  y <- data.frame(PFI_time_days = c(1, 1, 2, 3), PFI_event = c(1L, 1L, 0L, 1L))
  eta <- c(0.2, -0.1, 0.3, 0)
  direct <- function(v) {
    r <- exp(v)
    (log(sum(r)) + log(sum(r) - sum(r[1:2]) / 2) +
       v[4] - sum(v[c(1, 2, 4)])) / 3
  }
  lp <- torch_tensor(eta, dtype = torch_float(), requires_grad = TRUE)
  loss <- cox_loss(lp, efron_design(y))
  loss$backward()
  h <- 1e-4
  numerical_grad <- vapply(seq_along(eta), function(i) {
    step <- rep(0, length(eta)); step[i] <- h
    (direct(eta + step) - direct(eta - step)) / (2 * h)
  }, numeric(1))
  stopifnot(abs(loss$item() - direct(eta)) < 1e-5,
            max(abs(as.numeric(as_array(lp$grad)) - numerical_grad)) < 1e-4)
  cat("Efron loss and gradient self-test passed.\n")
}
test_efron_loss()

seed_for <- function(k, j, path_id) 2027L + 10000L*k + 100L*j + path_id
fit_network <- function(tr, width, decay, seed, epochs, cfg, on_epoch = NULL) {
  set.seed(seed)
  torch_manual_seed(seed)
  model <- ablation_net(as.integer(width), dropout, cfg)
  optimizer <- optim_adam(model$parameters, lr = learning_rate, weight_decay = decay)
  x <- as_tensors(tr$X)
  anchor <- torch_tensor(anchor_for(tr, cfg), dtype = torch_float())
  design <- efron_design(tr$y)
  history <- data.frame(epoch = seq_len(epochs), train_cox_loss = NA_real_,
    train_objective = NA_real_, train_residual_RMS = NA_real_)
  for (epoch in seq_len(epochs)) {
    model$train()
    optimizer$zero_grad()
    delta <- model(x$clinical, x$genomic)
    loss <- cox_loss(anchor + delta, design)
    penalty <- delta$pow(2)$mean()
    objective <- loss + residual_penalty * penalty
    value <- loss$item()
    obj <- objective$item()
    stopifnot(is.finite(value), is.finite(obj))
    objective$backward()
    optimizer$step()
    history$train_cox_loss[epoch] <- value
    history$train_objective[epoch] <- obj
    history$train_residual_RMS[epoch] <- sqrt(penalty$item())
    if (!is.null(on_epoch)) on_epoch(model, epoch, value)
  }
  list(model = model, history = history)
}
network_residual <- function(model, X) {
  model$eval() # Disable dropout in prediction.
  x <- as_tensors(X)
  value <- with_no_grad({
    as.numeric(as_array(model(x$clinical, x$genomic)))
  })
  stopifnot(length(value) == nrow(X), all(is.finite(value)))
  value
}

# Obtain absolute survival probabilities from an Efron baseline estimated
# exclusively using the training outcomes and deterministic training scores.
predict_from_scores <- function(tr, ev, eta_tr, eta_ev) {
  center <- mean(eta_tr)
  lp_tr <- eta_tr - center
  lp_ev <- eta_ev - center
  risk_tr <- exp(lp_tr)
  risk_ev <- exp(lp_ev)
  stopifnot(all(is.finite(risk_tr) & risk_tr > 0),
            all(is.finite(risk_ev) & risk_ev > 0))
  time <- tr$y$PFI_time_days
  event <- tr$y$PFI_event
  et <- sort(unique(time[event == 1L]))
  increments <- vapply(et, function(tt) {
    cases <- time == tt & event == 1L
    d <- sum(cases)
    total <- sum(risk_tr[time >= tt])
    tied <- sum(risk_tr[cases])
    den <- total - (seq_len(d) - 1) / d * tied
    stopifnot(all(is.finite(den) & den > 0))
    sum(1 / den)
  }, numeric(1))
  H <- cumsum(increments)
  stopifnot(all(is.finite(H)), all(H >= 0))
  H_grid <- c(0, H)[findInterval(time_grid, et) + 1L]
  S <- exp(-outer(risk_ev, H_grid))
  stopifnot(all(is.finite(S)), all(S >= 0 & S <= 1),
    all(S[, -1] <= S[, -ncol(S)] + 1e-12))
  null_fit <- survfit(Surv(PFI_time_days, PFI_event) ~ 1, data = tr$y)
  list(lp = lp_ev, risk = risk_ev, survival = S, center = center,
    event_times = et, cumulative_hazard = H,
    null_survival = step_value(null_fit$time, null_fit$surv, time_grid))
}
predict_network <- function(model, tr, ev, cfg) {
  delta_tr <- network_residual(model, tr$X)
  delta_ev <- network_residual(model, ev$X)
  p <- predict_from_scores(tr, ev, anchor_for(tr, cfg) + delta_tr, anchor_for(ev, cfg) + delta_ev)
  p$delta <- delta_ev
  p$anchor <- anchor_for(ev, cfg)
  p
}
score_partition <- function(split, p) {
  tr <- split$tr; ev <- split$ev
  censor_fit <- make_censor_KM(tr$y)
  eval_KM <- survfit(Surv(PFI_time_days, PFI_event) ~ 1, data = ev$y)
  tm <- lapply(seq_along(time_grid), function(j)
    evaluate_time(tr$y, ev$y, p, censor_fit, eval_KM, j))
  curves <- do.call(rbind, lapply(tm, function(z) z$metrics))
  list(curves = curves, tm = tm, censor_fit = censor_fit,
    harrell = harrell(ev$y, p$lp),
    IBS = integrate_Brier(time_grid, curves$Brier),
    null_IBS = integrate_Brier(time_grid, curves$null_Brier))
}

# 6. Inner-validation hyperparameter tuning; 4 paths x 3 epoch checkpoints ------
tune_partition <- function(split, k, j, cfg) {
  anchor_metrics <- score_partition(split, predict_from_scores(split$tr, split$ev,
    split$tr$anchor, split$ev$anchor))
  rows <- vector("list", nrow(path_grid))
  for (i in seq_len(nrow(path_grid))) {
    g <- path_grid[i, ]
    tab <- grid[grid$path_id == g$path_id, , drop = FALSE]
    tab$variant <- cfg$variant
    tab$outer_fold <- k
    tab$inner_fold <- j
    tab$seed <- seed_for(k, j, g$path_id)
    tab$dropout <- dropout
    tab$learning_rate <- learning_rate
    tab$anchor_IBS <- anchor_metrics$IBS
    tab$anchor_Harrell_C <- anchor_metrics$harrell$harrell_C
    tab$IBS_0_to_5yr <- tab$harrell_C <- tab$train_cox_loss <- NA_real_
    tab$status <- "not_completed"
    tab$fit_warnings <- ""
    tab$elapsed_seconds <- NA_real_
    start <- proc.time()[["elapsed"]]
    callback <- function(model, epoch, loss_value) {
      a <- match(epoch, tab$epochs)
      if (is.na(a)) return(invisible(NULL))
      z <- tryCatch({
        p <- predict_network(model, split$tr, split$ev, cfg)
        score_partition(split, p)
      }, error = function(e) e)
      tab$train_cox_loss[a] <<- loss_value
      tab$elapsed_seconds[a] <<- proc.time()[["elapsed"]] - start
      if (inherits(z, "error")) {
        tab$status[a] <<- "prediction_error"
        tab$fit_warnings[a] <<- conditionMessage(z)
      } else {
        tab$IBS_0_to_5yr[a] <<- z$IBS
        tab$harrell_C[a] <<- z$harrell$harrell_C
        tab$status[a] <<- if (is.finite(z$IBS) &&
          is.finite(z$harrell$harrell_C)) "valid" else "invalid_metrics"
      }
      cat(cfg$variant, "| Outer", k, "inner", j, "| width", g$width,
          "| decay", g$weight_decay, "| epoch", epoch,
          "| C", round(tab$harrell_C[a], 4),
          "| IBS", round(tab$IBS_0_to_5yr[a], 4),
          "|", tab$status[a], "\n")
      invisible(NULL)
    }
    err <- tryCatch({
      fit_network(split$tr, g$width, g$weight_decay, tab$seed[1],
                  max(epoch_grid), cfg, on_epoch = callback)
      NULL
    }, error = function(e) conditionMessage(e))
    if (!is.null(err)) {
      remaining <- tab$status == "not_completed"
      tab$status[remaining] <- "training_error"
      tab$fit_warnings[remaining] <- err
      cat("Training path stopped:", err, "\n")
    }
    rows[[i]] <- tab
    gc(verbose = FALSE)
  }
  out <- do.call(rbind, rows)
  if (!any(out$status == "valid"))
    stop("No valid ablation candidates in outer ", k, " inner ", j,
         ". First recorded error: ", out$fit_warnings[1])
  out
}

choose_parameters <- function(tab, k, cfg) {
  summary <- grid
  summary$variant <- cfg$variant
  summary$outer_fold <- k
  summary$valid_inner_folds <- 0L
  summary$mean_IBS <- summary$SD_IBS <- summary$mean_Harrell_C <- NA_real_
  summary$mean_anchor_IBS <- summary$mean_anchor_Harrell_C <- NA_real_
  summary$mean_IBS_improvement_over_anchor <- NA_real_
  for (i in seq_len(nrow(summary))) {
    z <- tab[tab$candidate == summary$candidate[i], ]
    stopifnot(nrow(z) == 5L, !anyDuplicated(z$inner_fold))
    good <- z$status == "valid" & is.finite(z$IBS_0_to_5yr)
    summary$valid_inner_folds[i] <- sum(good)
    if (all(good)) {
      summary$mean_IBS[i] <- mean(z$IBS_0_to_5yr)
      summary$SD_IBS[i] <- sd(z$IBS_0_to_5yr)
      summary$mean_Harrell_C[i] <- mean(z$harrell_C)
      summary$mean_anchor_IBS[i] <- mean(z$anchor_IBS)
      summary$mean_anchor_Harrell_C[i] <- mean(z$anchor_Harrell_C)
      summary$mean_IBS_improvement_over_anchor[i] <- mean(z$anchor_IBS - z$IBS_0_to_5yr)
    }
  }
  eligible <- which(summary$valid_inner_folds == 5L)
  if (!length(eligible)) stop("No valid candidate in all five inner folds: outer ", k)
  best <- min(summary$mean_IBS[eligible])
  tied <- eligible[summary$mean_IBS[eligible] <= best + 1e-10]
  i <- tied[order(summary$epochs[tied], summary$width[tied],
                  -summary$weight_decay[tied])][1]
  summary$selected <- seq_len(nrow(summary)) == i
  list(grid = summary, chosen = summary[i, , drop = FALSE])
}

# 7. Refit selected network and evaluate untouched outer test data --------------
refit_outer <- function(split, chosen, k, cfg, analysis, folder) {
  tr <- split$tr; ev <- split$ev
  train <- tr$y; eval <- ev$y
  seed <- seed_for(k, 0L, chosen$path_id)
  f <- fit_network(tr, chosen$width, chosen$weight_decay, seed, chosen$epochs, cfg)
  p <- predict_network(f$model, tr, ev, cfg)
  z <- score_partition(split, p)
  a <- score_partition(split, predict_from_scores(tr, ev, tr$anchor, ev$anchor))
  ref <- full_outer[full_outer$outer_fold == k, ]
  stopifnot(abs(a$harrell$harrell_C - ref$anchor_Harrell_C) < 1e-8,
            abs(a$IBS - ref$anchor_IBS) < 1e-8)
  curves <- z$curves
  curves$outer_fold <- k
  ix <- match(horizons, time_grid)
  stopifnot(!anyNA(ix))
  stopifnot(is.finite(z$IBS), is.finite(z$harrell$harrell_C))
  metrics <- data.frame(model = cfg$variant, variant = cfg$variant, analysis = analysis, outer_fold = k,
    attention = cfg$attention, clinical_tokens = cfg$clinical_tokens,
    genomic_tokens = cfg$genomic_tokens, anchor = cfg$anchor,
    width = chosen$width, weight_decay = chosen$weight_decay, epochs = chosen$epochs,
    dropout = dropout, learning_rate = learning_rate,
    n_heads = if (cfg$attention) n_heads else 0L, n_pcs = if (cfg$genomic_tokens) n_pcs else 0L,
    anchor_theta = if (cfg$anchor) anchor_theta else NA_real_,
    parameters = parameter_count(f$model), anchor_parameters = if (cfg$anchor) n_clinical else 0L,
    anchor_Harrell_C = a$harrell$harrell_C, anchor_IBS = a$IBS,
    residual_SD = sd(p$delta),
    seed = seed, n_train = nrow(train), train_events = sum(train$PFI_event),
    n_eval = nrow(eval), eval_events = sum(eval$PFI_event),
    harrell_C = z$harrell$harrell_C, comparable_pairs = z$harrell$comparable_pairs,
    ipcw_C_5yr = ipcw_concordance(train, eval, p$lp, z$censor_fit),
    IBS_0_to_5yr = z$IBS, null_IBS_0_to_5yr = z$null_IBS,
    IBS_skill = if (is.finite(z$null_IBS) && z$null_IBS > 0)
      1 - z$IBS / z$null_IBS else NA_real_, final_train_cox_loss = tail(f$history$train_cox_loss, 1))
  oof <- eval
  oof$outer_fold <- k
  oof$linear_predictor <- p$lp
  oof$relative_risk <- p$risk
  oof$clinical_anchor_log_risk <- p$anchor
  oof$transformer_correction <- p$delta
  for (h in seq_along(horizons)) {
    label <- horizon_labels[h]
    metrics[[paste0("AUC_", label)]] <- curves$AUC[ix[h]]
    metrics[[paste0("Brier_", label)]] <- curves$Brier[ix[h]]
    metrics[[paste0("null_Brier_", label)]] <- curves$null_Brier[ix[h]]
    metrics[[paste0("G_", label)]] <- curves$G_training[ix[h]]
    oof[[paste0("survival_", label)]] <- p$survival[, ix[h]]
    oof[[paste0("risk_", label)]] <- 1 - p$survival[, ix[h]]
    oof[[paste0("IPCW_Brier_contribution_", label)]] <- z$tm[[ix[h]]]$contribution
  }
  long <- data.frame(patient_id = rep(eval$patient_id, times = length(time_grid)),
    outer_fold = k, time_days = rep(time_grid, each = nrow(eval)),
    survival_probability = as.vector(p$survival),
    IPCW_Brier_contribution = unlist(lapply(z$tm, function(x) x$contribution)))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  # The tensor weights and plain-R metadata are saved independently.
  torch_save(f$model$state_dict(), file.path(folder, "ablation_state.pt"))
  saveRDS(list(selected = chosen, seed = seed, specification = specification,
    configuration = cfg, analysis = analysis,
    features = colnames(tr$X), clinical_features = clinical_features,
    genes = rownames(split$pca_rotation), pca_rotation = split$pca_rotation,
    pca_summary = split$pca_summary, anchor_beta = if (cfg$anchor) split$anchor_beta else NULL,
    clinical_scaling = split$clinical_scaling, training_ids = train$patient_id,
    log_risk_center = p$center, training_censor_KM = z$censor_fit,
    baseline_cumulative_hazard = data.frame(time = p$event_times,
      hazard = p$cumulative_hazard)), file.path(folder, "ablation_metadata.rds"))
  write.csv(oof, file.path(folder, "held_out_predictions.csv"), row.names = FALSE)
  write.csv(f$history, file.path(folder, "training_history.csv"), row.names = FALSE)
  cat(cfg$variant, "|", analysis, "| OUTER", k, "| width", chosen$width, "| decay", chosen$weight_decay,
      "| epochs", chosen$epochs, "| C", round(metrics$harrell_C, 4),
      "| IBS", round(z$IBS, 4), "\n")
  list(metrics = metrics, curves = transform(curves, variant = cfg$variant, analysis = analysis),
    predictions = transform(oof, variant = cfg$variant, analysis = analysis),
    long = transform(long, variant = cfg$variant, analysis = analysis),
    history = transform(f$history, outer_fold = k, variant = cfg$variant, analysis = analysis))
}


# Verify numerical identity with the previously exported fold preprocessing audits.
# Actual outer rotation/anchor are additionally checked against the saved model
# metadata when it exists; the same source genes and training-only PCA are used.
audit_reproduction <- function(pc, cs, k, j = NULL, split = NULL) {
  if (is.null(j)) {
    pr <- ref_outer_pc[ref_outer_pc$outer_fold == k, ]
    cr <- ref_outer_scale[ref_outer_scale$outer_fold == k, ]
  } else {
    pr <- ref_inner_pc[ref_inner_pc$outer_fold == k & ref_inner_pc$inner_fold == j, ]
    cr <- ref_inner_scale[ref_inner_scale$outer_fold == k & ref_inner_scale$inner_fold == j, ]
  }
  pr <- pr[match(pc$component, pr$component), ]
  cr <- cr[match(cs$feature, cr$feature), ]
  stopifnot(identical(as.character(pc$component), as.character(pr$component)),
    identical(as.character(cs$feature), as.character(cr$feature)),
    all(pc$token_group == pr$token_group),
    all(abs(pc$training_mean - pr$training_mean) < 1e-7),
    all(abs(pc$training_SD - pr$training_SD) < 1e-7),
    all(abs(pc$explained_variance_fraction - pr$explained_variance_fraction) < 1e-9),
    all(abs(cs$training_mean - cr$training_mean) < 1e-8),
    all(abs(cs$applied_SD - cr$applied_SD) < 1e-8))
  if (is.null(j) && !is.null(split)) {
    ar <- ref_anchor_coef[ref_anchor_coef$outer_fold == k, ]
    ar <- ar[match(names(split$anchor_beta), ar$feature), ]
    stopifnot(all(abs(unname(split$anchor_beta) - ar$coefficient) < 1e-7))
    f <- file.path(project_root, "data", "models", "multimodal_transformer_cox",
      paste0("outer_fold_", k), "transformer_cox_metadata.rds")
    if (file.exists(f)) {
      meta <- readRDS(f)
      stopifnot(identical(dimnames(meta$pca_rotation), dimnames(split$pca_rotation)),
        max(abs(meta$pca_rotation - split$pca_rotation)) < 1e-6,
        max(abs(meta$anchor_beta - split$anchor_beta)) < 1e-7)
    }
  }
  invisible(TRUE)
}

# 8. Fit all ablations, with checkpoints and two analysis regimes ---------------
# Each split is prepared once for all variants. Model selection uses only the
# inner validation partition, NEVER outer-test scores. Reference hyperparameters
# are taken from their original Script 11 inner-fold selection.
atomic_rds <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(x, tmp)
  if (file.exists(path)) unlink(path)
  if (!file.rename(tmp, path)) stop("Could not save checkpoint: ", path)
}
valid_checkpoint <- function(path, key) {
  if (!resume || !file.exists(path)) return(NULL)
  z <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(z) || !identical(z$key, key)) return(NULL)
  z
}
input_hash <- function(folder) {
  paths <- file.path(folder, rep(c("training","evaluation"), each = 2L),
    rep(c("modeling_predictors.rds","survival_outcomes.rds"), 2L))
  stopifnot(all(file.exists(paths)))
  z <- unname(tools::md5sum(paths))
  stopifnot(!anyNA(z))
  z
}
cohort_hash <- unname(tools::md5sum(file.path(results_dir,
  "TCGA_KIRC_legacy_procurement_audit_529.csv")))
stopifnot(!anyNA(cohort_hash))
make_key <- function(k, j, input, tr, ev) {
  list(spec = specification, outer_fold = k, inner_fold = j, hashes = input_hash(input),
    cohort_hash = cohort_hash, train_ids = tr, eval_ids = ev)
}
all_inner <- all_tuning <- all_selected <- all_outer <- list()
inner_scaling <- inner_pca <- outer_scaling <- outer_pca <- outer_anchor <- list()
for (k in seq_len(5L)) {
  cat("\n================ OUTER FOLD", k, "================\n")
  fold <- partitions[[k]]
  dev <- as.character(fold$development_ids); test <- as.character(fold$test_ids)
  stopifnot(!anyDuplicated(dev), !anyDuplicated(test), !length(intersect(dev, test)),
    setequal(c(dev, test), cohort$patient_id), length(fold$inner_partitions) == 5L)
  val_all <- unlist(lapply(fold$inner_partitions, function(x)
    as.character(x$validation_ids)), use.names = FALSE)
  stopifnot(!anyDuplicated(val_all), setequal(val_all, dev))
  root <- file.path(modeling_dir, paste0("outer_fold_", k))
  fold_folder <- file.path(model_dir, paste0("outer_fold_", k))
  dir.create(fold_folder, recursive = TRUE, showWarnings = FALSE)

  for (j in seq_len(5L)) {
    sub <- fold$inner_partitions[[j]]
    tr <- as.character(sub$train_ids); va <- as.character(sub$validation_ids)
    stopifnot(!anyDuplicated(tr), !anyDuplicated(va), !length(intersect(tr, va)),
      setequal(c(tr, va), dev), !length(intersect(c(tr, va), test)))
    input <- file.path(root, paste0("inner_fold_", j))
    key <- make_key(k, j, input, tr, va)
    split <- NULL
    for (i in seq_len(nrow(variants))) {
      cfg <- variants[i, , drop = FALSE]
      code <- paste(k, j, cfg$variant, sep = "_")
      cp <- file.path(fold_folder, paste0("inner_", j, "_", cfg$variant, ".rds"))
      old <- valid_checkpoint(cp, list(key = key, cfg = cfg))
      if (!is.null(old) && nrow(old$results) == nrow(grid) &&
          all(old$results$status == "valid") && all(is.finite(old$results$IBS_0_to_5yr))) {
        record <- old
        cat("Verified checkpoint:", code, "\n")
      } else {
        if (is.null(split)) {
          split <- load_partition(input, tr, va)
          audit_reproduction(split$pca_summary, split$clinical_scaling, k, j)
        }
        tab <- tune_partition(split, k, j, cfg)
        record <- list(key = list(key = key, cfg = cfg), results = tab,
          scaling = transform(split$clinical_scaling, outer_fold = k, inner_fold = j),
          pca = transform(split$pca_summary, outer_fold = k, inner_fold = j))
        atomic_rds(record, cp)
      }
      audit_reproduction(record$pca, record$scaling, k, j)
      all_inner[[code]] <- record$results
      inner_scaling[[paste(k, j, sep = "_")]] <- record$scaling
      inner_pca[[paste(k, j, sep = "_")]] <- record$pca
      write.csv(record$results, file.path(fold_folder,
        paste0("inner_", j, "_", cfg$variant, "_tuning.csv")), row.names = FALSE)
    }
    rm(split)
    gc(verbose = FALSE)
  }

  # Save BOTH sets of selected hyperparameters before loading any outer-test data.
  for (i in seq_len(nrow(variants))) {
    cfg <- variants[i, , drop = FALSE]
    tab <- do.call(rbind, lapply(1:5, function(j)
      all_inner[[paste(k, j, cfg$variant, sep = "_")]]))
    chosen <- choose_parameters(tab, k, cfg)
    all_tuning[[paste(k, cfg$variant)]] <- chosen$grid
    retuned <- chosen$chosen
    ref <- full_choices[full_choices$outer_fold == k, ]
    matched <- chosen$grid[chosen$grid$candidate == ref$candidate, , drop = FALSE]
    stopifnot(nrow(matched) == 1L, matched$valid_inner_folds == 5L,
      matched$width == ref$width, matched$weight_decay == ref$weight_decay,
      matched$epochs == ref$epochs)
    # Mark selected within the relevant analysis, not only the retuned grid.
    matched$selected <- TRUE
    all_selected[[paste(k, cfg$variant, "matched_config")]] <-
      transform(matched, analysis = "matched_config")
    all_selected[[paste(k, cfg$variant, "retuned")]] <-
      transform(retuned, analysis = "retuned")
    saveRDS(list(matched = matched, retuned = retuned, tuning = chosen$grid),
      file.path(fold_folder, paste0(cfg$variant, "_selection.rds")))
  }
  # Load outer outcomes only after selection for every ablation is frozen.
  input <- file.path(root, "outer_refit")
  key <- make_key(k, 0L, input, dev, test)
  split <- load_partition(input, dev, test)
  audit_reproduction(split$pca_summary, split$clinical_scaling, k, split = split)
  outer_scaling[[k]] <- transform(split$clinical_scaling, outer_fold = k)
  outer_pca[[k]] <- transform(split$pca_summary, outer_fold = k)
  outer_anchor[[k]] <- data.frame(outer_fold = k, feature = names(split$anchor_beta),
    coefficient = unname(split$anchor_beta))

  for (i in seq_len(nrow(variants))) {
    cfg <- variants[i, , drop = FALSE]
    for (analysis in analyses) {
      code <- paste(k, cfg$variant, analysis)
      chosen <- all_selected[[code]]
      folder <- file.path(fold_folder, cfg$variant, analysis)
      dir.create(folder, recursive = TRUE, showWarnings = FALSE)
      cp <- file.path(folder, "outer_checkpoint.rds")
      cpkey <- list(key = key, cfg = cfg, chosen = chosen, analysis = analysis)
      old <- valid_checkpoint(cp, cpkey)
      if (!is.null(old) && file.exists(file.path(folder, "ablation_state.pt")) &&
          file.exists(file.path(folder, "ablation_metadata.rds")) &&
          nrow(old$results$predictions) == length(test) &&
          setequal(old$results$predictions$patient_id, test)) {
        result <- old$results
        cat("Verified outer checkpoint:", code, "\n")
      } else {
        result <- refit_outer(split, chosen, k, cfg, analysis, folder)
        atomic_rds(list(key = cpkey, results = result), cp)
      }
      all_outer[[code]] <- result
    }
  }
  rm(split)
  gc(verbose = FALSE)
}

# 9. Consolidation, reference alignment and output-level validation ------------
inner <- do.call(rbind, all_inner)
tuning <- do.call(rbind, all_tuning)
selected <- do.call(rbind, all_selected)
bind_field <- function(x, f) do.call(rbind, lapply(x, function(z) z[[f]]))
outer <- bind_field(all_outer, "metrics")
curves <- bind_field(all_outer, "curves")
oof <- bind_field(all_outer, "predictions")
long <- bind_field(all_outer, "long")
history <- bind_field(all_outer, "history")
nvar <- nrow(variants)
stopifnot(nrow(inner) == nvar * 25L * nrow(grid),
  !anyDuplicated(inner[, c("variant","outer_fold","inner_fold","candidate")]),
  nrow(tuning) == nvar * 5L * nrow(grid),
  nrow(selected) == nvar * 5L * length(analyses),
  nrow(outer) == nvar * 5L * length(analyses),
  nrow(history) == sum(outer$epochs),
  !anyDuplicated(history[, c("variant","analysis","outer_fold","epoch")]),
  nrow(oof) == nvar * 529L * length(analyses),
  nrow(long) == nvar * 529L * length(time_grid) * length(analyses),
  all(is.finite(history$train_cox_loss)), all(is.finite(history$train_objective)),
  all(is.finite(history$train_residual_RMS)),
  all(is.finite(oof$linear_predictor)), all(is.finite(long$survival_probability)),
  all(long$survival_probability >= 0 & long$survival_probability <= 1),
  all(is.finite(long$IPCW_Brier_contribution)),
  !anyDuplicated(oof[, c("variant","analysis","patient_id")]),
  !anyDuplicated(long[, c("variant","analysis","patient_id","time_days")]))
for (v in variants$variant) for (m in analyses) {
  pred <- oof[oof$variant == v & oof$analysis == m, ]
  ll <- long[long$variant == v & long$analysis == m, ]
  pred <- pred[match(full_oof$patient_id, pred$patient_id), ]
  stopifnot(nrow(pred) == 529L, identical(as.character(pred$patient_id), as.character(full_oof$patient_id)),
    all(pred$PFI_time_days == full_oof$PFI_time_days), all(pred$PFI_event == full_oof$PFI_event),
    all(pred$outer_fold == full_oof$outer_fold),
    all(table(ll$patient_id) == length(time_grid)),
    all(ll$outer_fold == full_oof$outer_fold[match(ll$patient_id, full_oof$patient_id)]))
  # Nonincreasing survival curves within each patient.
  stopifnot(all(vapply(split(ll, ll$patient_id), function(z)
    all(diff(z$survival_probability[order(z$time_days)]) <= 1e-12), logical(1))))
  if (!variants$anchor[match(v, variants$variant)])
    stopifnot(all(pred$clinical_anchor_log_risk == 0))
}
# Match the full model's neural parameter count exactly in 12A's matched fits.
matched_A <- outer[outer$variant == "12A_no_attention" & outer$analysis == "matched_config", ]
stopifnot(all(matched_A$parameters == full_outer$parameters[match(matched_A$outer_fold, full_outer$outer_fold)]))
# Reference outputs are read, never retrained or overwritten.
full_outer$variant <- full_id; full_outer$analysis <- "reference"
full_outer$attention <- TRUE; full_outer$clinical_tokens <- TRUE
full_outer$genomic_tokens <- TRUE; full_outer$anchor <- TRUE; full_outer$anchor_parameters <- n_clinical
full_oof$variant <- full_id; full_oof$analysis <- "reference"
full_long$variant <- full_id; full_long$analysis <- "reference"
full_curves$variant <- full_id; full_curves$analysis <- "reference"
full_choices$variant <- full_id; full_choices$analysis <- "reference"
bind_union <- function(a, b) {
  fields <- union(names(a), names(b))
  for (n in setdiff(fields, names(a))) a[[n]] <- NA
  for (n in setdiff(fields, names(b))) b[[n]] <- NA
  rbind(a[, fields, drop = FALSE], b[, fields, drop = FALSE])
}
outer_all <- bind_union(full_outer, outer)
oof_all <- bind_union(full_oof, oof)
long_all <- bind_union(full_long, long)
curves_all <- bind_union(full_curves, curves)
selected_all <- bind_union(full_choices, selected)

# 10. Summary metrics, paired fold contrasts and patient-level Brier loss ------
metrics_to_summarize <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
  "null_IBS_0_to_5yr", "IBS_skill", paste0("AUC_", horizon_labels),
  paste0("Brier_", horizon_labels), paste0("null_Brier_", horizon_labels))
comparison_metrics <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
  paste0("AUC_", horizon_labels), paste0("Brier_", horizon_labels))
groups <- split(outer_all, list(outer_all$variant, outer_all$analysis), drop = TRUE)
summary_tbl <- do.call(rbind, lapply(groups, function(z) {
  stopifnot(nrow(z) == 5L, !anyDuplicated(z$outer_fold))
  do.call(rbind, lapply(metrics_to_summarize, function(m) {
    x <- z[[m]]
    n <- sum(is.finite(x))
    data.frame(variant = z$variant[1], analysis = z$analysis[1], metric = m,
      valid_outer_folds = n, mean = if (n) mean(x[is.finite(x)]) else NA_real_,
      SD = if (n > 1L) sd(x[is.finite(x)]) else NA_real_,
      min = if (n) min(x[is.finite(x)]) else NA_real_,
      max = if (n) max(x[is.finite(x)]) else NA_real_)
  }))
}))
# Audit the imported full reference against its original summary.
rs <- summary_tbl[summary_tbl$variant == full_id, ]
rr <- full_summary[match(rs$metric, full_summary$metric), ]
stopifnot(!anyNA(rr$metric), identical(as.character(rs$metric), as.character(rr$metric)),
  all(abs(rs$mean - rr$mean) < 1e-9))

paired <- list()
for (v in variants$variant) for (a in analyses) {
  z <- outer[outer$variant == v & outer$analysis == a, ]
  base <- full_outer[match(z$outer_fold, full_outer$outer_fold), ]
  stopifnot(nrow(z) == 5L, all(z$n_eval == base$n_eval),
    all(z$eval_events == base$eval_events))
  paired[[paste(v, a)]] <- do.call(rbind, lapply(comparison_metrics, function(m) {
    delta <- base[[m]] - z[[m]]
    data.frame(variant = v, analysis = a, outer_fold = z$outer_fold, metric = m,
      full_value = base[[m]], ablated_value = z[[m]], full_minus_ablated = delta,
      full_model_advantage = if (grepl("IBS|Brier", m)) -delta else delta)
  }))
}
paired <- do.call(rbind, paired)
pair_groups <- split(paired, list(paired$variant, paired$analysis, paired$metric), drop = TRUE)
paired_summary <- do.call(rbind, lapply(pair_groups, function(z) {
  x <- z$full_model_advantage
  x <- x[is.finite(x)]
  data.frame(variant = z$variant[1], analysis = z$analysis[1], metric = z$metric[1],
    valid_folds = length(x), mean_full_advantage = if (length(x)) mean(x) else NA_real_,
    SD = if (length(x) > 1L) sd(x) else NA_real_,
    full_better_folds = sum(x > 1e-10), ablated_better_folds = sum(x < -1e-10),
    ties = sum(abs(x) <= 1e-10))
}))
# Compare genomic residual with vs without the clinical anchor at the SAME
# Script 11 configuration, independent of the clinical-token ablation.
a1 <- outer[outer$variant == "12D1_genomic_with_anchor" & outer$analysis == "matched_config", ]
a2 <- outer[outer$variant == "12D2_genomic_only" & outer$analysis == "matched_config", ]
a2 <- a2[match(a1$outer_fold, a2$outer_fold), ]
anchor_genomic <- do.call(rbind, lapply(comparison_metrics, function(m) {
  delta <- a1[[m]] - a2[[m]]
  data.frame(outer_fold = a1$outer_fold, metric = m, genomic_with_anchor = a1[[m]],
    genomic_only = a2[[m]], anchor_advantage = if (grepl("IBS|Brier", m)) -delta else delta)
}))
# Cross-fitted Brier contribution integrated for each patient (same IPCW rules).
# Does NOT pool fold-specific relative-risk scores for concordance.
long_groups <- split(long_all, list(long_all$variant, long_all$analysis), drop = TRUE)
patient_ib <- do.call(rbind, lapply(long_groups, function(z) {
  p <- split(z, z$patient_id)
  stopifnot(length(p) == 529L)
  do.call(rbind, lapply(p, function(q) {
    q <- q[order(q$time_days), ]
    stopifnot(nrow(q) == length(time_grid), all(abs(q$time_days - time_grid) < 1e-7))
    data.frame(variant = q$variant[1], analysis = q$analysis[1],
      patient_id = q$patient_id[1], outer_fold = q$outer_fold[1],
      integrated_IPCW_Brier = integrate_Brier(q$time_days, q$IPCW_Brier_contribution))
  }))
}))
patient_full <- patient_ib[patient_ib$variant == full_id, ]
patient_delta <- patient_ib[patient_ib$variant != full_id, ]
patient_delta$full_integrated_IPCW_Brier <- patient_full$integrated_IPCW_Brier[
  match(patient_delta$patient_id, patient_full$patient_id)]
patient_delta$full_model_advantage <- patient_delta$integrated_IPCW_Brier -
  patient_delta$full_integrated_IPCW_Brier
stopifnot(nrow(patient_delta) == 529L * nvar * length(analyses),
  all(is.finite(patient_delta$full_model_advantage)))
pooled_curves <- do.call(rbind, lapply(long_groups, function(z) {
  do.call(rbind, lapply(time_grid, function(t) {
    q <- z[z$time_days == t, ]
    stopifnot(nrow(q) == 529L)
    data.frame(variant = q$variant[1], analysis = q$analysis[1], time_days = t,
      n_supported = sum(is.finite(q$IPCW_Brier_contribution)),
      cross_fitted_Brier = if (all(is.finite(q$IPCW_Brier_contribution)))
        mean(q$IPCW_Brier_contribution) else NA_real_)
  }))
}))
pooled_IBS <- do.call(rbind, lapply(split(pooled_curves,
  list(pooled_curves$variant, pooled_curves$analysis), drop = TRUE), function(z) {
  z <- z[order(z$time_days), ]
  data.frame(variant = z$variant[1], analysis = z$analysis[1], n_patients = 529L, events = 159L,
    cross_fitted_IBS_0_to_5yr = integrate_Brier(z$time_days, z$cross_fitted_Brier))
}))
# Verify patient-level integration and time-curve integration agree.
for (i in seq_len(nrow(pooled_IBS))) {
  z <- pooled_IBS[i, ]
  q <- patient_ib[patient_ib$variant == z$variant & patient_ib$analysis == z$analysis, ]
  stopifnot(abs(mean(q$integrated_IPCW_Brier) - z$cross_fitted_IBS_0_to_5yr) < 1e-10)
}
ref_curve <- pooled_curves[pooled_curves$variant == full_id, ]
stopifnot(all(abs(ref_curve$cross_fitted_Brier -
  full_brier$cross_fitted_Brier[match(ref_curve$time_days, full_brier$time_days)]) < 1e-9))

# 11. Save results; keep all earlier scripts and results unchanged -------------
write_result(inner, "inner_tuning_results")
write_result(tuning, "inner_tuning_summary")
write_result(selected_all, "selected_hyperparameters")
write_result(outer_all, "outer_performance")
write_result(summary_tbl, "performance_summary")
write_result(paired, "paired_fold_comparison")
write_result(paired_summary, "paired_comparison_summary")
write_result(anchor_genomic, "genomic_anchor_contrast")
write_result(oof_all, "out_of_fold_predictions")
write_result(long_all, "out_of_fold_survival_curves")
write_result(curves_all, "outer_time_dependent_metrics")
write_result(pooled_curves, "cross_fitted_Brier_curve")
write_result(pooled_IBS, "cross_fitted_IBS")
write_result(patient_delta, "patient_paired_integrated_Brier")
write_result(history, "outer_training_history")
write_result(do.call(rbind, inner_scaling), "inner_clinical_scaling")
write_result(do.call(rbind, inner_pca), "inner_PCA_audit")
write_result(do.call(rbind, outer_scaling), "outer_clinical_scaling")
write_result(do.call(rbind, outer_pca), "outer_PCA_audit")
write_result(do.call(rbind, outer_anchor), "outer_anchor_coefficients")
saveRDS(list(specification = specification, selected = selected_all, outer = outer_all,
  summary = summary_tbl, pairwise = paired, patient_paired_Brier = patient_delta,
  pooled_IBS = pooled_IBS), file.path(model_dir, "ablation_results.rds"))
capture.output(sessionInfo(), file = file.path(results_dir, "sessionInfo_transformer_ablation.txt"))

# 12. Publication-ready figures (matched primary and retuned secondary) --------
order_ids <- c(full_id, variants$variant)
labels <- c("Full", "No attention", "No anchor", "Clinical only",
  "Genomic + anchor", "Genomic only")
cols <- c("#1D4ED8","#64748B","#D97706","#059669","#9333EA","#DC2626")
plot_comparison <- function(metric, title, ylab, file, ylim = NULL) {
  pdf(file.path(results_dir, paste0(prefix, file, ".pdf")), width = 9, height = 6)
  for (analysis in analyses) {
    z <- summary_tbl[summary_tbl$metric == metric &
      summary_tbl$analysis %in% c("reference", analysis), ]
    z <- z[match(order_ids, z$variant), ]
    stopifnot(all(is.finite(z$mean)))
    par(mar = c(9, 4, 4, 1))
    barplot(z$mean, names.arg = labels, col = cols, border = NA, las = 2,
      ylim = if (is.null(ylim)) c(0, max(z$mean) * 1.15) else ylim,
      ylab = ylab, main = paste(title, "\n", analysis))
    abline(h = z$mean[1], lty = 2, col = "grey40")
  }
  dev.off()
}
plot_comparison("harrell_C", "Ablation discrimination", "Mean Harrell C",
                "Harrell_C_comparison", c(0, 1))
plot_comparison("IBS_0_to_5yr", "Ablation probability error", "Mean integrated Brier score",
                "IBS_comparison")
pdf(file.path(results_dir, paste0(prefix, "cross_fitted_Brier_curves.pdf")),
    width = 9, height = 6)
for (analysis in analyses) {
  p <- pooled_curves[pooled_curves$analysis %in% c("reference", analysis), ]
  plot(NA, xlim = c(0, 5), ylim = c(0, max(p$cross_fitted_Brier) * 1.12),
    xlab = "Years since diagnosis", ylab = "Cross-fitted IPCW Brier score",
    main = paste("Transformer ablation: ", analysis))
  for (i in seq_along(order_ids)) {
    z <- p[p$variant == order_ids[i], ]
    z <- z[order(z$time_days), ]
    lines(z$time_days / 365, z$cross_fitted_Brier, col = cols[i],
      lwd = if (i == 1L) 3 else 1.5)
  }
  legend("topleft", labels, col = cols, lty = 1, lwd = c(3, rep(1.5, 5)), bty = "n")
}
dev.off()
pdf(file.path(results_dir, paste0(prefix, "paired_fold_advantage.pdf")), width = 9, height = 6)
for (metric in c("harrell_C", "IBS_0_to_5yr")) {
  z <- paired[paired$analysis == "matched_config" & paired$metric == metric, ]
  x <- match(z$variant, variants$variant)
  par(mar = c(9, 4, 4, 1))
  plot(x, z$full_model_advantage, xaxt = "n", pch = 19, col = cols[x + 1L],
    xlim = c(0.5, 5.5), ylim = range(c(0, z$full_model_advantage)),
    xlab = "", ylab = "Full model advantage (positive favors full)",
    main = paste("Matched fold contrasts:", metric))
  axis(1, at = 1:5, labels = labels[-1], las = 2)
  abline(h = 0, lty = 2, col = "grey40")
}
dev.off()
cat("\n============== SCRIPT 12 COMPLETE ==============\n")
cat("New inner evaluations:", nrow(inner), "| New outer refits:", nrow(outer),
    "| Reference outer folds:", nrow(full_outer), "\n")
print(summary_tbl[summary_tbl$metric %in% c("harrell_C","ipcw_C_5yr","IBS_0_to_5yr"), ],
      row.names = FALSE)
cat("\nPrimary matched contrasts (positive favors the full model):\n")
print(paired_summary[paired_summary$analysis == "matched_config" &
  paired_summary$metric %in% c("harrell_C","IBS_0_to_5yr"), ], row.names = FALSE)
cat("\nResults:", results_dir, "\nModels:", model_dir, "\n")
# Important: no naive independent-fold significance tests; external validation
# and a prespecified resampling/inference plan are required for stronger claims.
