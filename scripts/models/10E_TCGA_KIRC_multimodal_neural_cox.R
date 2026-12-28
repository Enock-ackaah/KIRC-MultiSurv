# ==============================================================================
# SCRIPT 10E — MULTIMODAL NEURAL COX SURVIVAL BASELINE (NO ATTENTION)
# TCGA-KIRC | 529 patients | 159 events | Frozen 5 x 5 nested CV
# ==============================================================================
options(stringsAsFactors = FALSE)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
results_dir <- file.path(project_root, "results")
modeling_dir <- file.path(project_root, "data", "multimodal_modeling")
model_dir <- file.path(project_root, "data", "models", "multimodal_neural_cox")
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
widths <- c(16L, 32L)
decays <- c(0.001, 0.01)
epoch_grid <- c(25L, 50L, 100L)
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
clinical_features <- c("age_z", "gender_Male", "stage_II", "stage_III", "stage_IV",
                       "grade_G2", "grade_G3", "grade_G4")
n_clinical <- length(clinical_features)
prefix <- "TCGA_KIRC_multimodal_neural_cox_"
write_result <- function(x, suffix) write.csv(
  x, file.path(results_dir, paste0(prefix, suffix, ".csv")),
  row.names = FALSE, na = "")
specification <- list(model = "multimodal_neural_cox", workflow_version = "10E-1",
  features = "8 clinical + 2000 fold-specific training-selected standardized genes",
  clinical_features = clinical_features,
  clinical_scaling = "training-only mean and SD; SD=1 if constant",
  architecture = "clinical 8->8; genomic 2000->width->8; fusion 16->8->1",
  activations = "ReLU; scalar linear log-risk output without bias",
  fusion = "concatenation of modality embeddings; no attention",
  grid = grid, dropout = dropout, learning_rate = learning_rate,
  optimizer = "Adam with weight decay", batch = "full training partition",
  loss = "mean negative Efron partial log-likelihood per event",
  device = "CPU", threads = threads,
  seed_rule = "2027 + 10000*k + 100*j + path_id; j=0 for refit",
  selection = "minimum mean inner validation IBS across all five folds",
  tie_break = "fewer epochs then smaller width then larger weight decay",
  horizons_days = horizons, time_grid_days = time_grid, tau = tau,
  min_G = min_G, tie_tol = tie_tol,
  torch_version = as.character(packageVersion("torch")),
  survival_version = as.character(packageVersion("survival")),
  R_version = R.version.string,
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

# 5. Dual-branch neural Cox network and Efron loss -----------------------------
survival_net <- nn_module(
  initialize = function(width, dropout) {
    self$clinical <- nn_sequential(
      nn_linear(n_clinical, 8L), nn_relu())
    self$genomic <- nn_sequential(
      nn_linear(n_genes, width), nn_relu(), nn_dropout(dropout),
      nn_linear(width, 8L), nn_relu())
    self$fusion <- nn_sequential(
      nn_linear(16L, 8L), nn_relu(), nn_dropout(dropout),
      nn_linear(8L, 1L, bias = FALSE))
  },
  forward = function(x_clinical, x_genomic) {
    c_embed <- self$clinical(x_clinical)
    g_embed <- self$genomic(x_genomic)
    self$fusion(torch_cat(list(c_embed, g_embed), dim = 2))$squeeze(2)
  }
)
as_tensors <- function(X) {
  list(clinical = torch_tensor(X[, seq_len(n_clinical), drop = FALSE],
                              dtype = torch_float()),
       genomic = torch_tensor(X[, n_clinical + seq_len(n_genes), drop = FALSE],
                             dtype = torch_float()))
}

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
fit_network <- function(tr, width, decay, seed, epochs, on_epoch = NULL) {
  set.seed(seed)
  torch_manual_seed(seed)
  model <- survival_net(as.integer(width), dropout)
  optimizer <- optim_adam(model$parameters, lr = learning_rate, weight_decay = decay)
  x <- as_tensors(tr$X)
  design <- efron_design(tr$y)
  history <- data.frame(epoch = seq_len(epochs), train_cox_loss = NA_real_)
  for (epoch in seq_len(epochs)) {
    model$train()
    optimizer$zero_grad()
    lp <- model(x$clinical, x$genomic)
    loss <- cox_loss(lp, design)
    value <- loss$item()
    if (!is.finite(value)) stop("Non-finite neural Cox training loss at epoch ", epoch)
    loss$backward()
    optimizer$step()
    history$train_cox_loss[epoch] <- value
    if (!is.null(on_epoch)) on_epoch(model, epoch, value)
  }
  list(model = model, history = history)
}
network_log_risk <- function(model, X) {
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
predict_network <- function(model, tr, ev) {
  eta_tr <- network_log_risk(model, tr$X)
  eta_ev <- network_log_risk(model, ev$X)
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
tune_partition <- function(split, k, j) {
  rows <- vector("list", nrow(path_grid))
  for (i in seq_len(nrow(path_grid))) {
    g <- path_grid[i, ]
    tab <- grid[grid$path_id == g$path_id, , drop = FALSE]
    tab$outer_fold <- k
    tab$inner_fold <- j
    tab$seed <- seed_for(k, j, g$path_id)
    tab$dropout <- dropout
    tab$learning_rate <- learning_rate
    tab$IBS_0_to_5yr <- tab$harrell_C <- tab$train_cox_loss <- NA_real_
    tab$status <- "not_completed"
    tab$fit_warnings <- ""
    tab$elapsed_seconds <- NA_real_
    start <- proc.time()[["elapsed"]]
    callback <- function(model, epoch, loss_value) {
      a <- match(epoch, tab$epochs)
      if (is.na(a)) return(invisible(NULL))
      z <- tryCatch({
        p <- predict_network(model, split$tr, split$ev)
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
      cat("Outer", k, "inner", j, "| width", g$width,
          "| decay", g$weight_decay, "| epoch", epoch,
          "| C", round(tab$harrell_C[a], 4),
          "| IBS", round(tab$IBS_0_to_5yr[a], 4),
          "|", tab$status[a], "\n")
      invisible(NULL)
    }
    err <- tryCatch({
      fit_network(split$tr, g$width, g$weight_decay, tab$seed[1],
                  max(epoch_grid), on_epoch = callback)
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
    stop("No valid 10E candidates in outer ", k, " inner ", j,
         ". First recorded error: ", out$fit_warnings[1])
  out
}

choose_parameters <- function(tab, k) {
  summary <- grid
  summary$outer_fold <- k
  summary$valid_inner_folds <- 0L
  summary$mean_IBS <- summary$SD_IBS <- summary$mean_Harrell_C <- NA_real_
  for (i in seq_len(nrow(summary))) {
    z <- tab[tab$candidate == summary$candidate[i], ]
    stopifnot(nrow(z) == 5L, !anyDuplicated(z$inner_fold))
    good <- z$status == "valid" & is.finite(z$IBS_0_to_5yr)
    summary$valid_inner_folds[i] <- sum(good)
    if (all(good)) {
      summary$mean_IBS[i] <- mean(z$IBS_0_to_5yr)
      summary$SD_IBS[i] <- sd(z$IBS_0_to_5yr)
      summary$mean_Harrell_C[i] <- mean(z$harrell_C)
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
refit_outer <- function(split, chosen, k) {
  tr <- split$tr; ev <- split$ev
  train <- tr$y; eval <- ev$y
  seed <- seed_for(k, 0L, chosen$path_id)
  f <- fit_network(tr, chosen$width, chosen$weight_decay, seed, chosen$epochs)
  p <- predict_network(f$model, tr, ev)
  z <- score_partition(split, p)
  curves <- z$curves
  curves$outer_fold <- k
  ix <- match(horizons, time_grid)
  stopifnot(!anyNA(ix))
  stopifnot(is.finite(z$IBS), is.finite(z$harrell$harrell_C))
  metrics <- data.frame(model = "multimodal_neural_cox", outer_fold = k,
    width = chosen$width, weight_decay = chosen$weight_decay, epochs = chosen$epochs,
    dropout = dropout, learning_rate = learning_rate,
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
  folder <- file.path(model_dir, paste0("outer_fold_", k))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  # The tensor weights and plain-R metadata are saved independently.
  torch_save(f$model$state_dict(), file.path(folder, "neural_cox_state.pt"))
  saveRDS(list(selected = chosen, seed = seed, specification = specification,
    features = colnames(tr$X), clinical_features = clinical_features,
    genes = colnames(tr$X)[n_clinical + seq_len(n_genes)],
    clinical_scaling = split$clinical_scaling, training_ids = train$patient_id,
    log_risk_center = p$center, training_censor_KM = z$censor_fit,
    baseline_cumulative_hazard = data.frame(time = p$event_times,
      hazard = p$cumulative_hazard)), file.path(folder, "neural_cox_metadata.rds"))
  write.csv(oof, file.path(folder, "held_out_predictions.csv"), row.names = FALSE)
  write.csv(f$history, file.path(folder, "training_history.csv"), row.names = FALSE)
  cat("OUTER", k, "| width", chosen$width, "| decay", chosen$weight_decay,
      "| epochs", chosen$epochs, "| C", round(metrics$harrell_C, 4),
      "| IBS", round(z$IBS, 4), "\n")
  list(metrics = metrics, curves = curves, predictions = oof, long = long,
    history = transform(f$history, outer_fold = k),
    clinical_scaling = transform(split$clinical_scaling, outer_fold = k))
}

# 8. Execute frozen nested CV with safe inner-fold checkpoints -----------------
inner_results <- tuning_results <- choices <- outer_results <- inner_scaling <- list()
for (k in seq_len(5L)) {
  fold <- partitions[[k]]
  dev <- as.character(fold$development_ids)
  test <- as.character(fold$test_ids)
  stopifnot(!anyDuplicated(dev), !anyDuplicated(test), !length(intersect(dev, test)),
    setequal(c(dev, test), cohort$patient_id), length(fold$inner_partitions) == 5L)
  val_all <- unlist(lapply(fold$inner_partitions, function(x)
    as.character(x$validation_ids)), use.names = FALSE)
  stopifnot(!anyDuplicated(val_all), setequal(val_all, dev))
  root <- file.path(modeling_dir, paste0("outer_fold_", k))
  folder <- file.path(model_dir, paste0("outer_fold_", k))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  temp <- vector("list", 5L)
  for (j in seq_len(5L)) {
    sub <- fold$inner_partitions[[j]]
    tr <- as.character(sub$train_ids); va <- as.character(sub$validation_ids)
    stopifnot(!anyDuplicated(tr), !anyDuplicated(va), !length(intersect(tr, va)),
      setequal(c(tr, va), dev), !length(intersect(c(tr, va), test)))
    input <- file.path(root, paste0("inner_fold_", j))
    paths <- file.path(input, rep(c("training", "evaluation"), each = 2L),
      rep(c("modeling_predictors.rds", "survival_outcomes.rds"), 2L))
    stopifnot(all(file.exists(paths)))
    key <- list(specification = specification, train_ids = tr, validation_ids = va,
                hashes = unname(tools::md5sum(paths)),
                cohort_hash = unname(tools::md5sum(file.path(results_dir,
                  "TCGA_KIRC_legacy_procurement_audit_529.csv"))))
    stopifnot(!anyNA(key$hashes), !anyNA(key$cohort_hash))
    checkpoint <- file.path(folder, paste0("inner_fold_", j, "_checkpoint.rds"))
    old <- if (resume && file.exists(checkpoint))
      tryCatch(readRDS(checkpoint), error = function(e) NULL) else NULL
    if (!is.null(old) && identical(old$key, key) &&
        nrow(old$results) == nrow(grid) && all(old$results$status == "valid") &&
        all(is.finite(old$results$IBS_0_to_5yr))) {
      temp[[j]] <- old$results
      inner_scaling[[paste(k, j, sep = "_")]] <- old$scaling
      cat("Reused verified checkpoint: outer", k, "inner", j, "\n")
    } else {
      split <- load_partition(input, tr, va)
      scaling <- transform(split$clinical_scaling, outer_fold = k, inner_fold = j)
      temp[[j]] <- tune_partition(split, k, j)
      inner_scaling[[paste(k, j, sep = "_")]] <- scaling
      saveRDS(list(key = key, results = temp[[j]], scaling = scaling), checkpoint)
      rm(split)
    }
    write.csv(temp[[j]], file.path(folder, paste0("inner_fold_", j, "_tuning.csv")),
      row.names = FALSE)
  }
  inner_results[[k]] <- do.call(rbind, temp)
  selection <- choose_parameters(inner_results[[k]], k)
  tuning_results[[k]] <- selection$grid
  choices[[k]] <- selection$chosen
  saveRDS(selection, file.path(folder, "inner_selection.rds"))
  write.csv(inner_results[[k]], file.path(folder, "inner_tuning.csv"), row.names = FALSE)
  # Outer test data are first read after selection has been saved.
  outer_results[[k]] <- refit_outer(load_partition(file.path(root, "outer_refit"),
    dev, test), choices[[k]], k)
  gc(verbose = FALSE)
}

# 9. Consolidate held-out predictions and quality checks -----------------------
bind_field <- function(x, f) do.call(rbind, lapply(x, function(y) y[[f]]))
outer_metrics <- bind_field(outer_results, "metrics")
curves <- bind_field(outer_results, "curves")
oof <- bind_field(outer_results, "predictions")
oof_long <- bind_field(outer_results, "long")
history <- bind_field(outer_results, "history")
clinical_scaling <- bind_field(outer_results, "clinical_scaling")
inner <- do.call(rbind, inner_results)
tuning <- do.call(rbind, tuning_results)
selected <- do.call(rbind, choices)
stopifnot(nrow(inner) == 300L, nrow(tuning) == 60L, nrow(selected) == 5L,
  nrow(outer_metrics) == 5L, nrow(oof) == 529L, !anyDuplicated(oof$patient_id),
  setequal(oof$patient_id, cohort$patient_id), sum(oof$PFI_event) == 159L,
  nrow(oof_long) == 529L * length(time_grid),
  !anyDuplicated(oof_long[, c("patient_id", "time_days")]),
  nrow(history) == sum(selected$epochs),
  !anyDuplicated(history[, c("outer_fold", "epoch")]),
  all(is.finite(history$train_cox_loss)))
for (k in 1:5)
  stopifnot(setequal(oof$patient_id[oof$outer_fold == k], partitions[[k]]$test_ids))
oof <- oof[match(cohort$patient_id, oof$patient_id), ]
stopifnot(all(oof$PFI_event == cohort$PFI_event), all(oof$PFI_time_days == cohort$PFI_time_days))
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

# 10. Save model results ------------------------------------------------------
write_result(inner, "inner_tuning_results")
write_result(tuning, "inner_tuning_summary")
write_result(selected, "selected_hyperparameters")
write_result(outer_metrics, "outer_performance")
write_result(summary_tbl, "performance_summary")
write_result(oof, "out_of_fold_predictions")
write_result(oof_long, "out_of_fold_survival_curves")
write_result(curves, "outer_time_dependent_metrics")
write_result(pooled_brier, "cross_fitted_Brier_curve")
write_result(history, "outer_training_history")
write_result(clinical_scaling, "outer_clinical_scaling")
write_result(do.call(rbind, inner_scaling), "inner_clinical_scaling")
write_result(data.frame(n_patients = nrow(oof), events = sum(oof$PFI_event),
  cross_fitted_IBS_0_to_5yr = pooled_ibs,
  valid_outer_folds = sum(is.finite(outer_metrics$IBS_0_to_5yr))), "cross_fitted_IBS")
saveRDS(list(specification = specification, selected = selected,
  inner = inner, tuning = tuning, outer = outer_metrics, summary = summary_tbl,
  predictions = oof), file.path(model_dir, "neural_cox_cv_results.rds"))
capture.output(sessionInfo(), file = file.path(results_dir, "sessionInfo_multimodal_neural_cox.txt"))

# 11. Compare completed baselines on exactly the same outer patients ----------
baseline_names <- c("clinical_ridge_cox", "genomic_elastic_net_cox",
                    "multimodal_elastic_net_cox", "multimodal_random_survival_forest")
comparison_metrics <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
                        paste0("AUC_", horizon_labels), paste0("Brier_", horizon_labels))
comparison <- data.frame(model = "multimodal_neural_cox", summary_tbl)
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
      metric = m, baseline_value = base[[m]], neural_cox_value = outer_metrics[[m]],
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
  main = "Multimodal neural Cox: outer test folds")
abline(h = 0.5, lty = 2, col = "grey50")
dev.off()
pdf(file.path(results_dir, paste0(prefix, "Brier_curves.pdf")), width = 8, height = 5)
plot(NA, xlim = c(0, 5), ylim = c(0, max(c(0.25, curves$Brier, curves$null_Brier), na.rm = TRUE) * 1.1),
  xlab = "Years since diagnosis", ylab = "IPCW Brier score",
  main = "Multimodal neural Cox: held-out Brier curves")
for (k in 1:5) {
  z <- curves[curves$outer_fold == k, ]
  lines(z$time_days / 365, z$Brier, col = "#93C5FD")
  lines(z$time_days / 365, z$null_Brier, col = "grey75", lty = 2)
}
lines(pooled_brier$time_days / 365, pooled_brier$cross_fitted_Brier,
  col = "#1D4ED8", lwd = 3)
legend("topleft", c("Neural Cox fold", "Training KM null fold", "Cross-fitted neural Cox"),
  col = c("#93C5FD", "grey75", "#1D4ED8"), lty = c(1, 2, 1), lwd = c(1, 1, 3), bty = "n")
dev.off()
pdf(file.path(results_dir, paste0(prefix, "outer_training_loss.pdf")), width = 8, height = 5)
plot(NA, xlim = c(1, max(history$epoch)), ylim = range(history$train_cox_loss),
  xlab = "Training epoch", ylab = "Negative Efron partial log-likelihood per event",
  main = "Multimodal neural Cox: outer-refit training loss")
cols <- c("#2563EB", "#D97706", "#059669", "#9333EA", "#DC2626")
for (k in 1:5) {
  z <- history[history$outer_fold == k, ]
  lines(z$epoch, z$train_cox_loss, col = cols[k], lwd = 1.5)
}
legend("topright", paste("Fold", 1:5), col = cols, lty = 1, bty = "n")
dev.off()
cat("\n============== MULTIMODAL NEURAL COX RESULTS ==============\n")
print(selected, row.names = FALSE)
print(outer_metrics, row.names = FALSE)
print(summary_tbl, row.names = FALSE)
cat("\n============= BASELINE COMPARISON =============\n")
print(comparison[comparison$metric %in% comparison_metrics, ], row.names = FALSE)
cat("\nCross-fitted IBS:", pooled_ibs,
    "\nUnique outer-test patients:", nrow(oof), "| Events:", sum(oof$PFI_event),
    "\nResults:", results_dir, "\n")
