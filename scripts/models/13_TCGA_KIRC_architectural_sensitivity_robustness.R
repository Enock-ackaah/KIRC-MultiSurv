# ==============================================================================
# SCRIPT 13: ARCHITECTURAL SENSITIVITY AND ROBUSTNESS ANALYSIS
# TCGA-KIRC | Diagnosis-based PFI | 529 patients | 159 events
# Exploratory follow-up to Scripts 11 and 12; frozen 5 x 5 nested CV.
# ==============================================================================

# 1. Project configuration -----------------------------------------------------
options(stringsAsFactors = FALSE)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
results_dir <- file.path(project_root, "results")
modeling_dir <- file.path(project_root, "data", "multimodal_modeling")
model_dir <- file.path(project_root, "data", "models", "transformer_sensitivity")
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
torch_set_num_threads(2L)
set.seed(2027); torch_manual_seed(2027L)
resume <- TRUE
prefix <- "TCGA_KIRC_transformer_sensitivity_"
write_result <- function(x, suffix) {
  write.csv(x, file.path(results_dir, paste0(prefix, suffix, ".csv")),
            row.names = FALSE, na = "")
}

# 2. Original model and assessment constants ----------------------------------
n_genes <- 2000L
n_pcs <- 50L
pc_group_size <- 10L
n_genomic_tokens <- n_pcs %/% pc_group_size
n_heads <- 2L
clinical_features <- c("age_z","gender_Male","stage_II","stage_III",
                       "stage_IV","grade_G2","grade_G3","grade_G4")
n_clinical <- length(clinical_features)
anchor_theta <- 1
dropout <- 0.30
learning_rate <- 0.001
tau <- 1825
time_grid <- (0:60) * 365 / 12
horizons <- c(365, 1095, 1825)
horizon_labels <- c("1yr", "3yr", "5yr")
min_G <- 0.05
tie_tol <- 1e-8
cfg <- list(clinical_tokens = TRUE, genomic_tokens = TRUE, attention = TRUE)
seed_offsets <- c(0L, 100000L, 200000L)

# 3. Reuse only verified function definitions from Script 12 -------------------
# Do not source Script 12 (that would restart its full ablation experiment).
# This imports only named function/module definitions, never training loops,
# file-writing statements, or the Script 12 main execution.
script12_name <- "12_TCGA_KIRC_transformer_ablation_studies.R"
script12_path <- Sys.getenv("TCGA_KIRC_SCRIPT12", unset = file.path(project_root, "scripts", "models", script12_name))
if (!file.exists(script12_path)) stop("Set TCGA_KIRC_SCRIPT12 to the included Script 12 file.")
required_helpers <- c(
  "load_split", "fit_clinical_anchor", "load_partition",
  "step_value", "make_censor_KM", "get_G", "pair_score", "harrell",
  "ipcw_concordance", "evaluate_time", "integrate_Brier",
  "transformer_block", "tokenwise_block", "ablation_net", "as_tensors",
  "parameter_count", "efron_design", "cox_loss", "test_efron_loss",
  "seed_for", "network_residual", "predict_from_scores", "score_partition",
  "audit_reproduction", "atomic_rds", "valid_checkpoint", "input_hash",
  "bind_union"
)
expressions <- parse(script12_path, keep.source = FALSE)
imported <- character()
for (expr in expressions) {
  if (!is.call(expr) || length(expr) != 3L ||
      !identical(expr[[1L]], as.name("<-")) || !is.symbol(expr[[2L]])) next
  nm <- as.character(expr[[2L]])
  if (!nm %in% required_helpers) next
  rhs <- expr[[3L]]
  stopifnot(is.call(rhs), as.character(rhs[[1L]]) %in% c("function","nn_module"),
            !nm %in% imported)
  eval(expr, envir = .GlobalEnv)
  imported <- c(imported, nm)
}
stopifnot(setequal(imported, required_helpers))
test_efron_loss()

# 4. Frozen cohort, reference and audit inputs ---------------------------------
cohort_path <- file.path(results_dir, "TCGA_KIRC_legacy_procurement_audit_529.csv")
partition_path <- file.path(project_root, "data", "experimental_design",
                            "TCGA_KIRC_nested_cv_partitions.rds")
cohort <- read.csv(cohort_path)
cohort$patient_id <- as.character(cohort$patient_id)
cohort$PFI_time_days <- as.numeric(cohort$PFI_time_days)
cohort$PFI_event <- as.integer(cohort$PFI_event)
stopifnot(nrow(cohort) == 529L, !anyDuplicated(cohort$patient_id),
          !anyNA(cohort[, c("patient_id","PFI_time_days","PFI_event")]),
          all(is.finite(cohort$PFI_time_days)), all(cohort$PFI_time_days > 0),
          all(cohort$PFI_event %in% 0:1), sum(cohort$PFI_event) == 159L)
partitions <- readRDS(partition_path)
stopifnot(length(partitions) == 5L)
test_ids <- unlist(lapply(partitions, function(x) as.character(x$test_ids)),
                   use.names = FALSE)
stopifnot(length(test_ids) == 529L, !anyDuplicated(test_ids),
          setequal(test_ids, cohort$patient_id))
ref_prefix <- file.path(results_dir, "TCGA_KIRC_multimodal_transformer_cox_")
read_ref <- function(s) read.csv(paste0(ref_prefix, s, ".csv"), check.names = FALSE)
full_choices <- read_ref("selected_hyperparameters")
full_outer <- read_ref("outer_performance")
full_oof <- read_ref("out_of_fold_predictions")
full_long <- read_ref("out_of_fold_survival_curves")
full_curves <- read_ref("outer_time_dependent_metrics")
ref_inner_pc <- read_ref("inner_PCA_audit")
ref_outer_pc <- read_ref("outer_PCA_audit")
ref_inner_scale <- read_ref("inner_clinical_scaling")
ref_outer_scale <- read_ref("outer_clinical_scaling")
ref_anchor_coef <- read_ref("outer_anchor_coefficients")
clinical_outer <- read.csv(file.path(results_dir,
  "TCGA_KIRC_clinical_ridge_cox_outer_performance.csv"))
clinical_oof <- read.csv(file.path(results_dir,
  "TCGA_KIRC_clinical_ridge_cox_out_of_fold_predictions.csv"))
stopifnot(nrow(full_choices) == 5L, nrow(full_outer) == 5L,
          setequal(full_choices$outer_fold, 1:5), setequal(full_outer$outer_fold, 1:5),
          all(full_choices$selected), all(full_choices$valid_inner_folds == 5L),
          nrow(full_oof) == 529L, !anyDuplicated(full_oof$patient_id),
          nrow(clinical_oof) == 529L, !anyDuplicated(clinical_oof$patient_id),
          nrow(full_long) == 529L * length(time_grid),
          nrow(full_curves) == 5L * length(time_grid),
          nrow(clinical_outer) == 5L, setequal(clinical_outer$outer_fold, 1:5))
for (nm in c("full_oof","clinical_oof")) {
  q <- get(nm)
  q <- q[match(cohort$patient_id, q$patient_id), ]
  stopifnot(identical(as.character(q$patient_id), cohort$patient_id),
            all(q$PFI_time_days == cohort$PFI_time_days),
            all(q$PFI_event == cohort$PFI_event))
  for (k in 1:5) stopifnot(setequal(q$patient_id[q$outer_fold == k],
                                   partitions[[k]]$test_ids))
}
snap_time <- function(x) {
  j <- vapply(x, function(t) which.min(abs(time_grid - t)), integer(1))
  stopifnot(all(abs(time_grid[j] - x) < 1e-7))
  time_grid[j]
}
full_long$time_days <- snap_time(full_long$time_days)
full_curves$time_days <- snap_time(full_curves$time_days)

# 5. Sensitivity design: one change at a time, plus two joint scenarios --------
# NA epochs or weight decay means reuse original Script 11 fold setting.
design <- data.frame(
  scenario = c("S00_reference_replay","S01_penalty_zero","S02_penalty_low",
    "S03_penalty_high","S04_decay_zero","S05_decay_low",
    "S06_epochs_100","S07_epochs_200","S08_anchor_half","S09_anchor_zero",
    "S10_nonzero_head","S11_joint_low_penalty_long","S12_joint_no_anchor_long"),
  factor = c("reference","penalty","penalty","penalty","weight_decay",
    "weight_decay","epochs","epochs","anchor","anchor","initialization",
    "joint","joint"),
  lambda = c(0.01,0,0.001,0.1,0.01,0.01,0.01,0.01,0.01,0.01,0.01,0.001,0.001),
  decay_override = c(NA,NA,NA,NA,0,0.0001,NA,NA,NA,NA,NA,NA,NA),
  epoch_override = c(NA,NA,NA,NA,NA,NA,100L,200L,NA,NA,NA,200L,200L),
  alpha = c(1,1,1,1,1,1,1,1,0.5,0,1,1,0),
  head_sd = c(rep(0,10),0.01,0,0)
)
design$candidate <- seq_len(nrow(design))
stopifnot(nrow(design) == 13L, !anyDuplicated(design$scenario))
fold_design <- function(k) {
  b <- full_choices[full_choices$outer_fold == k, ]
  stopifnot(nrow(b) == 1L, b$width %in% c(8,16),
            b$weight_decay %in% c(0.001,0.01), b$epochs %in% c(10,25,50))
  z <- design
  z$width <- b$width
  z$path_id <- b$path_id
  z$epochs <- ifelse(is.na(z$epoch_override), b$epochs, z$epoch_override)
  z$weight_decay <- ifelse(is.na(z$decay_override), b$weight_decay, z$decay_override)
  z$outer_fold <- k
  z
}
expanded_design <- do.call(rbind, lapply(1:5, fold_design))
write_result(expanded_design, "design")
ref_suffixes <- c("selected_hyperparameters","outer_performance","out_of_fold_predictions",
  "out_of_fold_survival_curves","outer_time_dependent_metrics","inner_PCA_audit",
  "outer_PCA_audit","inner_clinical_scaling","outer_clinical_scaling","outer_anchor_coefficients")
hash_inputs <- c(script12_path, cohort_path, partition_path,
  paste0(ref_prefix, ref_suffixes, ".csv"),
  file.path(results_dir, c("TCGA_KIRC_clinical_ridge_cox_outer_performance.csv",
    "TCGA_KIRC_clinical_ridge_cox_out_of_fold_predictions.csv")))
hashes <- unname(tools::md5sum(hash_inputs))
stopifnot(!anyNA(hashes))
specification <- list(version = "13-1", design = expanded_design,
  seed_offsets = seed_offsets, input_hashes = hashes, learning_rate = learning_rate,
  dropout = dropout, n_heads = n_heads, n_pcs = n_pcs, time_grid = time_grid,
  torch = as.character(packageVersion("torch")),
  survival = as.character(packageVersion("survival")), R = R.version.string,
  estimand = "retrospective diagnosis-based PFI; prediction-time availability unverified",
  analysis = "exploratory post-ablation; matched and nested inner-selected; no external validation",
  objective = "negative Efron partial log likelihood/event + lambda * mean(delta^2)",
  risk = "alpha * clinical Cox log-risk + transformer correction",
  selection = "minimum mean IBS across five inner folds; ties within 1e-10 favor fixed candidate order")
saveRDS(specification, file.path(model_dir, "specification.rds"))

# 6. Training, predictions and model initialization ----------------------------
train_sensitivity <- function(tr, settings, seed, epochs = settings$epochs,
                              on_epoch = NULL) {
  set.seed(seed)
  torch_manual_seed(seed)
  model <- ablation_net(as.integer(settings$width), dropout, cfg)
  # Use the R RNG for nonzero head initialization, preserving Torch RNG state.
  if (settings$head_sd > 0) {
    w <- matrix(rnorm(2L * settings$width, sd = settings$head_sd), nrow = 1L)
    with_no_grad({ model$head$weight$copy_(torch_tensor(w, dtype = torch_float())) })
  }
  opt <- optim_adam(model$parameters, lr = learning_rate,
                    weight_decay = settings$weight_decay)
  x <- as_tensors(tr$X)
  baseline <- torch_tensor(settings$alpha * tr$anchor, dtype = torch_float())
  ef <- efron_design(tr$y)
  h <- data.frame(epoch = seq_len(epochs), train_cox_loss = NA_real_,
                  train_objective = NA_real_, train_residual_RMS = NA_real_)
  for (epoch in seq_len(epochs)) {
    model$train()
    opt$zero_grad()
    delta <- model(x$clinical, x$genomic)
    loss <- cox_loss(baseline + delta, ef)
    penalty <- delta$pow(2)$mean()
    objective <- loss + settings$lambda * penalty
    h$train_cox_loss[epoch] <- loss$item()
    h$train_objective[epoch] <- objective$item()
    h$train_residual_RMS[epoch] <- sqrt(penalty$item())
    stopifnot(all(is.finite(unlist(h[epoch, ]))))
    objective$backward()
    opt$step()
    if (!is.null(on_epoch)) on_epoch(model, epoch, h[epoch, ])
  }
  list(model = model, history = h)
}
predict_sensitivity <- function(model, split, settings) {
  tr <- split$tr; ev <- split$ev
  dtr <- network_residual(model, tr$X)
  dev <- network_residual(model, ev$X)
  p <- predict_from_scores(tr, ev,
    settings$alpha * tr$anchor + dtr, settings$alpha * ev$anchor + dev)
  p$delta <- dev
  p$anchor <- settings$alpha * ev$anchor
  p
}

# 7. Evaluate, retain individual patient contributions and outer model states --
evaluate_model <- function(split, p, settings, seed) {
  z <- score_partition(split, p)
  stopifnot(is.finite(z$IBS), is.finite(z$harrell$harrell_C))
  ix <- match(horizons, time_grid)
  tr <- split$tr; ev <- split$ev
  a <- score_partition(split, predict_from_scores(tr, ev, tr$anchor, ev$anchor))
  metrics <- data.frame(
    harrell_C = z$harrell$harrell_C,
    ipcw_C_5yr = ipcw_concordance(tr$y, ev$y, p$lp, z$censor_fit),
    IBS_0_to_5yr = z$IBS, null_IBS_0_to_5yr = z$null_IBS,
    anchor_Harrell_C = a$harrell$harrell_C, anchor_IBS = a$IBS,
    residual_SD = sd(p$delta), unscaled_anchor_SD = sd(ev$anchor),
    scaled_anchor_SD = sd(p$anchor),
    residual_to_unscaled_anchor_SD = sd(p$delta) / sd(ev$anchor),
    n_train = nrow(tr$y), n_eval = nrow(ev$y),
    eval_events = sum(ev$y$PFI_event), seed = seed)
  oof <- ev$y
  oof$linear_predictor <- p$lp
  oof$relative_risk <- p$risk
  oof$clinical_anchor_log_risk <- p$anchor
  oof$transformer_correction <- p$delta
  for (i in seq_along(ix)) {
    nm <- horizon_labels[i]
    metrics[[paste0("AUC_",nm)]] <- z$curves$AUC[ix[i]]
    metrics[[paste0("Brier_",nm)]] <- z$curves$Brier[ix[i]]
    oof[[paste0("survival_",nm)]] <- p$survival[, ix[i]]
  }
  long <- data.frame(patient_id = rep(ev$y$patient_id, times = length(time_grid)),
    time_days = rep(time_grid, each = nrow(ev$y)),
    survival_probability = as.vector(p$survival),
    IPCW_Brier_contribution = unlist(lapply(z$tm, function(x) x$contribution)))
  list(metrics = metrics, predictions = oof, long = long, curves = z$curves,
       censor_fit = z$censor_fit, center = p$center,
       baseline = data.frame(time = p$event_times, hazard = p$cumulative_hazard))
}
# Tag all result tables consistently.
tag <- function(d, s, k, run, seed_offset) {
  d$scenario <- s$scenario
  d$outer_fold <- k
  d$run <- run
  d$seed_offset <- seed_offset
  d
}

# 8. Checkpointing and inner-fold sensitivity evaluation ----------------------
checkpoint_key <- function(k,j,folder,train_ids,eval_ids) {
  list(specification = specification, outer_fold = k, inner_fold = j,
       input_hashes = input_hash(folder), train_ids = train_ids, eval_ids = eval_ids)
}
inner_evaluate <- function(split, scenarios, k, j) {
  # Reuse a training path only when all train-time settings are identical.
  path <- with(scenarios, paste(width, weight_decay, lambda, alpha,
                               head_sd, path_id, sep = "|"))
  rows <- list()
  for (group in unique(path)) {
    ss <- scenarios[path == group, , drop = FALSE]
    seed <- seed_for(k, j, ss$path_id[1])
    on_epoch <- function(model, epoch, history) {
      ii <- which(ss$epochs == epoch)
      if (!length(ii)) return(invisible(NULL))
      for (i in ii) {
        s <- ss[i, , drop = FALSE]
        z <- tryCatch({
          p <- predict_sensitivity(model, split, s)
          evaluate_model(split, p, s, seed)$metrics
        }, error = function(e) e)
        if (inherits(z,"error")) stop(conditionMessage(z))
        rows[[s$scenario]] <<- cbind(s, inner_fold = j, z,
                                     train_cox_loss = history$train_cox_loss,
                                     status = "valid")
        cat("Outer",k,"Inner",j,s$scenario,
            "| C",round(z$harrell_C,4),"| IBS",round(z$IBS_0_to_5yr,4),"\n")
      }
      invisible(NULL)
    }
    train_sensitivity(split$tr, ss[1, , drop = FALSE], seed,
                      epochs = max(ss$epochs), on_epoch = on_epoch)
    gc(verbose = FALSE)
  }
  tab <- do.call(rbind, rows)
  stopifnot(nrow(tab) == nrow(scenarios), !anyDuplicated(tab$scenario))
  tab
}
select_inner <- function(table, scenarios) {
  out <- scenarios
  out$mean_IBS <- out$SD_IBS <- out$mean_C <- NA_real_
  out$valid_inner_folds <- 0L
  for (i in seq_len(nrow(out))) {
    z <- table[table$scenario == out$scenario[i], ]
    stopifnot(nrow(z) == 5L, setequal(z$inner_fold, 1:5))
    out$valid_inner_folds[i] <- sum(is.finite(z$IBS_0_to_5yr) & z$status == "valid")
    if (out$valid_inner_folds[i] == 5L) {
      out$mean_IBS[i] <- mean(z$IBS_0_to_5yr)
      out$SD_IBS[i] <- sd(z$IBS_0_to_5yr)
      out$mean_C[i] <- mean(z$harrell_C)
    }
  }
  stopifnot(any(is.finite(out$mean_IBS)))
  best <- min(out$mean_IBS, na.rm = TRUE)
  i <- which(is.finite(out$mean_IBS) & out$mean_IBS <= best + 1e-10)
  i <- i[order(out$candidate[i])][1]
  out$selected <- seq_len(nrow(out)) == i
  out
}

# 9. Outer fitting and saved model metadata -----------------------------------
fit_outer <- function(split, settings, k, seed_offset = 0L, folder) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  seed <- seed_for(k, 0L, settings$path_id) + seed_offset
  fit <- train_sensitivity(split$tr, settings, seed)
  pred <- predict_sensitivity(fit$model, split, settings)
  z <- evaluate_model(split, pred, settings, seed)
  z$metrics <- cbind(settings, z$metrics,
                     parameters = parameter_count(fit$model),
                     final_train_cox_loss = tail(fit$history$train_cox_loss,1))
  z$history <- fit$history
  torch_save(fit$model$state_dict(), file.path(folder,"model_state.pt"))
  saveRDS(list(settings = settings, specification = specification, seed = seed,
    genes = rownames(split$pca_rotation), pca_rotation = split$pca_rotation,
    clinical_scaling = split$clinical_scaling, pca_summary = split$pca_summary,
    anchor_beta = split$anchor_beta, training_ids = split$tr$y$patient_id,
    log_risk_center = z$center, baseline = z$baseline,
    censor_fit = z$censor_fit), file.path(folder,"model_metadata.rds"))
  z
}
fit_or_resume <- function(split, settings, k, offset, key, folder) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(folder,"checkpoint.rds")
  ck <- list(key = key, settings = settings, offset = offset)
  old <- valid_checkpoint(path, ck)
  if (!is.null(old) && file.exists(file.path(folder,"model_state.pt")) &&
      file.exists(file.path(folder,"model_metadata.rds")) &&
      identical(as.character(old$result$predictions$patient_id),
                as.character(split$ev$y$patient_id))) {
    cat("Verified outer checkpoint:",settings$scenario,k,offset,"\n")
    return(old$result)
  }
  z <- fit_outer(split, settings, k, offset, folder)
  atomic_rds(list(key = ck, result = z), path)
  cat("Outer",k,settings$scenario,"Seed offset",offset,
      "| C",round(z$metrics$harrell_C,4),"| IBS",round(z$metrics$IBS_0_to_5yr,4),"\n")
  z
}
verify_reference <- function(z, k) {
  ref <- full_outer[full_outer$outer_fold == k, ]
  p <- z$predictions
  q <- full_oof[match(p$patient_id, full_oof$patient_id), ]
  stopifnot(identical(as.character(p$patient_id), as.character(q$patient_id)))
  audit <- data.frame(outer_fold = k,
    max_abs_LP_difference = max(abs(p$linear_predictor - q$linear_predictor)),
    harrell_difference = z$metrics$harrell_C - ref$harrell_C,
    IBS_difference = z$metrics$IBS_0_to_5yr - ref$IBS_0_to_5yr,
    anchor_IBS_difference = z$metrics$anchor_IBS - ref$anchor_IBS,
    parameters_match = z$metrics$parameters == ref$parameters)
  audit$passed <- with(audit, max_abs_LP_difference < 5e-5 &
    abs(harrell_difference) < 1e-4 & abs(IBS_difference) < 1e-6 &
    abs(anchor_IBS_difference) < 1e-8 & parameters_match)
  audit
}

# 10. Run all nested experiments ---------------------------------------------
all_inner <- all_tuning <- all_outer <- all_seed <- all_audit <- list()
for (k in 1:5) {
  cat("\n================ OUTER FOLD",k,"================\n")
  f <- partitions[[k]]
  dev <- as.character(f$development_ids)
  test <- as.character(f$test_ids)
  stopifnot(!anyDuplicated(dev), !anyDuplicated(test), !length(intersect(dev,test)),
            setequal(c(dev,test),cohort$patient_id),length(f$inner_partitions)==5L)
  val_all <- unlist(lapply(f$inner_partitions,function(x)as.character(x$validation_ids)),
                    use.names=FALSE)
  stopifnot(!anyDuplicated(val_all),setequal(val_all,dev))
  root <- file.path(modeling_dir,paste0("outer_fold_",k))
  outdir <- file.path(model_dir,paste0("outer_fold_",k))
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  scenarios <- fold_design(k)
  inner_rows <- list()
  for (j in 1:5) {
    f1 <- f$inner_partitions[[j]]
    train <- as.character(f1$train_ids)
    val <- as.character(f1$validation_ids)
    stopifnot(!anyDuplicated(train),!anyDuplicated(val),!length(intersect(train,val)),
              setequal(c(train,val),dev),!length(intersect(c(train,val),test)))
    folder <- file.path(root,paste0("inner_fold_",j))
    key <- checkpoint_key(k,j,folder,train,val)
    cp <- file.path(outdir,paste0("inner_",j,".rds"))
    old <- valid_checkpoint(cp,key)
    if (!is.null(old) && nrow(old$table)==nrow(scenarios) &&
        all(old$table$status=="valid") && all(is.finite(old$table$IBS_0_to_5yr))) {
      tab <- old$table
      cat("Verified inner checkpoint",k,j,"\n")
    } else {
      s <- load_partition(folder,train,val)
      audit_reproduction(s$pca_summary,s$clinical_scaling,k,j)
      tab <- inner_evaluate(s,scenarios,k,j)
      atomic_rds(list(key=key,table=tab),cp)
      rm(s); gc(verbose=FALSE)
    }
    inner_rows[[j]] <- tab
    all_inner[[paste(k,j)]] <- tab
  }
  tuning <- select_inner(do.call(rbind,inner_rows),scenarios)
  all_tuning[[k]] <- tuning
  selected <- tuning[tuning$selected, ,drop=FALSE]
  write.csv(tuning,file.path(outdir,"selection_frozen_before_outer.csv"),row.names=FALSE)
  # Only now load the outer test outcomes. All candidates and selection are frozen.
  folder <- file.path(root,"outer_refit")
  key <- checkpoint_key(k,0L,folder,dev,test)
  split <- load_partition(folder,dev,test)
  audit_reproduction(split$pca_summary,split$clinical_scaling,k,split=split)
  for (i in seq_len(nrow(scenarios))) {
    s <- scenarios[i, ,drop=FALSE]
    z <- fit_or_resume(split,s,k,0L,key,file.path(outdir,s$scenario,"seed_0"))
    all_outer[[paste(k,s$scenario)]] <- z
    if (s$candidate==1L) {
      all_audit[[k]] <- verify_reference(z,k)
      write_result(do.call(rbind,all_audit),"reference_reproduction_audit")
      if (!all_audit[[k]]$passed)
        stop("Script 11 replay differs beyond tolerance. Inspect reference_reproduction_audit.csv.")
    }
  }
  # Additional seeds: frozen reference and inner-selected scenario only.
  # If selected is the reference, train each additional seed just once.
  seed_candidates <- unique(c(1L,selected$candidate))
  for (i in seed_candidates) {
    s <- scenarios[scenarios$candidate==i, ,drop=FALSE]
    for (offset in seed_offsets) {
      z <- if (offset==0L) all_outer[[paste(k,s$scenario)]] else
        fit_or_resume(split,s,k,offset,key,
                      file.path(outdir,s$scenario,paste0("seed_",offset)))
      for (run in c(if(i==1L)"reference_seed",if(i==selected$candidate)"selected_seed")) {
        all_seed[[paste(k,run,offset)]] <- cbind(z$metrics,run=run,seed_offset=offset)
      }
    }
  }
  rm(split); gc(verbose=FALSE)
}

# 11. Consolidation, held-out alignment and seed summaries ----------------------
inner <- do.call(rbind,all_inner)
tuning <- do.call(rbind,all_tuning)
selected <- tuning[tuning$selected, ,drop=FALSE]
stopifnot(nrow(inner)==325L, nrow(tuning)==65L,nrow(selected)==5L,
          !anyDuplicated(inner[,c("outer_fold","inner_fold","scenario")]))
outer <- oof <- survival_long <- curves <- history <- list()
for (k in 1:5) {
  scenarios <- fold_design(k)
  for (i in seq_len(nrow(scenarios))) {
    s <- scenarios[i, ,drop=FALSE]
    z <- all_outer[[paste(k,s$scenario)]]
    for (run in c("matched",if(s$scenario==selected$scenario[selected$outer_fold==k])
      "inner_selected")) {
      id <- paste(k,s$scenario,run)
      outer[[id]] <- tag(z$metrics,s,k,run,0L)
      oof[[id]] <- tag(z$predictions,s,k,run,0L)
      survival_long[[id]] <- tag(z$long,s,k,run,0L)
      curves[[id]] <- tag(z$curves,s,k,run,0L)
      if (run=="matched") history[[id]] <- tag(z$history,s,k,run,0L)
    }
  }
}
outer <- do.call(rbind,outer); oof <- do.call(rbind,oof)
survival_long <- do.call(rbind,survival_long); curves <- do.call(rbind,curves)
history <- do.call(rbind,history); seed_results <- do.call(rbind,all_seed)
stopifnot(nrow(outer)==70L,nrow(oof)==14L*529L,
          nrow(survival_long)==14L*529L*length(time_grid),nrow(seed_results)==30L,
          nrow(history)==sum(outer$epochs[outer$run=="matched"]),
          !anyDuplicated(history[,c("outer_fold","scenario","epoch")]),
          all(is.finite(outer$harrell_C)),all(is.finite(outer$IBS_0_to_5yr)))
# Treat inner-selected folds as one adaptive model, not separate fixed scenarios.
group_name <- function(x) ifelse(x$run=="inner_selected","S13_inner_selected",x$scenario)
outer$model <- group_name(outer)
oof$model <- group_name(oof)
survival_long$model <- group_name(survival_long)
curves$model <- group_name(curves)
stopifnot(!anyDuplicated(oof[,c("model","patient_id")]),
          !anyDuplicated(survival_long[,c("model","patient_id","time_days")]),
          all(is.finite(survival_long$IPCW_Brier_contribution)),
          all(is.finite(survival_long$survival_probability)),
          all(survival_long$survival_probability>=0 & survival_long$survival_probability<=1))
for (g in unique(oof$model)) {
  q <- oof[oof$model==g, ]
  r <- full_oof[match(q$patient_id,full_oof$patient_id), ]
  stopifnot(nrow(q)==529L,identical(as.character(q$patient_id),as.character(r$patient_id)),
            all(q$PFI_time_days==r$PFI_time_days),all(q$PFI_event==r$PFI_event),
            all(q$outer_fold==r$outer_fold))
}
stopifnot(all(vapply(split(survival_long,list(survival_long$model,survival_long$patient_id),
                          drop=TRUE),function(z) {
  z <- z[order(z$time_days), ]
  nrow(z)==length(time_grid) && all(z$time_days==time_grid) &&
    all(diff(z$survival_probability)<=1e-12)
},logical(1))))

# 12. Performance summaries and paired contrasts ------------------------------
metrics <- c("harrell_C","ipcw_C_5yr","IBS_0_to_5yr",
             paste0("AUC_",horizon_labels),paste0("Brier_",horizon_labels))
summarize <- function(d, group) {
  do.call(rbind,lapply(split(d,group),function(z) {
    do.call(rbind,lapply(metrics,function(m) {
      x <- z[[m]]; x <- x[is.finite(x)]
      data.frame(model=z$model[1],metric=m,n=length(x),
        mean=if(length(x))mean(x)else NA_real_,
        SD=if(length(x)>1L)sd(x)else NA_real_)
    }))
  }))
}
orig <- full_outer; orig$model <- "11_original_transformer"
clinical <- clinical_outer; clinical$model <- "10A_clinical_ridge_cox"
outer_all <- bind_union(bind_union(orig,clinical),outer)
summary_tbl <- summarize(outer_all,outer_all$model)
paired <- do.call(rbind,lapply(split(outer,outer$model),function(z) {
  do.call(rbind,lapply(list("11_original_transformer"=orig,
                            "10A_clinical_ridge_cox"=clinical),function(b) {
    b <- b[match(z$outer_fold,b$outer_fold), ]
    do.call(rbind,lapply(metrics,function(m) {
      delta <- z[[m]]-b[[m]]
      data.frame(model=z$model,scenario=z$scenario,outer_fold=z$outer_fold,
        baseline=b$model,metric=m,model_value=z[[m]],baseline_value=b[[m]],
        improvement=if(grepl("IBS|Brier",m))-delta else delta)
    }))
  }))
}))
pair_summary <- do.call(rbind,lapply(split(paired,list(paired$model,paired$baseline,
  paired$metric),drop=TRUE),function(z){
  x <- z$improvement; x <- x[is.finite(x)]
  data.frame(model=z$model[1],baseline=z$baseline[1],metric=z$metric[1],
    mean_improvement=if(length(x))mean(x)else NA_real_,
    SD=if(length(x)>1L)sd(x)else NA_real_,valid_folds=length(x),
    better_folds=sum(x>1e-10),worse_folds=sum(x< -1e-10),ties=sum(abs(x)<=1e-10))
}))
seed_summary <- do.call(rbind,lapply(split(seed_results,list(seed_results$run,
  seed_results$outer_fold),drop=TRUE),function(z) {
  stopifnot(nrow(z)==3L,setequal(z$seed_offset,seed_offsets))
  data.frame(run=z$run[1],outer_fold=z$outer_fold[1],scenario=z$scenario[1],
    mean_C=mean(z$harrell_C),SD_C=sd(z$harrell_C),range_C=diff(range(z$harrell_C)),
    mean_IBS=mean(z$IBS_0_to_5yr),SD_IBS=sd(z$IBS_0_to_5yr),
    range_IBS=diff(range(z$IBS_0_to_5yr)))
}))
# Patient-weighted cross-fitted Brier curves (no pooled fold-relative risks).
pooled <- do.call(rbind,lapply(split(survival_long,survival_long$model),function(z) {
  do.call(rbind,lapply(time_grid,function(t) {
    q <- z[z$time_days==t, ]
    stopifnot(nrow(q)==529L)
    data.frame(model=q$model[1],time_days=t,n_patients=nrow(q),
               cross_fitted_Brier=mean(q$IPCW_Brier_contribution))
  }))
}))
pooled_IBS <- do.call(rbind,lapply(split(pooled,pooled$model),function(z) {
  z <- z[order(z$time_days), ]
  data.frame(model=z$model[1],n_patients=529L,
    cross_fitted_IBS_0_to_5yr=integrate_Brier(z$time_days,z$cross_fitted_Brier))
}))
patient_Brier <- do.call(rbind,lapply(split(survival_long,
  list(survival_long$model,survival_long$patient_id),drop=TRUE),function(z) {
  z <- z[order(z$time_days), ]
  data.frame(model=z$model[1],patient_id=z$patient_id[1],outer_fold=z$outer_fold[1],
    integrated_IPCW_Brier=integrate_Brier(z$time_days,z$IPCW_Brier_contribution))
}))
orig_ib <- vapply(split(full_long,full_long$patient_id),function(z) {
  z<-z[order(z$time_days), ]
  integrate_Brier(z$time_days,z$IPCW_Brier_contribution)
},numeric(1))
patient_Brier$original_integrated_Brier <- unname(orig_ib[patient_Brier$patient_id])
patient_Brier$improvement <- patient_Brier$original_integrated_Brier-
  patient_Brier$integrated_IPCW_Brier
stopifnot(all(is.finite(patient_Brier$improvement)))
for(i in seq_len(nrow(pooled_IBS))) {
  x<-pooled_IBS[i, ]
  stopifnot(abs(mean(patient_Brier$integrated_IPCW_Brier[patient_Brier$model==x$model])-
                  x$cross_fitted_IBS_0_to_5yr)<1e-10)
}

# 13. Save all research outputs ------------------------------------------------
write_result(inner,"inner_results")
write_result(tuning,"inner_tuning_summary")
write_result(selected,"selected_configurations")
write_result(outer_all,"outer_performance")
write_result(summary_tbl,"performance_summary")
write_result(paired,"paired_fold_comparison")
write_result(pair_summary,"paired_comparison_summary")
write_result(seed_results,"seed_robustness_outer")
write_result(seed_summary,"seed_robustness_summary")
write_result(oof,"out_of_fold_predictions")
write_result(survival_long,"out_of_fold_survival_curves")
write_result(curves,"outer_time_dependent_metrics")
write_result(history,"outer_training_history")
write_result(pooled,"cross_fitted_Brier_curve")
write_result(pooled_IBS,"cross_fitted_IBS")
write_result(patient_Brier,"patient_paired_integrated_Brier")
write_result(do.call(rbind,all_audit),"reference_reproduction_audit")
saveRDS(list(specification=specification,selection=selected,performance=summary_tbl,
             paired=pair_summary,seeds=seed_summary,IBS=pooled_IBS),
        file.path(model_dir,"sensitivity_results.rds"))
capture.output(sessionInfo(),file=file.path(results_dir,"sessionInfo_transformer_sensitivity.txt"))

# 14. Figures -----------------------------------------------------------------
display_ids <- c("10A_clinical_ridge_cox","11_original_transformer",
                  design$scenario,"S13_inner_selected")
plot_summary <- function(metric,ylab,suffix) {
  z <- summary_tbl[summary_tbl$metric==metric, ]
  z <- z[match(display_ids,z$model), ]
  stopifnot(all(is.finite(z$mean)))
  pdf(file.path(results_dir,paste0(prefix,suffix,".pdf")),width=12,height=8)
  par(mar=c(5,15,3,2))
  colors <- c("grey45","#2563EB",rep("#0F766E",13),"#B45309")
  barplot(rev(z$mean),names.arg=rev(z$model),horiz=TRUE,las=1,
          col=rev(colors),border=NA,cex.names=0.68,xlab=ylab,
          xlim=c(0,if(metric=="harrell_C")1 else max(z$mean)*1.2),
          main=paste("Exploratory architectural sensitivity:",metric))
  abline(v=z$mean[z$model=="11_original_transformer"],lty=2)
  dev.off()
}
plot_summary("harrell_C","Mean Harrell C","Harrell_C_comparison")
plot_summary("IBS_0_to_5yr","Mean integrated Brier score","IBS_comparison")
pdf(file.path(results_dir,paste0(prefix,"residual_strength.pdf")),width=12,height=8)
v <- tapply(outer$residual_to_unscaled_anchor_SD,outer$model,mean)
v <- v[c(design$scenario,"S13_inner_selected")]
par(mar=c(5,15,3,2))
barplot(rev(v),names.arg=rev(names(v)),horiz=TRUE,las=1,cex.names=0.68,
  col="#0F766E",xlab="Mean SD(neural correction) / SD(original clinical anchor)",
  main="Relative neural correction strength")
dev.off()
pdf(file.path(results_dir,paste0(prefix,"seed_robustness.pdf")),width=10,height=6)
for (m in c("harrell_C","IBS_0_to_5yr")) {
  par(mar=c(5,5,3,1))
  plot(NA,xlim=c(0.5,5.5),ylim=range(seed_results[[m]]),
       xlab="Outer fold",ylab=m,main=paste("Three-seed robustness:",m),xaxt="n")
  axis(1,1:5)
  for(i in seq_len(nrow(seed_results))) {
    z <- seed_results[i, ]
    points(z$outer_fold+if(z$run=="reference_seed")-0.12 else 0.12,
      z[[m]],pch=19,col=if(z$run=="reference_seed")"#2563EB"else"#B45309")
  }
  legend("topright",c("Reference","Inner-selected"),col=c("#2563EB","#B45309"),
         pch=19,bty="n")
}
dev.off()
cat("\n================ SCRIPT 13 COMPLETE ================\n")
cat("Inner scenario evaluations:",nrow(inner),"\n")
cat("Matched outer scenarios:",sum(outer$run=="matched"),"\n")
cat("Selected configurations:",nrow(selected),"\n")
print(summary_tbl[summary_tbl$metric %in% c("harrell_C","ipcw_C_5yr","IBS_0_to_5yr"), ],
      row.names=FALSE)
print(selected[,c("outer_fold","scenario","lambda","alpha","epochs","weight_decay","mean_IBS")],
      row.names=FALSE)
cat("\nResults:",results_dir,"\nModels:",model_dir,"\n")
# END SCRIPT 13: exploratory sensitivity rather than independent confirmation.
