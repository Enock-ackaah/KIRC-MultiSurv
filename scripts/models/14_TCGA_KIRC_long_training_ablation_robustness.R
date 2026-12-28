# ==============================================================================
# SCRIPT 14: LONG-TRAINING ARCHITECTURAL ABLATION AND ROBUSTNESS
# TCGA-KIRC | 529 patients | 159 PFI events | frozen five outer folds
# Exploratory follow-up to Script 13 S12, NOT a new confirmatory validation.
# All configurations: 200 epochs, lambda=0.001, alpha=0, 3 seeds.
# ==============================================================================

# 1. Configuration and packages ------------------------------------------------
options(stringsAsFactors = FALSE)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
setwd(project_root)
results_dir <- file.path(project_root,"results")
modeling_dir <- file.path(project_root,"data","multimodal_modeling")
model_dir <- file.path(project_root,"data","models","transformer_long_training_ablation")
dir.create(results_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(model_dir,recursive=TRUE,showWarnings=FALSE)
for (pkg in c("survival","torch")) {
  if (!requireNamespace(pkg,quietly=TRUE))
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
prefix <- "TCGA_KIRC_transformer_long_ablation_"
write_result <- function(x,suffix) {
  write.csv(x,file.path(results_dir,paste0(prefix,suffix,".csv")),
            row.names=FALSE,na="")
}

# 2. Locked preprocessing and survival evaluation constants -------------------
n_genes <- 2000L
n_pcs <- 50L
pc_group_size <- 10L
n_genomic_tokens <- n_pcs %/% pc_group_size
n_heads <- 2L
clinical_features <- c("age_z","gender_Male","stage_II","stage_III","stage_IV",
                       "grade_G2","grade_G3","grade_G4")
n_clinical <- length(clinical_features)
anchor_theta <- 1
dropout <- 0.30
learning_rate <- 0.001
epochs <- 200L
lambda <- 0.001
alpha <- 0
tau <- 1825
time_grid <- (0:60)*365/12
horizons <- c(365,1095,1825)
horizon_labels <- c("1yr","3yr","5yr")
min_G <- 0.05
tie_tol <- 1e-8
seed_offsets <- c(0L,100000L,200000L)

# 3. Import only verified definitions; NEVER rerun Script 12 --------------------
script12_path <- Sys.getenv("TCGA_KIRC_SCRIPT12", unset = file.path(project_root, "scripts", "models", "12_TCGA_KIRC_transformer_ablation_studies.R"))
if (!file.exists(script12_path)) stop("Set TCGA_KIRC_SCRIPT12 to the included Script 12 file.")
helpers <- c("load_split","fit_clinical_anchor","load_partition",
  "step_value","make_censor_KM","get_G","pair_score","harrell",
  "ipcw_concordance","evaluate_time","integrate_Brier",
  "transformer_block","tokenwise_block","ablation_net","as_tensors",
  "parameter_count","efron_design","cox_loss","test_efron_loss",
  "seed_for","network_residual","predict_from_scores","score_partition",
  "audit_reproduction","atomic_rds","valid_checkpoint","input_hash","bind_union")
imported <- character()
for (expr in parse(script12_path,keep.source=FALSE)) {
  if (!is.call(expr) || length(expr)!=3L ||
      !identical(expr[[1L]],as.name("<-")) || !is.symbol(expr[[2L]])) next
  nm <- as.character(expr[[2L]])
  if (!nm %in% helpers) next
  rhs <- expr[[3L]]
  stopifnot(is.call(rhs),as.character(rhs[[1L]]) %in% c("function","nn_module"),
            !nm %in% imported)
  eval(expr,envir=.GlobalEnv)
  imported <- c(imported,nm)
}
stopifnot(setequal(imported,helpers))
test_efron_loss()

# 4. Load frozen cohort, partitions and Script 13 reference --------------------
cohort_path <- file.path(results_dir,"TCGA_KIRC_legacy_procurement_audit_529.csv")
partition_path <- file.path(project_root,"data","experimental_design",
                            "TCGA_KIRC_nested_cv_partitions.rds")
cohort <- read.csv(cohort_path)
cohort$patient_id <- as.character(cohort$patient_id)
cohort$PFI_time_days <- as.numeric(cohort$PFI_time_days)
cohort$PFI_event <- as.integer(cohort$PFI_event)
stopifnot(nrow(cohort)==529L,!anyDuplicated(cohort$patient_id),
  !anyNA(cohort[,c("patient_id","PFI_time_days","PFI_event")]),
  all(is.finite(cohort$PFI_time_days)),all(cohort$PFI_time_days>0),
  all(cohort$PFI_event %in% 0:1),sum(cohort$PFI_event)==159L)
partitions <- readRDS(partition_path)
stopifnot(length(partitions)==5L)
test_all <- unlist(lapply(partitions,function(x)as.character(x$test_ids)),
                   use.names=FALSE)
stopifnot(length(test_all)==529L,!anyDuplicated(test_all),
          setequal(test_all,cohort$patient_id))

ref13 <- function(s) read.csv(file.path(results_dir,
  paste0("TCGA_KIRC_transformer_sensitivity_",s,".csv")),check.names=FALSE)
ref11 <- function(s) read.csv(file.path(results_dir,
  paste0("TCGA_KIRC_multimodal_transformer_cox_",s,".csv")),check.names=FALSE)
s12_outer_all <- ref13("outer_performance")
s12_oof_all <- ref13("out_of_fold_predictions")
s12_long_all <- ref13("out_of_fold_survival_curves")
s12_design_all <- ref13("design")
s12_outer <- s12_outer_all[s12_outer_all$model=="S12_joint_no_anchor_long" &
                          s12_outer_all$run=="matched", ]
s12_oof <- s12_oof_all[s12_oof_all$model=="S12_joint_no_anchor_long" &
                      s12_oof_all$run=="matched", ]
s12_long <- s12_long_all[s12_long_all$model=="S12_joint_no_anchor_long" &
                        s12_long_all$run=="matched", ]
s12_design <- s12_design_all[s12_design_all$scenario=="S12_joint_no_anchor_long", ]
rm(s12_outer_all,s12_oof_all,s12_long_all,s12_design_all)
full_outer <- ref11("outer_performance")
full_choices <- ref11("selected_hyperparameters")
ref_outer_pc <- ref11("outer_PCA_audit")
ref_outer_scale <- ref11("outer_clinical_scaling")
ref_anchor_coef <- ref11("outer_anchor_coefficients")
clinical_outer <- read.csv(file.path(results_dir,
  "TCGA_KIRC_clinical_ridge_cox_outer_performance.csv"))
clinical_oof <- read.csv(file.path(results_dir,
  "TCGA_KIRC_clinical_ridge_cox_out_of_fold_predictions.csv"))
stopifnot(nrow(s12_outer)==5L,setequal(s12_outer$outer_fold,1:5),
  nrow(s12_design)==5L,setequal(s12_design$outer_fold,1:5),
  all(s12_design$epochs==epochs),all(s12_design$lambda==lambda),
  all(s12_design$alpha==alpha),all(s12_design$head_sd==0),
  all(s12_outer$seed_offset==0L),all(s12_outer$epochs==epochs),
  all(s12_outer$alpha==0),all(s12_outer$lambda==lambda),
  nrow(s12_oof)==529L,nrow(s12_long)==529L*length(time_grid),
  !anyDuplicated(s12_oof$patient_id),
  nrow(clinical_oof)==529L,!anyDuplicated(clinical_oof$patient_id),
  nrow(full_outer)==5L,setequal(full_outer$outer_fold,1:5),
  nrow(clinical_outer)==5L,setequal(clinical_outer$outer_fold,1:5))
for (d in list(s12_oof,clinical_oof)) {
  z <- d[match(cohort$patient_id,d$patient_id), ]
  stopifnot(identical(as.character(z$patient_id),cohort$patient_id),
    all(z$PFI_time_days==cohort$PFI_time_days),all(z$PFI_event==cohort$PFI_event))
  for(k in 1:5) stopifnot(setequal(z$patient_id[z$outer_fold==k],
                                  partitions[[k]]$test_ids))
}
snap_time <- function(x) {
  j <- vapply(x,function(t)which.min(abs(time_grid-t)),integer(1))
  stopifnot(all(abs(time_grid[j]-x)<1e-7))
  time_grid[j]
}
s12_long$time_days <- snap_time(s12_long$time_days)
stopifnot(!anyDuplicated(s12_long[,c("patient_id","time_days")]),
  all(table(s12_long$patient_id)==length(time_grid)),
  all(is.finite(s12_long$IPCW_Brier_contribution)))

# 5. Matched architecture definitions and locked fold-specific settings --------
variants <- data.frame(
  variant=c("14A_full_S12","14B_no_attention","14C_clinical_only","14D_genomic_only"),
  attention=c(TRUE,FALSE,TRUE,TRUE),
  clinical_tokens=c(TRUE,TRUE,TRUE,FALSE),
  genomic_tokens=c(TRUE,TRUE,FALSE,TRUE),
  anchor=FALSE,stringsAsFactors=FALSE)
full_id <- variants$variant[1]
fold_settings <- function(k) {
  a <- s12_design[s12_design$outer_fold==k, ]
  b <- full_choices[full_choices$outer_fold==k, ]
  r <- s12_outer[s12_outer$outer_fold==k, ]
  stopifnot(nrow(a)==1L,nrow(b)==1L,nrow(r)==1L,
    a$width==b$width,a$weight_decay==b$weight_decay,a$path_id==b$path_id,
    a$width==r$width,a$weight_decay==r$weight_decay,a$path_id==r$path_id,
    r$seed==seed_for(k,0L,a$path_id),a$width %in% c(8,16))
  data.frame(outer_fold=k,width=a$width,weight_decay=a$weight_decay,
    path_id=a$path_id,epochs=epochs,lambda=lambda,alpha=alpha,head_sd=0)
}
design <- do.call(rbind,lapply(1:5,function(k) {
  s <- fold_settings(k)
  do.call(rbind,lapply(seed_offsets,function(offset) {
    cbind(variants,s[rep(1,nrow(variants)), ],seed_offset=offset,
          seed=seed_for(k,0L,s$path_id)+offset)
  }))
}))
stopifnot(nrow(design)==60L,!anyDuplicated(design[,c("variant","outer_fold","seed_offset")]))
write_result(design,"design")

# Files defining the reference and frozen data are hashed for checkpoint validity.
ref_files <- c(script12_path,cohort_path,partition_path,
  file.path(results_dir,paste0("TCGA_KIRC_transformer_sensitivity_",
    c("design","outer_performance","out_of_fold_predictions","out_of_fold_survival_curves"),".csv")),
  file.path(results_dir,paste0("TCGA_KIRC_multimodal_transformer_cox_",
    c("outer_performance","selected_hyperparameters","outer_PCA_audit",
      "outer_clinical_scaling","outer_anchor_coefficients"),".csv")),
  file.path(results_dir,c("TCGA_KIRC_clinical_ridge_cox_outer_performance.csv",
                        "TCGA_KIRC_clinical_ridge_cox_out_of_fold_predictions.csv")))
hashes <- unname(tools::md5sum(ref_files))
stopifnot(!anyNA(hashes))
specification <- list(version="14-1",design=design,file_hashes=hashes,
  torch=as.character(packageVersion("torch")),survival=as.character(packageVersion("survival")),
  R=R.version.string,threads=2L,dropout=dropout,learning_rate=learning_rate,
  time_grid=time_grid,min_G=min_G,tie_tol=tie_tol,
  analysis="Post-hoc fixed S12 ablation, same five outer folds; no new tuning or confirmatory claim",
  seed_analysis="Three fixed seeds; mean within each fold before across-fold summary; no seed selection",
  interpretation="No anchor; clinical-only and genomic-only are not parameter-matched to full; no attention is parameter-matched",
  estimand="Retrospective diagnosis-based PFI; predictor availability at prediction time unverified")
saveRDS(specification,file.path(model_dir,"specification.rds"))

# 6. Architecture self-tests --------------------------------------------------
tests <- list()
for (w in c(8L,16L)) {
  counts <- numeric(nrow(variants))
  for (i in seq_len(nrow(variants))) {
    c0 <- variants[i, ,drop=FALSE]
    torch_manual_seed(99L)
    net <- ablation_net(w,dropout,c0)
    net$eval()
    xc <- torch_randn(c(3L,n_clinical))
    xg <- torch_randn(c(3L,n_pcs))
    y <- net(xc,xg)
    stopifnot(all(as.numeric(as_array(y))==0))
    opt <- optim_adam(net$parameters,lr=0.01)
    opt$zero_grad()
    loss <- (y-torch_tensor(c(1,-1,0.5),dtype=torch_float()))$pow(2)$mean()
    loss$backward(); opt$step()
    with_no_grad({
      z <- as.numeric(as_array(net(xc,xg)))
      one <- as.numeric(as_array(net(torch_narrow(xc,1,1,1),
                                     torch_narrow(xg,1,1,1))))
      stopifnot(all(is.finite(z)),abs(z[1]-one)<1e-5)
      if(!c0$clinical_tokens)
        stopifnot(max(abs(z-as.numeric(as_array(net(xc+100,xg)))))<1e-6)
      if(!c0$genomic_tokens)
        stopifnot(max(abs(z-as.numeric(as_array(net(xc,xg+100)))))<1e-6)
      if(!c0$attention) {
        token <- torch_randn(c(3L,13L,w))
        a <- net$encoder(token)
        b <- net$encoder(torch_narrow(token,2,1,1))
        stopifnot(max(abs(as.numeric(as_array(torch_narrow(a,2,1,1)))-
                          as.numeric(as_array(b))))<1e-5)
      }
    })
    counts[i] <- parameter_count(net)
    tests[[length(tests)+1L]] <- data.frame(variant=c0$variant,width=w,
      neural_parameters=counts[i],forward_backward="passed",
      inactive_modalities="passed",patient_independence="passed",
      token_isolation=if(c0$attention)"not_applicable"else"passed")
  }
  stopifnot(counts[1]==counts[2])
}
write_result(do.call(rbind,tests),"architecture_self_tests")
cat("Architecture and Efron loss self-tests passed.\n")

# 7. Fixed 200-epoch training: exactly S12 objective, no clinical anchor -------
train_model <- function(tr,settings) {
  set.seed(settings$seed)
  torch_manual_seed(settings$seed)
  model <- ablation_net(as.integer(settings$width),dropout,settings)
  opt <- optim_adam(model$parameters,lr=learning_rate,weight_decay=settings$weight_decay)
  x <- as_tensors(tr$X)
  # Explicit zero offset matches Script 13 S12; anchor is never a predictor.
  zero <- torch_tensor(0*tr$anchor,dtype=torch_float())
  ef <- efron_design(tr$y)
  history <- data.frame(epoch=seq_len(epochs),train_cox_loss=NA_real_,
                        train_objective=NA_real_,train_residual_RMS=NA_real_)
  for(epoch in seq_len(epochs)) {
    model$train(); opt$zero_grad()
    delta <- model(x$clinical,x$genomic)
    loss <- cox_loss(zero+delta,ef)
    penalty <- delta$pow(2)$mean()
    objective <- loss+lambda*penalty
    history$train_cox_loss[epoch] <- loss$item()
    history$train_objective[epoch] <- objective$item()
    history$train_residual_RMS[epoch] <- sqrt(penalty$item())
    stopifnot(all(is.finite(unlist(history[epoch, ]))))
    objective$backward(); opt$step()
  }
  list(model=model,history=history)
}
predict_model <- function(model,sp) {
  dtr <- network_residual(model,sp$tr$X)
  dev <- network_residual(model,sp$ev$X)
  p <- predict_from_scores(sp$tr,sp$ev,0*sp$tr$anchor+dtr,0*sp$ev$anchor+dev)
  p$delta <- dev
  p
}
tag <- function(x,s) {
  x$variant <- s$variant
  x$outer_fold <- s$outer_fold
  x$seed_offset <- s$seed_offset
  x$seed <- s$seed
  x
}

# 8. Held-out evaluation and fitted model storage -------------------------------
fit_outer <- function(sp,s,folder) {
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  fit <- train_model(sp$tr,s)
  p <- predict_model(fit$model,sp)
  z <- score_partition(sp,p)
  tr <- sp$tr$y; ev <- sp$ev$y
  ix <- match(horizons,time_grid)
  stopifnot(!anyNA(ix),is.finite(z$IBS),is.finite(z$harrell$harrell_C))
  metrics <- cbind(s,data.frame(parameters=parameter_count(fit$model),
    n_train=nrow(tr),n_eval=nrow(ev),train_events=sum(tr$PFI_event),
    eval_events=sum(ev$PFI_event),harrell_C=z$harrell$harrell_C,
    comparable_pairs=z$harrell$comparable_pairs,
    ipcw_C_5yr=ipcw_concordance(tr,ev,p$lp,z$censor_fit),
    IBS_0_to_5yr=z$IBS,null_IBS_0_to_5yr=z$null_IBS,
    neural_SD=sd(p$delta),original_anchor_SD=sd(sp$ev$anchor),
    neural_to_anchor_SD=sd(p$delta)/sd(sp$ev$anchor),
    final_train_cox_loss=tail(fit$history$train_cox_loss,1)))
  oof <- ev
  oof$linear_predictor <- p$lp
  oof$relative_risk <- p$risk
  oof$clinical_anchor_log_risk <- 0
  oof$transformer_correction <- p$delta
  for(j in seq_along(ix)) {
    nm <- horizon_labels[j]
    metrics[[paste0("AUC_",nm)]] <- z$curves$AUC[ix[j]]
    metrics[[paste0("Brier_",nm)]] <- z$curves$Brier[ix[j]]
    oof[[paste0("survival_",nm)]] <- p$survival[,ix[j]]
    oof[[paste0("risk_",nm)]] <- 1-p$survival[,ix[j]]
  }
  long <- data.frame(patient_id=rep(ev$patient_id,times=length(time_grid)),
    time_days=rep(time_grid,each=nrow(ev)),survival_probability=as.vector(p$survival),
    IPCW_Brier_contribution=unlist(lapply(z$tm,function(x)x$contribution)))
  torch_save(fit$model$state_dict(),file.path(folder,"model_state.pt"))
  saveRDS(list(specification=specification,settings=s,
    genes=rownames(sp$pca_rotation),pca_rotation=sp$pca_rotation,
    pca_summary=sp$pca_summary,clinical_scaling=sp$clinical_scaling,
    training_ids=tr$patient_id,anchor_used=FALSE,log_risk_center=p$center,
    baseline=data.frame(time=p$event_times,hazard=p$cumulative_hazard),
    censor_fit=z$censor_fit),file.path(folder,"model_metadata.rds"))
  list(metrics=metrics,predictions=tag(oof,s),long=tag(long,s),
       curves=tag(z$curves,s),history=tag(fit$history,s))
}
verify_S12 <- function(z,k) {
  p <- z$predictions
  q <- s12_oof[match(p$patient_id,s12_oof$patient_id), ]
  r <- s12_outer[s12_outer$outer_fold==k, ]
  stopifnot(identical(as.character(p$patient_id),as.character(q$patient_id)))
  old <- s12_long[s12_long$outer_fold==k, ]
  new <- z$long
  match_keys <- function(d) paste(d$patient_id,match(d$time_days,time_grid),sep="|")
  old <- old[match(match_keys(new),match_keys(old)), ]
  stopifnot(identical(match_keys(new),match_keys(old)))
  a <- data.frame(outer_fold=k,
    max_LP_difference=max(abs(p$linear_predictor-q$linear_predictor)),
    max_neural_difference=max(abs(p$transformer_correction-q$transformer_correction)),
    max_survival_difference=max(abs(new$survival_probability-old$survival_probability)),
    max_Brier_contribution_difference=max(abs(new$IPCW_Brier_contribution-old$IPCW_Brier_contribution)),
    C_difference=z$metrics$harrell_C-r$harrell_C,
    IBS_difference=z$metrics$IBS_0_to_5yr-r$IBS_0_to_5yr,
    parameters_match=z$metrics$parameters==r$parameters)
  a$passed <- with(a,max_LP_difference<5e-5 & max_neural_difference<5e-5 &
    max_survival_difference<5e-5 & max_Brier_contribution_difference<1e-4 &
    abs(C_difference)<1e-4 & abs(IBS_difference)<1e-6 & parameters_match)
  a
}

# 9. Execute only frozen outer fits; no new hyperparameter selection -----------
all_results <- all_audit <- list()
for(k in 1:5) {
  f <- partitions[[k]]
  train <- as.character(f$development_ids)
  test <- as.character(f$test_ids)
  stopifnot(!anyDuplicated(train),!anyDuplicated(test),
    !length(intersect(train,test)),setequal(c(train,test),cohort$patient_id))
  input <- file.path(modeling_dir,paste0("outer_fold_",k),"outer_refit")
  sp <- load_partition(input,train,test)
  audit_reproduction(sp$pca_summary,sp$clinical_scaling,k,split=sp)
  key <- list(specification=specification,input_hashes=input_hash(input),
    train_ids=train,test_ids=test)
  cat("\n========== OUTER FOLD",k,"==========\n")
  for(offset in seed_offsets) {
    for(v in variants$variant) {
      s <- design[design$outer_fold==k & design$variant==v &
                  design$seed_offset==offset, ,drop=FALSE]
      stopifnot(nrow(s)==1L)
      folder <- file.path(model_dir,paste0("outer_fold_",k),v,paste0("seed_",offset))
      dir.create(folder,recursive=TRUE,showWarnings=FALSE)
      cp <- file.path(folder,"checkpoint.rds")
      ckey <- list(key=key,settings=s)
      old <- valid_checkpoint(cp,ckey)
      if(!is.null(old) && file.exists(file.path(folder,"model_state.pt")) &&
         file.exists(file.path(folder,"model_metadata.rds")) &&
         identical(as.character(old$result$predictions$patient_id),test)) {
        z <- old$result
        cat("Verified checkpoint:",v,k,offset,"\n")
      } else {
        z <- fit_outer(sp,s,folder)
        atomic_rds(list(key=ckey,result=z),cp)
      }
      if(v==full_id && offset==0L) {
        all_audit[[k]] <- verify_S12(z,k)
        write_result(do.call(rbind,all_audit),"S12_reproduction_audit")
        if(!all_audit[[k]]$passed)
          stop("S12 replay differs. Inspect S12_reproduction_audit.csv before continuation.")
      }
      all_results[[paste(k,v,offset)]] <- z
      cat(v,"| Fold",k,"| Seed",offset,"| C",round(z$metrics$harrell_C,4),
          "| IBS",round(z$metrics$IBS_0_to_5yr,4),"\n")
      gc(verbose=FALSE)
    }
  }
  rm(sp); gc(verbose=FALSE)
}

# 10. Consolidation and comprehensive prediction audit -------------------------
collect <- function(f) do.call(rbind,lapply(all_results,function(x)x[[f]]))
outer <- collect("metrics")
oof <- collect("predictions")
long <- collect("long")
curves <- collect("curves")
history <- collect("history")
stopifnot(nrow(outer)==60L,nrow(oof)==12L*529L,
  nrow(long)==12L*529L*length(time_grid),nrow(curves)==60L*length(time_grid),
  nrow(history)==60L*epochs,
  !anyDuplicated(outer[,c("variant","outer_fold","seed_offset")]),
  !anyDuplicated(oof[,c("variant","seed_offset","patient_id")]),
  !anyDuplicated(long[,c("variant","seed_offset","patient_id","time_days")]),
  !anyDuplicated(history[,c("variant","outer_fold","seed_offset","epoch")]),
  all(is.finite(outer$IBS_0_to_5yr)),all(is.finite(outer$harrell_C)),
  all(is.finite(long$survival_probability)),all(is.finite(long$IPCW_Brier_contribution)),
  all(long$survival_probability>=0 & long$survival_probability<=1),
  all(oof$clinical_anchor_log_risk==0))
for(v in variants$variant) for(offset in seed_offsets) {
  q <- oof[oof$variant==v & oof$seed_offset==offset, ]
  r <- s12_oof[match(q$patient_id,s12_oof$patient_id), ]
  stopifnot(nrow(q)==529L,identical(as.character(q$patient_id),as.character(r$patient_id)),
    all(q$PFI_time_days==r$PFI_time_days),all(q$PFI_event==r$PFI_event),
    all(q$outer_fold==r$outer_fold))
}
stopifnot(all(vapply(split(long,list(long$variant,long$seed_offset,long$patient_id),
  drop=TRUE),function(z) {
    z <- z[order(z$time_days), ]
    nrow(z)==length(time_grid) && all(z$time_days==time_grid) &&
      all(diff(z$survival_probability)<=1e-12)
  },logical(1))))
p0 <- outer[outer$variant==full_id, ]
p1 <- outer[outer$variant=="14B_no_attention", ]
p1 <- p1[match(paste(p0$outer_fold,p0$seed_offset),
               paste(p1$outer_fold,p1$seed_offset)), ]
stopifnot(all(p0$parameters==p1$parameters))

# 11. Fold/seed summaries: five folds are NOT 15 independent test samples -------
metrics <- c("harrell_C","ipcw_C_5yr","IBS_0_to_5yr",
             paste0("AUC_",horizon_labels),paste0("Brier_",horizon_labels))
finite_mean <- function(x) if(all(is.finite(x)))mean(x)else NA_real_
seed_fold <- do.call(rbind,lapply(split(outer,
  list(outer$variant,outer$outer_fold),drop=TRUE),function(z) {
  stopifnot(nrow(z)==3L,setequal(z$seed_offset,seed_offsets))
  do.call(rbind,lapply(metrics,function(m) {
    x <- z[[m]]
    data.frame(variant=z$variant[1],outer_fold=z$outer_fold[1],metric=m,
      seed0=x[z$seed_offset==0L],seed_mean=finite_mean(x),
      seed_SD=if(all(is.finite(x)))sd(x)else NA_real_,
      seed_range=if(all(is.finite(x)))diff(range(x))else NA_real_)
  }))
}))
summary_tbl <- do.call(rbind,lapply(split(seed_fold,
  list(seed_fold$variant,seed_fold$metric),drop=TRUE),function(z) {
  stopifnot(nrow(z)==5L)
  do.call(rbind,lapply(c("seed0","seed_mean"),function(a) {
    x <- z[[a]]; n <- sum(is.finite(x)); x <- x[is.finite(x)]
    data.frame(model=z$variant[1],analysis=a,metric=z$metric[1],valid_folds=n,
      mean=if(n)mean(x)else NA_real_,SD=if(n>1L)sd(x)else NA_real_,
      minimum=if(n)min(x)else NA_real_,maximum=if(n)max(x)else NA_real_)
  }))
}))
base_summary <- do.call(rbind,lapply(
  list("10A_clinical_ridge_cox"=clinical_outer,"11_original_transformer"=full_outer),
  function(z) {
    nm <- if(all(z$model=="clinical_ridge_cox"))"10A_clinical_ridge_cox"else"11_original_transformer"
    do.call(rbind,lapply(metrics,function(m) {
      x<-z[[m]];x<-x[is.finite(x)];n<-length(x)
      data.frame(model=nm,analysis="reference",metric=m,valid_folds=n,
        mean=if(n)mean(x)else NA_real_,SD=if(n>1L)sd(x)else NA_real_,
        minimum=if(n)min(x)else NA_real_,maximum=if(n)max(x)else NA_real_)
    }))
  }))
summary_tbl <- rbind(summary_tbl,base_summary)

# 12. Pair models within the same outer fold and same seed ---------------------
base_for <- list("10A_clinical_ridge_cox"=clinical_outer,
                 "11_original_transformer"=full_outer)
pair_rows <- list()
for(v in variants$variant) {
  z <- outer[outer$variant==v, ]
  for(b in c(full_id,names(base_for))) {
    if(v==b) next
    if(b==full_id) {
      r <- outer[outer$variant==full_id, ]
      r <- r[match(paste(z$outer_fold,z$seed_offset),
                   paste(r$outer_fold,r$seed_offset)), ]
    } else {
      r <- base_for[[b]][match(z$outer_fold,base_for[[b]]$outer_fold), ]
    }
    stopifnot(all(z$outer_fold==r$outer_fold))
    pair_rows[[paste(v,b)]] <- do.call(rbind,lapply(metrics,function(m) {
      delta <- z[[m]]-r[[m]]
      data.frame(variant=v,baseline=b,outer_fold=z$outer_fold,seed_offset=z$seed_offset,
        metric=m,value=z[[m]],baseline_value=r[[m]],
        improvement=if(grepl("IBS|Brier",m))-delta else delta)
    }))
  }
}
paired <- do.call(rbind,pair_rows)
# Positive improvement means the named ablation beats its baseline.
paired_fold <- do.call(rbind,lapply(split(paired,
  list(paired$variant,paired$baseline,paired$outer_fold,paired$metric),drop=TRUE),
  function(z) {
    stopifnot(nrow(z)==3L)
    data.frame(variant=z$variant[1],baseline=z$baseline[1],outer_fold=z$outer_fold[1],
      metric=z$metric[1],seed0=z$improvement[z$seed_offset==0L],
      seed_mean=finite_mean(z$improvement))
  }))
pair_summary <- do.call(rbind,lapply(split(paired_fold,
  list(paired_fold$variant,paired_fold$baseline,paired_fold$metric),drop=TRUE),
  function(z) {
    do.call(rbind,lapply(c("seed0","seed_mean"),function(a) {
      x<-z[[a]];x<-x[is.finite(x)];n<-length(x)
      data.frame(variant=z$variant[1],baseline=z$baseline[1],metric=z$metric[1],
        analysis=a,valid_folds=n,mean_improvement=if(n)mean(x)else NA_real_,
        SD=if(n>1L)sd(x)else NA_real_,better_folds=sum(x>1e-10),
        worse_folds=sum(x< -1e-10),ties=sum(abs(x)<=1e-10))
    }))
  }))

# 13. Cross-fitted Brier curves and individual patient contributions -----------
pooled <- do.call(rbind,lapply(split(long,
  list(long$variant,long$seed_offset),drop=TRUE),function(z) {
  do.call(rbind,lapply(time_grid,function(t) {
    q<-z[z$time_days==t, ];stopifnot(nrow(q)==529L)
    data.frame(variant=q$variant[1],seed_offset=q$seed_offset[1],time_days=t,
      n_patients=nrow(q),cross_fitted_Brier=mean(q$IPCW_Brier_contribution))
  }))
}))
pooled_IBS <- do.call(rbind,lapply(split(pooled,
  list(pooled$variant,pooled$seed_offset),drop=TRUE),function(z) {
  z<-z[order(z$time_days), ]
  data.frame(variant=z$variant[1],seed_offset=z$seed_offset[1],n_patients=529L,
    cross_fitted_IBS=integrate_Brier(z$time_days,z$cross_fitted_Brier))
}))
patient_IBS <- do.call(rbind,lapply(split(long,
  list(long$variant,long$seed_offset,long$patient_id),drop=TRUE),function(z) {
  z<-z[order(z$time_days), ]
  data.frame(variant=z$variant[1],seed_offset=z$seed_offset[1],patient_id=z$patient_id[1],
    outer_fold=z$outer_fold[1],integrated_IPCW_Brier=integrate_Brier(z$time_days,z$IPCW_Brier_contribution))
}))
ref <- patient_IBS[patient_IBS$variant==full_id, ]
patient_IBS$full_IBS <- ref$integrated_IPCW_Brier[
  match(paste(patient_IBS$patient_id,patient_IBS$seed_offset),
        paste(ref$patient_id,ref$seed_offset))]
patient_IBS$improvement <- patient_IBS$full_IBS-patient_IBS$integrated_IPCW_Brier
stopifnot(all(is.finite(patient_IBS$improvement)))
for(i in seq_len(nrow(pooled_IBS))) {
  q<-pooled_IBS[i, ]
  z<-patient_IBS[patient_IBS$variant==q$variant & patient_IBS$seed_offset==q$seed_offset, ]
  stopifnot(nrow(z)==529L,abs(mean(z$integrated_IPCW_Brier)-q$cross_fitted_IBS)<1e-10)
}

# 14. Export results and reproducibility information ---------------------------
write_result(outer,"outer_performance")
write_result(seed_fold,"seed_fold_summary")
write_result(summary_tbl,"performance_summary")
write_result(paired,"paired_seed_comparison")
write_result(paired_fold,"paired_fold_comparison")
write_result(pair_summary,"paired_comparison_summary")
write_result(oof,"out_of_fold_predictions")
write_result(long,"out_of_fold_survival_curves")
write_result(curves,"outer_time_dependent_metrics")
write_result(history,"outer_training_history")
write_result(pooled,"cross_fitted_Brier_curve")
write_result(pooled_IBS,"cross_fitted_IBS")
write_result(patient_IBS,"patient_paired_integrated_Brier")
write_result(do.call(rbind,all_audit),"S12_reproduction_audit")
saveRDS(list(specification=specification,summary=summary_tbl,
  paired=pair_summary,seed_summary=seed_fold,IBS=pooled_IBS),
  file.path(model_dir,"long_ablation_results.rds"))
capture.output(sessionInfo(),file=file.path(results_dir,"sessionInfo_transformer_long_ablation.txt"))

# 15. Publication-ready plots --------------------------------------------------
labels <- c("Full S12","No attention","Clinical only","Genomic only")
cols <- c("#2563EB","#64748B","#059669","#DC2626")
plot_metric <- function(m,ylab,file) {
  pdf(file.path(results_dir,paste0(prefix,file,".pdf")),width=10,height=6)
  for(a in c("seed0","seed_mean")) {
    z<-summary_tbl[summary_tbl$metric==m & summary_tbl$analysis==a, ]
    z<-z[match(variants$variant,z$model), ]
    b<-summary_tbl[summary_tbl$metric==m & summary_tbl$model=="10A_clinical_ridge_cox", ]
    stopifnot(all(is.finite(z$mean)),nrow(b)==1L)
    par(mar=c(5,5,4,1))
    ylim<-if(m=="harrell_C")c(0,1)else c(0,max(summary_tbl$maximum[summary_tbl$metric==m],na.rm=TRUE)*1.1)
    x<-barplot(z$mean,names.arg=labels,col=cols,border=NA,ylim=ylim,
      ylab=ylab,main=paste("Long-training ablation:",a))
    for(i in seq_along(x)) {
      q<-seed_fold[seed_fold$variant==variants$variant[i] & seed_fold$metric==m, ]
      points(x[i]+seq(-0.12,0.12,length.out=5),q[[a]],pch=19,col="black")
    }
    abline(h=b$mean,lty=2,col="#7C3AED")
    mtext("Dashed line: clinical Ridge Cox mean; dots: five outer folds",side=3,line=0.3,cex=0.75)
  }
  dev.off()
}
plot_metric("harrell_C","Harrell C","Harrell_C_comparison")
plot_metric("IBS_0_to_5yr","Integrated Brier score","IBS_comparison")
pdf(file.path(results_dir,paste0(prefix,"cross_fitted_Brier_curves.pdf")),width=9,height=6)
for(offset in seed_offsets) {
  z<-pooled[pooled$seed_offset==offset, ]
  plot(NA,xlim=c(0,5),ylim=c(0,max(pooled$cross_fitted_Brier)*1.1),
    xlab="Years since diagnosis",ylab="Cross-fitted IPCW Brier score",
    main=paste("Long-training ablation: seed offset",offset))
  for(i in seq_along(labels)) {
    q<-z[z$variant==variants$variant[i], ];q<-q[order(q$time_days), ]
    lines(q$time_days/365,q$cross_fitted_Brier,col=cols[i],lwd=2)
  }
  legend("topleft",labels,col=cols,lty=1,lwd=2,bty="n")
}
dev.off()
pdf(file.path(results_dir,paste0(prefix,"seed_robustness.pdf")),width=10,height=6)
for(m in c("harrell_C","IBS_0_to_5yr")) {
  par(mar=c(7,5,4,2))
  plot(NA,xlim=c(0.5,5.5),ylim=range(outer[[m]]),xaxt="n",
       xlab="Outer fold",ylab=m,main="Three-seed variability by architecture")
  axis(1,1:5)
  for(i in seq_along(labels)) {
    q<-outer[outer$variant==variants$variant[i], ]
    x<-q$outer_fold+(i-2.5)*0.14
    points(x,q[[m]],col=cols[i],pch=19)
  }
  legend("bottom",labels,col=cols,pch=19,horiz=TRUE,bty="n",cex=0.85,
         inset=c(0,-0.25),xpd=TRUE)
}
dev.off()

# 16. Final status -------------------------------------------------------------
cat("\n================ SCRIPT 14 COMPLETE ================\n")
cat("Outer fits:",nrow(outer),"\nPatients per variant and seed:",529L,
    "\nSurvival prediction records:",nrow(long),"\n")
print(summary_tbl[summary_tbl$metric %in% c("harrell_C","ipcw_C_5yr","IBS_0_to_5yr"), ],
      row.names=FALSE)
cat("\nResults:",results_dir,"\nModels:",model_dir,"\n")
# No statistical significance or external validation claims are made.
