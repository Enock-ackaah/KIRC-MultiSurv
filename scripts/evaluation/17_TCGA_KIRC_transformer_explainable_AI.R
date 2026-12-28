# ==============================================================================
# SCRIPT 17: EXPLAINABLE AI AND MULTIMODAL TRANSFORMER INTERPRETABILITY
# TCGA-KIRC | diagnosis-indexed PFI | 529 patients | 159 events
# Frozen Script 14A architecture, five outer folds, three fixed training seeds.
# No model fitting, preprocessing fitting, tuning, or baseline hazard refitting.
# Exploratory held-out explanations, NOT causal or independent clinical validation.
# ==============================================================================

# 1. Setup --------------------------------------------------------------------
rm(list = ls())
options(stringsAsFactors = FALSE)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(project_root))
setwd(project_root)
results_dir <- file.path(project_root, "results")
modeling_dir <- file.path(project_root, "data", "multimodal_modeling")
model_dir <- file.path(project_root, "data", "models",
                       "transformer_long_training_ablation")
out_dir <- file.path(project_root, "data", "models", "transformer_interpretability")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(results_dir), dir.exists(model_dir), dir.exists(modeling_dir))

for (pkg in c("torch", "survival")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Install required package first: ", pkg)
}
library(torch)
library(survival)
if (!torch_is_installed()) stop("Install the R torch backend; restart RStudio.")
torch_set_num_threads(2L)

prefix <- "TCGA_KIRC_transformer_interpretability_"
variant <- "14A_full_S12"
offsets <- c(0L, 100000L, 200000L)
n_genes <- 2000L
n_pcs <- 50L
pc_group_size <- 10L
n_genomic_tokens <- 5L
n_heads <- 2L
clinical_features <- c("age_z", "gender_Male", "stage_II", "stage_III",
                       "stage_IV", "grade_G2", "grade_G3", "grade_G4")
n_clinical <- length(clinical_features)
dropout <- 0.30
tau <- 1825
time_grid <- (0:60) * 365 / 12
horizons <- c(365, 1095, 1825)
horizon_names <- c("1yr", "3yr", "5yr")
hidx <- match(horizons, time_grid)
min_G <- 0.05
tie_tol <- 1e-8
reproduction_tol <- 5e-5
n_perm <- 20L
n_pc_perm <- 10L
n_donors <- 32L
analysis_seed <- 202717L
stopifnot(!anyNA(hidx), n_perm >= 2, n_pc_perm >= 2, n_pc_perm <= n_perm)

write_result <- function(x, suffix) {
  write.csv(x, file.path(results_dir, paste0(prefix, suffix, ".csv")),
            row.names = FALSE, na = "")
}
bind <- function(x) do.call(rbind, x)
maxdiff <- function(a,b) {
  stopifnot(length(a) == length(b), all(is.finite(a)), all(is.finite(b)))
  max(abs(as.numeric(a) - as.numeric(b)))
}
read_required <- function(path) {
  if (!file.exists(path)) stop("Missing required original file: ", path)
  readRDS(path)
}
ref_path <- function(s) file.path(results_dir,
  paste0("TCGA_KIRC_transformer_long_ablation_", s, ".csv"))
read_ref <- function(s) {
  f <- ref_path(s)
  if (!file.exists(f)) stop("Missing Script 14 result: ", f)
  read.csv(f, check.names = FALSE)
}

# 2. Import only the original Script 12 model definitions ---------------------
# Never source the complete script: doing so would rerun training.
script12 <- Sys.getenv("TCGA_KIRC_SCRIPT12", unset = file.path(project_root, "scripts", "models", "12_TCGA_KIRC_transformer_ablation_studies.R"))
if (!file.exists(script12)) stop("Set TCGA_KIRC_SCRIPT12 to the included Script 12 file.")
helper_names <- c("load_split", "transformer_block", "tokenwise_block",
  "ablation_net", "as_tensors", "network_residual", "step_value",
  "get_G", "harrell", "integrate_Brier", "input_hash")
imported <- character()
for (expr in parse(script12, keep.source = FALSE)) {
  if (!is.call(expr) || length(expr) != 3L ||
      !identical(expr[[1]], as.name("<-")) || !is.symbol(expr[[2]])) next
  nm <- as.character(expr[[2]])
  if (!nm %in% helper_names) next
  stopifnot(is.call(expr[[3]]), as.character(expr[[3]][[1]]) %in%
    c("function", "nn_module"), !nm %in% imported)
  eval(expr, envir = .GlobalEnv)
  imported <- c(imported, nm)
}
stopifnot(setequal(imported, helper_names))

# 3. Original cohort, partitions, design and archived predictions -------------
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
parts <- read_required(partition_path)
stopifnot(length(parts) == 5L)
all_test <- unlist(lapply(parts, function(z) as.character(z$test_ids)),
                   use.names = FALSE)
stopifnot(length(all_test) == 529L, !anyDuplicated(all_test),
          setequal(all_test, cohort$patient_id))

design <- read_ref("design")
design <- design[design$variant == variant, , drop = FALSE]
outer <- read_ref("outer_performance")
outer <- outer[outer$variant == variant, , drop = FALSE]
oof <- read_ref("out_of_fold_predictions")
oof <- oof[oof$variant == variant, , drop = FALSE]
long <- read_ref("out_of_fold_survival_curves")
long <- long[long$variant == variant, , drop = FALSE]
stopifnot(nrow(design) == 15L, nrow(outer) == 15L,
  nrow(oof) == 529L * 3L, nrow(long) == 529L * 3L * length(time_grid),
  !anyDuplicated(design[, c("outer_fold","seed_offset")]),
  !anyDuplicated(outer[, c("outer_fold","seed_offset")]),
  !anyDuplicated(oof[, c("patient_id","seed_offset")]),
  all(design$attention), all(design$clinical_tokens), all(design$genomic_tokens),
  !any(design$anchor), all(design$epochs == 200L),
  all(design$lambda == .001), all(design$alpha == 0),
  all(design$width %in% c(8L,16L)))
snap_index <- function(t) {
  j <- vapply(t, function(x) which.min(abs(time_grid-x)), integer(1))
  stopifnot(all(abs(t-time_grid[j]) < 1e-7))
  j
}
long$grid_index <- snap_index(long$time_days)
stopifnot(!anyDuplicated(long[, c("patient_id","seed_offset","grid_index")]))

spec14 <- read_required(file.path(model_dir, "specification.rds"))
stopifnot(identical(spec14$design$variant[spec14$design$variant == variant],
                    design$variant),
          maxdiff(spec14$time_grid, time_grid) < 1e-10,
          spec14$dropout == dropout, spec14$min_G == min_G,
          spec14$tie_tol == tie_tol)
# Script 14 records Script 12/cohort/partition hashes as first three inputs.
stopifnot(length(spec14$file_hashes) >= 3L,
  identical(unname(tools::md5sum(c(script12, cohort_path, partition_path))),
            unname(spec14$file_hashes[1:3])))

# 4. Define valid perturbations and identical random draws across seeds -------
# Stage and grade are perturbed jointly; never permute dummy columns separately.
# PCs are fold-specific, so PC labels represent component rank, not common genes.
groups <- list(
  Clinical_all = seq_len(n_clinical),
  Genomic_all = n_clinical + seq_len(n_pcs),
  Age = 1L, Gender = 2L, Stage = 3:5, Grade = 6:8)
for (j in seq_len(n_genomic_tokens))
  groups[[paste0("PC_block_", j)]] <-
    n_clinical + ((j-1L)*pc_group_size + seq_len(pc_group_size))
local_groups <- names(groups)
for (j in seq_len(n_pcs)) groups[[paste0("PC", j)]] <- n_clinical+j
group_type <- function(g) {
  if (g %in% c("Clinical_all","Genomic_all")) "modality" else
  if (g %in% c("Age","Gender","Stage","Grade")) "clinical_variable" else
  if (startsWith(g,"PC_block_")) "genomic_token" else "genomic_PC"
}
group_design <- bind(lapply(names(groups), function(g) data.frame(
  group=g, group_type=group_type(g),
  columns=paste(groups[[g]], collapse=";"),
  permutations=if(group_type(g)=="genomic_PC") n_pc_perm else n_perm,
  patient_explanation=g %in% local_groups)))
write_result(group_design, "perturbation_design")

# 5. Recover exact frozen fold preprocessing and metadata ---------------------
restore_X <- function(d, meta) {
  rot <- meta$pca_rotation
  cs <- meta$clinical_scaling
  ps <- meta$pca_summary
  stopifnot(identical(as.character(meta$genes), colnames(d$G)),
    identical(rownames(rot), colnames(d$G)), ncol(rot)==n_pcs,
    identical(as.character(cs$feature), clinical_features),
    identical(as.character(ps$component), colnames(rot)),
    all(is.finite(rot)), all(is.finite(cs$training_mean)),
    all(is.finite(cs$applied_SD) & cs$applied_SD > 0),
    all(is.finite(ps$training_mean)), all(is.finite(ps$training_SD) & ps$training_SD > 0))
  C <- sweep(sweep(d$C, 2, cs$training_mean, "-"), 2, cs$applied_SD, "/")
  P <- sweep(sweep(d$G %*% rot, 2, ps$training_mean, "-"),
             2, ps$training_SD, "/")
  X <- cbind(C,P)
  stopifnot(all(is.finite(X)), nrow(X)==nrow(d$y))
  X
}
frozen_predict <- function(net,X,meta) {
  raw <- network_residual(net,X)
  lp <- raw-meta$log_risk_center
  H <- c(0,meta$baseline$hazard)[findInterval(time_grid,meta$baseline$time)+1L]
  stopifnot(all(is.finite(lp)), all(is.finite(H)), all(H>=0),
            all(diff(H)>=0), all(is.finite(exp(lp))))
  S <- exp(-outer(exp(lp),H))
  stopifnot(all(is.finite(S)), all(S>=0 & S<=1),
    all(S[,-1L] <= S[,-ncol(S)] + 1e-12))
  list(raw=raw,lp=lp,S=S)
}

# 6. Fixed IPCW loss and comparable-pair weights ------------------------------
# Test outcomes are used ONLY to evaluate, not estimate the model or weights.
make_eval <- function(y, tr, meta) {
  cf <- meta$censor_fit
  n <- nrow(y)
  W <- Y <- matrix(0,n,length(time_grid))
  Gleft <- get_G(cf,y$PFI_time_days,left=TRUE)
  for(j in seq_along(time_grid)) {
    t <- time_grid[j]
    ca <- y$PFI_event==1 & y$PFI_time_days<=t
    ct <- y$PFI_time_days>t
    gt <- get_G(cf,t)
    stopifnot(t<=max(tr$PFI_time_days), is.finite(gt), gt>=min_G,
              all(is.finite(Gleft[ca]) & Gleft[ca]>=min_G))
    W[ca,j] <- 1/Gleft[ca]
    W[ct,j] <- 1/gt
    Y[ca,j] <- 1
  }
  ip <- outer(y$PFI_time_days,y$PFI_time_days,"<")
  for(i in seq_len(n)) {
    if(y$PFI_event[i]!=1 || y$PFI_time_days[i]>tau) ip[i,] <- FALSE
  }
  active <- rowSums(ip)>0
  stopifnot(all(is.finite(Gleft[active]) & Gleft[active]>=min_G))
  weight <- numeric(n)
  weight[active] <- 1/Gleft[active]^2
  pair_w <- sweep(ip*1,1,weight,"*")
  stopifnot(sum(pair_w)>0)
  list(W=W,Y=Y,pair_w=pair_w)
}
metrics <- function(pred,y,e) {
  R <- 1-pred$S
  contribution <- e$W*(e$Y-R)^2
  bs <- colMeans(contribution)
  d <- outer(pred$lp,pred$lp,"-")
  pair_score <- ifelse(abs(d)<=tie_tol,.5,as.numeric(d>0))
  dim(pair_score) <- dim(d)
  c(harrell_C=harrell(y,pred$lp)$harrell_C,
    ipcw_C_5yr=sum(e$pair_w*pair_score)/sum(e$pair_w),
    IBS_0_to_5yr=integrate_Brier(time_grid,bs),
    setNames(bs[hidx],paste0("Brier_",horizon_names)))
}

# 7. Extract attention exactly as the original model computes it --------------
# Eval mode disables dropout. Reconstruction of the complete forward pass is
# checked against network_residual(). Attention weights are descriptive only.
token_names <- c(clinical_features,
                 paste0("PC_block_",seq_len(n_genomic_tokens)))
attention_forward <- function(net,X) {
  net$eval()
  with_no_grad({
    z <- as_tensors(X)
    B <- nrow(X); T <- length(token_names)
    enc <- net$encoder
    ctoken <- net$clinical_embedding(z$clinical$unsqueeze(3))+
      net$clinical_identity$unsqueeze(1)
    gtoken <- net$genomic_embedding(torch_reshape(z$genomic,
      c(B,n_genomic_tokens,pc_group_size)))+net$genomic_identity$unsqueeze(1)
    tokens <- torch_cat(list(ctoken,gtoken),dim=2)
    split_heads <- function(a) torch_reshape(a,c(B,T,enc$heads,
      enc$head_dim))$transpose(2,3)
    q <- split_heads(enc$query(tokens)); k <- split_heads(enc$key(tokens))
    v <- split_heads(enc$value(tokens))
    w <- nnf_softmax(torch_matmul(q,k$transpose(3,4))/sqrt(enc$head_dim),dim=4)
    ctx <- torch_reshape(torch_matmul(w,v)$transpose(2,3)$contiguous(),
                         c(B,T,enc$width))
    h <- enc$norm1(tokens+enc$residual_dropout(enc$projection(ctx)))
    h <- enc$norm2(h+enc$residual_dropout(enc$ffn(h)))
    fused <- torch_cat(list(
      torch_narrow(h,2,1,n_clinical)$mean(dim=2),
      torch_narrow(h,2,n_clinical+1L,n_genomic_tokens)$mean(dim=2)),dim=2)
    raw <- as.numeric(as_array(net$head(net$head_dropout(fused))$squeeze(2)))
    A <- as_array(w)
    stopifnot(identical(as.integer(dim(A)),as.integer(c(B,n_heads,T,T))),
              all(is.finite(A)), min(A)>=0, max(A)<=1)
    row_error <- max(abs(apply(A,c(1,2,3),sum)-1))
    stopifnot(row_error<1e-5)
    list(A=A,raw=raw,row_error=row_error)
  })
}
summarize_attention <- function(att,ids) {
  A <- att$A
  ci <- seq_len(n_clinical); gi <- n_clinical+seq_len(n_genomic_tokens)
  edges <- bind(lapply(seq_len(n_heads),function(h) {
    M <- apply(A[,h,,,drop=FALSE],c(3,4),mean)
    d <- expand.grid(query_token=token_names,key_token=token_names,
                     stringsAsFactors=FALSE)
    d$head <- h
    d$mean_weight <- as.vector(M)
    d
  }))
  # The mean per key adjusts for 8 clinical vs 5 genomic tokens.
  patient <- bind(lapply(seq_len(n_heads),function(h) {
    data.frame(patient_id=ids,head=h,
      clinical_to_genomic_mass=apply(A[,h,ci,gi,drop=FALSE],1,sum)/length(ci),
      genomic_to_clinical_mass=apply(A[,h,gi,ci,drop=FALSE],1,sum)/length(gi),
      clinical_to_genomic_per_key=apply(A[,h,ci,gi,drop=FALSE],1,mean),
      genomic_to_clinical_per_key=apply(A[,h,gi,ci,drop=FALSE],1,mean))
  }))
  list(edges=edges,patient=patient)
}

# 8. Global and patient-level replacement methods ----------------------------
# Permutation of held-out rows preserves the marginal joint distribution
# within each group, but breaks dependence with other groups.
global_importance <- function(net,X,meta,y,e,base,perm) {
  B0 <- metrics(base,y,e)
  rows <- list(); z <- 0L
  for(g in names(groups)) {
    cols <- groups[[g]]
    nr <- if(group_type(g)=="genomic_PC") n_pc_perm else n_perm
    for(b in seq_len(nr)) {
      Xp <- X
      Xp[,cols] <- X[perm[,b],cols,drop=FALSE]
      pp <- frozen_predict(net,Xp,meta)
      m <- metrics(pp,y,e)
      z <- z+1L
      rows[[z]] <- data.frame(group=g,group_type=group_type(g),replicate=b,
        delta_Harrell_C=unname(B0["harrell_C"]-m["harrell_C"]),
        delta_IPCW_C=unname(B0["ipcw_C_5yr"]-m["ipcw_C_5yr"]),
        delta_IBS=unname(m["IBS_0_to_5yr"]-B0["IBS_0_to_5yr"]),
        delta_Brier_1yr=unname(m["Brier_1yr"]-B0["Brier_1yr"]),
        delta_Brier_3yr=unname(m["Brier_3yr"]-B0["Brier_3yr"]),
        delta_Brier_5yr=unname(m["Brier_5yr"]-B0["Brier_5yr"]),
        mean_abs_LP_change=mean(abs(base$lp-pp$lp)))
    }
  }
  bind(rows)
}
patient_explain <- function(net,X,Xtr,meta,base,ids,donors) {
  # Each held-out patient is compared against the same training-only
  # reference donors; no outcome-dependent donor selection is performed.
  # These are marginal replacement effects, not SHAP or additive contributions.
  bind(lapply(local_groups,function(g) {
    cols <- groups[[g]]
    sum_lp <- sum_abs_lp <- rep(0,nrow(X))
    sum_risk <- matrix(0,nrow(X),length(horizons))
    for(d in donors) {
      Xp <- X
      Xp[,cols] <- matrix(rep(Xtr[d,cols],each=nrow(X)),
                         nrow=nrow(X),ncol=length(cols))
      pp <- frozen_predict(net,Xp,meta)
      delta <- base$lp-pp$lp
      sum_lp <- sum_lp+delta
      sum_abs_lp <- sum_abs_lp+abs(delta)
      sum_risk <- sum_risk+(pp$S[,hidx,drop=FALSE]-base$S[,hidx,drop=FALSE])
    }
    d <- data.frame(patient_id=ids,group=g,group_type=group_type(g),
      donor_count=length(donors),delta_LP=sum_lp/length(donors),
      mean_abs_LP_change=sum_abs_lp/length(donors))
    for(j in seq_along(horizons)) {
      d[[paste0("original_risk_",horizon_names[j])]] <- 1-base$S[,hidx[j]]
      d[[paste0("delta_risk_",horizon_names[j])]] <- sum_risk[,j]/length(donors)
    }
    d
  }))
}
tag <- function(d,k,s) {
  d$outer_fold <- k
  d$seed_offset <- s$seed_offset
  d$seed <- s$seed
  d$variant <- variant
  d
}

# 9. Load the exact 15 original model checkpoints ----------------------------
# Each original result is reproduced BEFORE computing perturbations.
res <- audit <- manifests <- plans <- donor_plans <- list()
for(k in 1:5) {
  tr_ids <- as.character(parts[[k]]$development_ids)
  te_ids <- as.character(parts[[k]]$test_ids)
  stopifnot(!anyDuplicated(tr_ids),!anyDuplicated(te_ids),
    !length(intersect(tr_ids,te_ids)),setequal(c(tr_ids,te_ids),cohort$patient_id))
  input <- file.path(modeling_dir,paste0("outer_fold_",k),"outer_refit")
  tr <- load_split(file.path(input,"training"),tr_ids)
  ev <- load_split(file.path(input,"evaluation"),te_ids)
  set.seed(analysis_seed+k)
  perm <- replicate(n_perm,sample.int(length(te_ids)))
  donors <- sample.int(length(tr_ids),min(n_donors,length(tr_ids)),replace=FALSE)
  stopifnot(all(apply(perm,2,function(p) identical(sort(p),seq_along(te_ids)))),
            !anyDuplicated(donors),all(donors %in% seq_along(tr_ids)))
  plans[[k]] <- data.frame(outer_fold=k,replicate=rep(seq_len(n_perm),each=length(te_ids)),
    patient_id=rep(te_ids,n_perm),donor_patient_id=te_ids[as.vector(perm)])
  donor_plans[[k]] <- data.frame(outer_fold=k,reference_donor=seq_along(donors),
                                 training_patient_id=tr_ids[donors])
  for(off in offsets) {
    cat("\n========== FOLD",k,"| SEED OFFSET",off,"==========\n")
    s <- design[design$outer_fold==k & design$seed_offset==off,,drop=FALSE]
    stopifnot(nrow(s)==1L)
    folder <- file.path(model_dir,paste0("outer_fold_",k),variant,paste0("seed_",off))
    state_path <- file.path(folder,"model_state.pt")
    meta_path <- file.path(folder,"model_metadata.rds")
    cp_path <- file.path(folder,"checkpoint.rds")
    stopifnot(file.exists(state_path))
    meta <- read_required(meta_path)
    cp <- read_required(cp_path)
    stopifnot(identical(meta$specification,spec14),
      identical(cp$key$key$specification,spec14),
      identical(as.character(meta$training_ids),tr_ids),
      identical(as.character(cp$key$key$train_ids),tr_ids),
      identical(as.character(cp$key$key$test_ids),te_ids),
      identical(cp$key$key$input_hashes,input_hash(input)),
      identical(meta$anchor_used,FALSE))
    for(nm in names(s)) {
      stopifnot(isTRUE(all.equal(meta$settings[[nm]],s[[nm]],check.attributes=FALSE)),
        isTRUE(all.equal(cp$key$settings[[nm]],s[[nm]],check.attributes=FALSE)))
    }
    Xtr <- restore_X(tr,meta); X <- restore_X(ev,meta)
    # These checks use stored scaling, never estimate new preprocessing.
    stopifnot(max(abs(colMeans(Xtr)))<1e-5,
      max(abs(apply(Xtr[,n_clinical+seq_len(n_pcs),drop=FALSE],2,sd)-1))<1e-5)
    cfg <- s[,c("attention","clinical_tokens","genomic_tokens"),drop=FALSE]
    net <- ablation_net(as.integer(s$width),dropout,cfg)
    net$load_state_dict(torch_load(state_path))
    net$eval()
    base <- frozen_predict(net,X,meta)
    e <- make_eval(ev$y,tr$y,meta)
    m <- metrics(base,ev$y,e)
    ref <- oof[oof$outer_fold==k & oof$seed_offset==off,,drop=FALSE]
    ref <- ref[match(te_ids,ref$patient_id),,drop=FALSE]
    stopifnot(identical(as.character(ref$patient_id),te_ids),
      all(ref$PFI_time_days==ev$y$PFI_time_days),all(ref$PFI_event==ev$y$PFI_event))
    ref_l <- long[long$outer_fold==k & long$seed_offset==off,,drop=FALSE]
    keys <- paste(rep(te_ids,times=length(time_grid)),
                  rep(seq_along(time_grid),each=length(te_ids)),sep="|")
    ref_l <- ref_l[match(keys,paste(ref_l$patient_id,ref_l$grid_index,sep="|")),,drop=FALSE]
    stopifnot(identical(keys,paste(ref_l$patient_id,ref_l$grid_index,sep="|")))
    ref_m <- outer[outer$outer_fold==k & outer$seed_offset==off,,drop=FALSE]
    stopifnot(nrow(ref_m)==1L)
    # Stored absolute-risk baseline and IPCW contributions must reproduce.
    A <- attention_forward(net,X)
    a <- data.frame(outer_fold=k,seed_offset=off,
      max_LP_difference=maxdiff(base$lp,ref$linear_predictor),
      max_raw_difference=maxdiff(base$raw,ref$transformer_correction),
      max_survival_difference=maxdiff(base$S,ref_l$survival_probability),
      max_Brier_contribution_difference=maxdiff(e$W*(e$Y-(1-base$S))^2,
                                              ref_l$IPCW_Brier_contribution),
      max_metric_difference=maxdiff(m,unlist(ref_m[1,names(m)])),
      max_attention_forward_difference=maxdiff(A$raw,base$raw),
      attention_row_sum_error=A$row_error)
    a$passed <- with(a,max_LP_difference<reproduction_tol &
      max_raw_difference<reproduction_tol & max_survival_difference<reproduction_tol &
      max_Brier_contribution_difference<1e-4 & max_metric_difference<1e-4 &
      max_attention_forward_difference<reproduction_tol & attention_row_sum_error<1e-5)
    key <- paste(k,off,sep="_")
    audit[[key]] <- a
    write_result(bind(audit),"prediction_reproduction_audit")
    if(!a$passed) stop("Frozen prediction mismatch: review reproduction audit.")

    # Verify unchanged real-valued covariates and all-group identity operation.
    z <- frozen_predict(net,X[seq_len(nrow(X)),,drop=FALSE],meta)
    stopifnot(maxdiff(base$lp,z$lp)<1e-7)
    cat("Frozen prediction reproduction PASSED. Computing explanations...\n")
    gi <- global_importance(net,X,meta,ev$y,e,base,perm)
    pe <- patient_explain(net,X,Xtr,meta,base,te_ids,donors)
    at <- summarize_attention(A,te_ids)

    # Gene loading association: NOT direct gene-level attribution.
    # Weight squared PCA loadings by marginal PC sensitivity (scale-free).
    pc <- gi[gi$group_type=="genomic_PC",]
    imp <- tapply(pc$mean_abs_LP_change,pc$group,mean)
    w <- as.numeric(imp[paste0("PC",seq_len(n_pcs))])
    stopifnot(length(w)==n_pcs,all(is.finite(w)),all(w>=0))
    total <- sum(w)
    assoc <- if(total>0) as.vector(meta$pca_rotation^2 %*% (w/total)) else
      rep(0,nrow(meta$pca_rotation))
    gene <- data.frame(gene=rownames(meta$pca_rotation),
      loading_association=assoc,
      rank=rank(-assoc,ties.method="average"))
    res[[key]] <- list(global=tag(gi,k,s),patient=tag(pe,k,s),
      attention=tag(at$edges,k,s),patient_attention=tag(at$patient,k,s),
      gene=tag(gene,k,s))
    files <- c(state_path,meta_path,cp_path)
    manifests[[key]] <- data.frame(outer_fold=k,seed_offset=off,
      file=files,md5=unname(tools::md5sum(files)))
    # Keep one result per frozen model for later inspection. No source overwrite.
    saveRDS(res[[key]],file.path(out_dir,paste0("explanations_fold_",key,".rds")))
    rm(net,A,gi,pe,at,gene); gc(verbose=FALSE)
  }
}

# 10. Consolidate repeats, seeds and outer folds ------------------------------
stopifnot(length(res)==15L,all(bind(audit)$passed))
collect <- function(nm) bind(lapply(res,function(z) z[[nm]]))
global <- collect("global")
patient <- collect("patient")
att <- collect("attention")
patient_att <- collect("patient_attention")
gene <- collect("gene")
stopifnot(nrow(global)==15L*(length(local_groups)*n_perm+n_pcs*n_pc_perm),
  nrow(patient)==529L*3L*length(local_groups),
  !anyDuplicated(patient[,c("patient_id","seed_offset","group")]),
  nrow(att)==15L*n_heads*length(token_names)^2,
  nrow(patient_att)==529L*3L*n_heads,
  nrow(gene)==15L*n_genes,
  !anyDuplicated(global[,c("outer_fold","seed_offset","group","replicate")]))

# First average repeated permutations within fold x seed, then average the
# three fixed seeds within fold, then equally weight the five outer folds.
measure_names <- c("delta_Harrell_C","delta_IPCW_C","delta_IBS",
  paste0("delta_Brier_",horizon_names),"mean_abs_LP_change")
fs <- aggregate(global[,measure_names],global[,c("group","group_type",
                   "outer_fold","seed_offset")],mean)
fm <- aggregate(fs[,measure_names],fs[,c("group","group_type","outer_fold")],mean)
overall <- aggregate(fm[,measure_names],fm[,c("group","group_type")],mean)
fold_sd <- aggregate(fm[,measure_names],fm[,c("group","group_type")],sd)
names(fold_sd)[-(1:2)] <- paste0(names(fold_sd)[-(1:2)],"_fold_SD")
overall <- merge(overall,fold_sd,by=c("group","group_type"),sort=FALSE)
stability <- bind(lapply(split(fs,fs$group),function(d) {
  f <- fm[fm$group==d$group[1],]
  # Fold and seed dispersion are descriptive, not independent sampling CIs.
  data.frame(group=d$group[1],group_type=d$group_type[1],
    positive_fold_IBS=sum(f$delta_IBS>0),
    positive_fold_C=sum(f$delta_Harrell_C>0),
    positive_fold_seed_IBS=sum(d$delta_IBS>0),
    positive_fold_seed_C=sum(d$delta_Harrell_C>0),
    min_fold_IBS=min(f$delta_IBS),max_fold_IBS=max(f$delta_IBS),
    min_fold_C=min(f$delta_Harrell_C),max_fold_C=max(f$delta_Harrell_C))
}))
overall <- merge(overall,stability,by=c("group","group_type"),sort=FALSE)

# Attention heads are permutation-symmetric across fitted models. Therefore
# only head-AVERAGED maps are aggregated across seeds/folds.
af <- aggregate(att["mean_weight"],att[,c("query_token","key_token",
                               "outer_fold","seed_offset")],mean)
af <- aggregate(af["mean_weight"],af[,c("query_token","key_token","outer_fold")],mean)
am <- aggregate(af["mean_weight"],af[,c("query_token","key_token")],mean)
asd <- aggregate(af["mean_weight"],af[,c("query_token","key_token")],sd)
names(asd)[3] <- "fold_SD"
am <- merge(am,asd,by=c("query_token","key_token"),sort=FALSE)

patient_cols <- c("delta_LP","mean_abs_LP_change",
                   paste0("original_risk_",horizon_names),
                   paste0("delta_risk_",horizon_names))
pa <- aggregate(patient[,patient_cols],
  patient[,c("patient_id","outer_fold","group","group_type")],mean)
psd <- aggregate(patient[,patient_cols],
  patient[,c("patient_id","outer_fold","group","group_type")],sd)
names(psd)[-(1:4)] <- paste0(names(psd)[-(1:4)],"_seed_SD")
pa <- merge(pa,psd,by=c("patient_id","outer_fold","group","group_type"),sort=FALSE)

# Gene scores are conditional on selection into the fold-specific gene panel.
# Absent genes are NOT treated as zero; report coverage explicitly.
gf <- aggregate(gene["loading_association"],gene[,c("gene","outer_fold")],mean)
gf$rank_in_fold <- ave(-gf$loading_association,gf$outer_fold,
                      FUN=function(v) rank(v,ties.method="average"))
gs <- bind(lapply(split(gf,gf$gene),function(d) data.frame(gene=d$gene[1],
  selected_folds=nrow(d),top_50_folds=sum(d$rank_in_fold<=50),
  mean_loading_association_when_selected=mean(d$loading_association))))
gs <- gs[order(-gs$selected_folds,-gs$mean_loading_association_when_selected),]

# 11. Save all final results ---------------------------------------------------
write_result(global,"permutation_replicates")
write_result(fs,"importance_fold_seed")
write_result(fm,"importance_fold")
write_result(overall,"importance_summary")
write_result(patient,"patient_explanations_seed_specific")
write_result(pa,"patient_explanations_summary")
write_result(att,"attention_fold_seed_head")
write_result(am,"attention_summary")
write_result(patient_att,"patient_cross_modal_attention")
write_result(gene,"gene_loading_association_fold_seed")
write_result(gs,"gene_loading_association_summary")
write_result(bind(plans),"permutation_plan")
write_result(bind(donor_plans),"training_donor_plan")
write_result(bind(manifests),"checkpoint_manifest")
source_paths <- c(script12,cohort_path,partition_path,
                  file.path(model_dir,"specification.rds"),
                  vapply(c("design","outer_performance","out_of_fold_predictions",
                           "out_of_fold_survival_curves"),ref_path,character(1)))
write_result(data.frame(file=source_paths,md5=unname(tools::md5sum(source_paths))),
             "input_manifest")
write_result(data.frame(setting=c("patients","events","outer_folds","fixed_seeds",
  "permutations_per_group","permutations_per_PC","training_donors","analysis_seed",
  "model","method","estimand","interpretation","limitations"),
  value=as.character(c(529,159,5,3,n_perm,n_pc_perm,n_donors,analysis_seed,variant,
    "Frozen held-out grouped permutation and training donor marginal replacement",
    "Retrospective diagnosis-indexed PFI",
    "Positive global delta IBS or C = deterioration after perturbation; positive local delta risk = original greater than donor-replaced risk",
    "Exploratory; no refitting, independent validation, causal inference, multiplicity correction or statistical CIs; correlated features and off-manifold replacements; timing unverified"))),
  "analysis_config")
saveRDS(list(global=overall,fold_seed=fs,fold=fm,attention=am,
  patient_summary=pa,gene_summary=gs,audit=bind(audit)),
  file.path(out_dir,"interpretability_results.rds"))
writeLines(capture.output(sessionInfo()),file.path(results_dir,
           paste0(prefix,"sessionInfo.txt")))

# 12. Publication-quality PDF reports ----------------------------------------
plot_importance <- function(d,metric,label,title) {
  d <- d[order(d[[metric]]),]
  sd_col <- paste0(metric,"_fold_SD")
  x <- d[[metric]]; e <- d[[sd_col]]
  lim <- range(c(0,x-e,x+e)); if(diff(lim)==0) lim <- c(-.01,.01)
  par(mar=c(5,11,4,2))
  plot(x,seq_along(x),xlim=lim,ylim=c(.5,length(x)+.5),yaxt="n",
       ylab="",xlab=label,main=title,pch=19,col="#235B92")
  axis(2,at=seq_along(x),labels=d$group,las=1,cex.axis=.8)
  abline(v=0,lty=2,col="gray50")
  segments(x-e,seq_along(x),x+e,seq_along(x),col="#235B92")
  mtext("Mean across folds; bars = descriptive fold SD, not confidence intervals",
        side=3,line=.3,cex=.75)
}
pdf(file.path(results_dir,paste0(prefix,"global_importance.pdf")),width=9,height=6)
for(tp in c("modality","clinical_variable","genomic_token")) {
  d <- overall[overall$group_type==tp,]
  plot_importance(d,"delta_IBS","Increase in 0-5 year IBS after permutation",tp)
  plot_importance(d,"delta_Harrell_C","Decrease in Harrell C after permutation",tp)
}
dev.off()

pdf(file.path(results_dir,paste0(prefix,"genomic_component_importance.pdf")),width=10,height=9)
pc <- overall[overall$group_type=="genomic_PC",]
pc <- pc[order(-pc$delta_IBS),]
plot_importance(head(pc,20),"delta_IBS","Increase in IBS","Top 20 PC ranks by IBS deterioration")
pc <- pc[order(-pc$mean_abs_LP_change),]
plot_importance(head(pc,20),"mean_abs_LP_change","Mean absolute log-risk shift",
                "Top 20 PC ranks by predictive sensitivity")
dev.off()

# Head-averaged attention map: axes explicitly indicate query versus key.
M <- matrix(NA_real_,length(token_names),length(token_names),
            dimnames=list(token_names,token_names))
for(i in seq_len(nrow(am))) M[am$query_token[i],am$key_token[i]] <- am$mean_weight[i]
stopifnot(!anyNA(M),max(abs(rowSums(M)-1))<1e-5)
pdf(file.path(results_dir,paste0(prefix,"attention_heatmap.pdf")),width=9,height=8)
par(mar=c(10,10,4,2))
image(seq_along(token_names),seq_along(token_names),
      t(M[nrow(M):1,,drop=FALSE]),axes=FALSE,xlab="",ylab="",
      col=colorRampPalette(c("#FFFFFF","#BCD7EA","#235B92"))(100),
      zlim=c(0,max(M)),main="Mean attention weights (heads, seeds, folds)")
axis(1,at=seq_along(token_names),labels=token_names,las=2,cex.axis=.75)
axis(2,at=seq_along(token_names),labels=rev(token_names),las=2,cex.axis=.75)
mtext("Key token",side=1,line=8); mtext("Query token",side=2,line=8)
for(i in seq_along(token_names)) for(j in seq_along(token_names))
  text(j,length(token_names)+1-i,sprintf("%.2f",M[i,j]),cex=.55,
       col=if(M[i,j]>.65*max(M))"white" else "black")
abline(v=n_clinical+.5,h=n_genomic_tokens+.5,lwd=2,col="gray35")
mtext(sprintf("Color scale: 0 to %.3f; each query row sums to 1",max(M)),
      side=3,line=.3,cex=.8)
dev.off()

pdf(file.path(results_dir,paste0(prefix,"importance_stability.pdf")),width=9,height=7)
d <- fm[fm$group %in% local_groups,]
par(mar=c(8,5,4,2))
boxplot(delta_IBS~group,data=d,las=2,col="#D9E8F5",
        ylab="IBS increase after permutation",
        main="Across-fold importance variation (three-seed averages)")
abline(h=0,lty=2,col="gray50")
dev.off()

# Predefined rule: examples nearest the 10th, 50th, 90th percentiles of the
# held-out seed-mean five-year risk. Selected without consulting outcomes.
risk <- unique(pa[pa$group=="Clinical_all",
                  c("patient_id","original_risk_5yr")])
risk <- risk[order(risk$original_risk_5yr,risk$patient_id),]
ii <- pmax(1L,pmin(nrow(risk),round(c(.1,.5,.9)*(nrow(risk)-1)+1)))
example <- data.frame(patient_id=risk$patient_id[ii],
                      risk_percentile=c(.1,.5,.9),
                      original_risk_5yr=risk$original_risk_5yr[ii])
write_result(example,"example_patient_selection")
pdf(file.path(results_dir,paste0(prefix,"patient_explanation_examples.pdf")),width=9,height=7)
for(i in seq_len(nrow(example))) {
  d <- pa[pa$patient_id==example$patient_id[i] &
            !pa$group %in% c("Clinical_all","Genomic_all"),]
  d <- d[order(d$delta_risk_5yr),]
  par(mar=c(5,10,4,2))
  barplot(d$delta_risk_5yr,names.arg=d$group,horiz=TRUE,las=1,
     col=ifelse(d$delta_risk_5yr>=0,"#235B92","#C47C48"),
     xlab="Original minus donor-replaced five-year risk",
     main=paste0("Patient example: risk percentile ",example$risk_percentile[i]*100))
  abline(v=0,lty=2)
  mtext("Non-additive marginal replacement effects; not causal contributions",
        side=3,line=.3,cex=.8)
}
dev.off()

cat("\nSCRIPT 17 COMPLETED SUCCESSFULLY\n")
cat("Reproduction audits passed:",sum(bind(audit)$passed),"/",length(audit),"\n")
cat("Permutation rows:",nrow(global),"| Patient explanation rows:",nrow(patient),"\n")
print(overall[overall$group_type=="modality",
  c("group","delta_Harrell_C","delta_IPCW_C","delta_IBS",
    "mean_abs_LP_change","positive_fold_IBS")],row.names=FALSE)
cat("\nResults:",results_dir,"\nInterpretability RDS:",out_dir,"\n")
