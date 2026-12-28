# ==============================================================================
# SCRIPT 21D: MANUSCRIPT TABLE 4 -- ARCHITECTURAL SENSITIVITY AND SEED ROBUSTNESS
# Enock Kumi Ackaah | TCGA-KIRC | Read-only analysis of Scripts 13 and 14.
# ==============================================================================
options(stringsAsFactors = FALSE)
root <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT",
  unset = getwd())
if (!dir.exists(root) && dir.exists(file.path(getwd(), "results"))) root <- getwd()
results_dir <- file.path(normalizePath(root, winslash = "/", mustWork = TRUE), "results")
stopifnot(dir.exists(results_dir))

# 1. MODEL DEFINITIONS AND INPUT HELPERS ---------------------------------------
metrics <- c("harrell_C", "ipcw_C_5yr", "IBS_0_to_5yr",
  "AUC_1yr", "AUC_3yr", "AUC_5yr", "Brier_1yr", "Brier_3yr", "Brier_5yr")
main_metrics <- c("harrell_C", "IBS_0_to_5yr")
is_error <- metrics %in% c("IBS_0_to_5yr", "Brier_1yr", "Brier_3yr", "Brier_5yr")
refs <- c("10A_clinical_ridge_cox", "11_original_transformer")
scenarios <- c("S00_reference_replay", "S01_penalty_zero", "S02_penalty_low",
  "S03_penalty_high", "S04_decay_zero", "S05_decay_low", "S06_epochs_100",
  "S07_epochs_200", "S08_anchor_half", "S09_anchor_zero", "S10_nonzero_head",
  "S11_joint_low_penalty_long", "S12_joint_no_anchor_long", "S13_inner_selected")
ids <- c(refs, scenarios)
labels <- c("Clinical ridge Cox", "Original anchored transformer",
  "S00 Reference replay", "S01 Score penalty = 0", "S02 Score penalty = 0.001",
  "S03 Score penalty = 0.1", "S04 Weight decay = 0", "S05 Weight decay = 0.0001",
  "S06 100 epochs", "S07 200 epochs", "S08 Anchor weight = 0.5",
  "S09 Anchor weight = 0", "S10 Head initialization SD = 0.01",
  "S11 Low penalty + 200 epochs", "S12 Low penalty + 200 epochs + no anchor",
  "S13 Inner-selected configuration")
long_ids <- c("14A_full_S12", "14B_no_attention", "14C_clinical_only", "14D_genomic_only")
seed_ids <- c("reference_seed", "selected_seed", long_ids)
seed_labels <- c("S00 Reference replay", "S13 Inner-selected",
  "14A Full unanchored", "14B No attention", "14C Clinical only", "14D Genomic only")
oof_cols <- c("patient_id", "outer_fold", "PFI_time_days", "PFI_event")
count_cols <- c("outer_fold", "n_train", "n_eval", "eval_events")
settings <- c("candidate","width","path_id","epochs","weight_decay","lambda","alpha","head_sd")
input_paths <- character()
rd <- function(stem, suffix, required) {
  p <- file.path(results_dir, paste0("TCGA_KIRC_", stem, "_", suffix, ".csv"))
  if (!file.exists(p)) stop("Missing input: ", p)
  z <- read.csv(p, check.names = FALSE)
  stopifnot(nrow(z) > 0L, all(required %in% names(z)))
  dup <- sub("\\.csv$", "(1).csv", p)
  if (file.exists(dup)) {
    stopifnot(isTRUE(all.equal(z, read.csv(dup, check.names = FALSE))))
    input_paths <<- unique(c(input_paths, dup))
  }
  input_paths <<- unique(c(input_paths, p))
  z
}
key <- function(x, cols) do.call(paste, c(x[cols], sep = "|"))
near <- function(x, y) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(x - y) < 1e-8))
}
base <- rd("clinical_ridge_cox", "out_of_fold_predictions", oof_cols)
orig_oof <- rd("multimodal_transformer_cox", "out_of_fold_predictions", oof_cols)
st <- "transformer_sensitivity"
d <- rd(st, "outer_performance", c("model", "scenario", count_cols, metrics, settings))
s <- rd(st, "performance_summary", c("model","metric","n","mean","SD"))
p <- rd(st, "paired_comparison_summary",
        c("model","baseline","metric","mean_improvement","SD","valid_folds","better_folds","worse_folds","ties"))
o <- rd(st, "out_of_fold_predictions", c("model", oof_cols))
design <- rd(st, "design", c("scenario","outer_fold",settings))
tuning <- rd(st, "inner_tuning_summary", c("scenario","candidate","outer_fold","mean_IBS","valid_inner_folds","selected"))
selected <- rd(st, "selected_configurations", c("scenario","outer_fold","mean_IBS","valid_inner_folds","selected"))
replay <- rd(st, "reference_reproduction_audit", c("outer_fold","passed","parameters_match"))
seed13 <- rd(st, "seed_robustness_outer", c("run","scenario","seed_offset",count_cols,metrics))
saved13 <- rd(st, "seed_robustness_summary",
        c("run","outer_fold","scenario","mean_C","SD_C","range_C","mean_IBS","SD_IBS","range_IBS"))
seed14 <- rd("transformer_long_ablation", "outer_performance",
        c("variant","seed_offset",count_cols,metrics))
saved14 <- rd("transformer_long_ablation", "seed_fold_summary",
        c("variant","outer_fold","metric","seed0","seed_mean","seed_SD","seed_range"))

# 2. VERIFY FROZEN PATIENT COHORT AND OUTER-FOLD METADATA ----------------------
stopifnot(nrow(base)==529L, !anyNA(base[oof_cols]), !anyDuplicated(base$patient_id),
  all(base$outer_fold %in% 1:5), all(base$PFI_event %in% 0:1),
  all(is.finite(base$PFI_time_days) & base$PFI_time_days > 0), sum(base$PFI_event)==159L)
verify_oof <- function(x) {
  stopifnot(nrow(x)==529L, !anyNA(x[oof_cols]), !anyDuplicated(x$patient_id),
            setequal(x$patient_id, base$patient_id))
  b <- base[match(x$patient_id, base$patient_id), ]
  for (nm in oof_cols) stopifnot(all(x[[nm]] == b[[nm]]))
}
verify_oof(orig_oof)
check_counts <- function(x, seeds) {
  stopifnot(nrow(x)==5L*seeds, all(x$outer_fold %in% 1:5),
    all(vapply(x[metrics], function(y) all(is.finite(y) & y>=0 & y<=1), logical(1))))
  if (seeds == 1L) stopifnot(!anyDuplicated(x$outer_fold))
  if (seeds == 3L) {
    stopifnot(!anyDuplicated(x[c("outer_fold","seed_offset")]))
    for (k in 1:5) stopifnot(setequal(x$seed_offset[x$outer_fold==k], c(0,100000,200000)))
  }
  for (i in seq_len(nrow(x))) {
    test <- base$outer_fold == x$outer_fold[i]
    stopifnot(x$n_train[i]==sum(!test), x$n_eval[i]==sum(test),
              x$eval_events[i]==sum(base$PFI_event[test]))
    # Script 13 omitted train_events in new scenario rows.
    # Validate recorded values; use the verified fold complement otherwise.
    if ("train_events" %in% names(x) && !is.na(x$train_events[i]))
      stopifnot(x$train_events[i]==sum(base$PFI_event[!test]))
  }
}
stopifnot(nrow(d)==80L, nrow(o)==14L*529L, setequal(d$model,ids),
          nrow(design)==65L, nrow(tuning)==65L, nrow(selected)==5L,
          nrow(replay)==5L, setequal(replay$outer_fold,1:5),
          all(replay$passed), all(replay$parameters_match))

# 3. VERIFY THE INNER-SELECTED CONFIGURATIONS AND DESIGN -----------------------
stopifnot(!anyDuplicated(key(design,c("scenario","outer_fold"))),
          !anyDuplicated(key(tuning,c("scenario","outer_fold"))),
          !anyDuplicated(selected$outer_fold), all(selected$selected))
for (k in 1:5) {
  x <- tuning[tuning$outer_fold==k, ]
  stopifnot(nrow(x)==13L, sum(x$selected)==1L)
  ok <- which(is.finite(x$mean_IBS) & x$valid_inner_folds==5L)
  stopifnot(length(ok)>0L)
  best <- min(x$mean_IBS[ok])
  eligible <- ok[x$mean_IBS[ok] <= best+1e-10]
  win <- eligible[order(x$candidate[eligible])][1]
  y <- selected[selected$outer_fold==k, ]
  stopifnot(nrow(y)==1L, x$selected[win], y$scenario==x$scenario[win])
  near(y$mean_IBS, x$mean_IBS[win])
}
dx <- d[d$model %in% scenarios, ]
j <- match(key(dx,c("scenario","outer_fold")),key(design,c("scenario","outer_fold")))
stopifnot(!anyNA(j))
for (nm in settings) near(dx[[nm]],design[[nm]][j])
q <- dx[dx$model=="S13_inner_selected", ]
stopifnot(all(q$scenario==selected$scenario[match(q$outer_fold,selected$outer_fold)]))

# 4. RECONCILE ALL SENSITIVITY PERFORMANCE ESTIMATES ---------------------------
perf <- list(); folds <- list()
for (i in seq_along(ids)) {
  id <- ids[i]
  x <- d[d$model==id, ]
  check_counts(x,1L)
  if (id %in% scenarios) verify_oof(o[o$model==id, ])
  x <- x[order(x$outer_fold), ]
  z <- s[s$model==id & s$metric %in% metrics, ]
  stopifnot(nrow(z)==length(metrics), !anyDuplicated(z$metric), setequal(z$metric,metrics),
            all(z$n==5L))
  z <- z[match(metrics,z$metric), ]
  mu <- vapply(x[metrics],mean,numeric(1)); SD <- vapply(x[metrics],sd,numeric(1))
  near(mu,z$mean); near(SD,z$SD)
  folds[[id]] <- x[c("outer_fold",metrics)]
  perf[[i]] <- data.frame(model=id,label=labels[i],metric=metrics,n_folds=5L,
    mean=unname(mu),SD=unname(SD),reported=sprintf("%.4f (%.4f)",mu,SD))
  cat("Verified:", labels[i], "\n")
}
perf <- do.call(rbind,perf); rownames(perf) <- NULL

# 5. PAIRED CHANGES VS ORIGINAL TRANSFORMER AND CLINICAL RIDGE COX ------------
paired <- list()
for (id in scenarios) for (ref in refs) {
  a <- folds[[id]]; b <- folds[[ref]]
  stopifnot(all(a$outer_fold==b$outer_fold))
  delta <- a[metrics]-b[metrics]; delta[is_error] <- -delta[is_error]
  mu <- vapply(delta,mean,numeric(1)); SD <- vapply(delta,sd,numeric(1))
  win <- vapply(delta,function(x)sum(x>1e-10),integer(1))
  loss <- vapply(delta,function(x)sum(x< -1e-10),integer(1))
  tie <- vapply(delta,function(x)sum(abs(x)<=1e-10),integer(1))
  z <- p[p$model==id & p$baseline==ref & p$metric %in% metrics, ]
  stopifnot(nrow(z)==length(metrics), !anyDuplicated(z$metric),
            setequal(z$metric,metrics), all(z$valid_folds==5L))
  z <- z[match(metrics,z$metric), ]; near(mu,z$mean_improvement); near(SD,z$SD)
  stopifnot(all(win==z$better_folds), all(loss==z$worse_folds), all(tie==z$ties))
  paired[[length(paired)+1L]] <- data.frame(model=id,baseline=ref,metric=metrics,
    n_folds=5L,mean_improvement=unname(mu),SD=unname(SD),
    better_folds=unname(win),worse_folds=unname(loss),ties=unname(tie))
}
paired <- do.call(rbind,paired); rownames(paired) <- NULL

# 6. SCRIPT 13: SEED ROBUSTNESS OF REFERENCE AND INNER-SELECTED MODEL -----------
seed_rows <- list()
seedadd <- function(source, id, k, scenario, x, ms) {
  data.frame(source,id,outer_fold=k,scenario,metric=ms,n_seeds=3L,
    seed_mean=vapply(x[ms],mean,numeric(1)),seed_SD=vapply(x[ms],sd,numeric(1)),
    seed_range=vapply(x[ms],function(z)diff(range(z)),numeric(1)))
}
stopifnot(nrow(seed13)==30L,nrow(saved13)==10L,nrow(seed14)==60L,nrow(saved14)==180L)
for (run in seed_ids[1:2]) {
  x <- seed13[seed13$run==run, ]; check_counts(x,3L)
  for (k in 1:5) {
    w <- x[x$outer_fold==k, ]; stopifnot(length(unique(w$scenario))==1L)
    model <- if (run=="reference_seed") scenarios[1] else tail(scenarios,1)
    target <- d[d$model==model & d$outer_fold==k, ]
    stopifnot(nrow(target)==1L, all(w$scenario==target$scenario))
    near(unlist(w[w$seed_offset==0,metrics]),unlist(target[metrics]))
    z <- seedadd("Script 13",run,k,w$scenario[1],w,main_metrics)
    old <- saved13[saved13$run==run & saved13$outer_fold==k, ]
    stopifnot(nrow(old)==1L,old$scenario==w$scenario[1])
    near(z$seed_mean,c(old$mean_C,old$mean_IBS))
    near(z$seed_SD,c(old$SD_C,old$SD_IBS)); near(z$seed_range,c(old$range_C,old$range_IBS))
    seed_rows[[length(seed_rows)+1L]] <- z
  }
}

# 7. SCRIPT 14: SEED ROBUSTNESS OF THE FOUR LONG-TRAINING ARCHITECTURES ---------
for (id in long_ids) {
  x <- seed14[seed14$variant==id, ]; check_counts(x,3L)
  for (k in 1:5) {
    w <- x[x$outer_fold==k, ]
    z <- seedadd("Script 14",id,k,id,w,metrics)
    old <- saved14[saved14$variant==id & saved14$outer_fold==k, ]
    stopifnot(nrow(old)==length(metrics),!anyDuplicated(old$metric),setequal(old$metric,metrics))
    old <- old[match(metrics,old$metric), ]
    near(z$seed_mean,old$seed_mean); near(z$seed_SD,old$seed_SD)
    near(z$seed_range,old$seed_range); near(unlist(w[w$seed_offset==0,metrics]),old$seed0)
    seed_rows[[length(seed_rows)+1L]] <- z
  }
}
seed_detail <- do.call(rbind,seed_rows); rownames(seed_detail) <- NULL
stopifnot(nrow(seed_detail)==200L,
          !anyDuplicated(seed_detail[c("id","outer_fold","metric")]))
seed_summary <- list()
for (i in seq_along(seed_ids)) for (m in main_metrics) {
  z <- seed_detail[seed_detail$id==seed_ids[i] & seed_detail$metric==m, ]
  stopifnot(nrow(z)==5L, setequal(z$outer_fold,1:5), all(z$n_seeds==3L))
  seed_summary[[length(seed_summary)+1L]] <- data.frame(id=seed_ids[i],label=seed_labels[i],
    metric=m,n_folds=5L,n_seeds=3L,mean_seed_SD=mean(z$seed_SD),
    mean_seed_range=mean(z$seed_range),max_seed_range=max(z$seed_range))
}
seed_summary <- do.call(rbind,seed_summary); rownames(seed_summary) <- NULL

# 8. BUILD TABLE 4 PANELS AND AUDITS -------------------------------------------
main <- data.frame(model=ids,label=labels)
for (m in main_metrics) {
  z <- perf[perf$metric==m, ]; main[[m]] <- z$reported[match(ids,z$model)]
  q <- paired[paired$metric==m & paired$baseline==refs[2], ]
  main[[paste0("improvement_",m)]] <- q$mean_improvement[match(ids,q$model)]
}
robust <- data.frame(id=seed_ids,label=seed_labels)
for (m in main_metrics) {
  z <- seed_summary[seed_summary$metric==m, ]; j <- match(seed_ids,z$id)
  robust[[paste0("mean_SD_",m)]] <- z$mean_seed_SD[j]
  robust[[paste0("mean_range_",m)]] <- z$mean_seed_range[j]
}
stopifnot(nrow(perf)==144L,nrow(paired)==252L,nrow(main)==16L,nrow(robust)==6L,
          nrow(seed_summary)==12L,!anyNA(robust))

# 9. GENERATE LATEX WITH TWO DISTINCT PANELS -----------------------------------
fmt <- function(x) if (is.na(x)) "--" else sprintf("%+.5f",x)
row_a <- vapply(seq_len(nrow(main)),function(i) paste0(main$label[i]," & ",
  main$harrell_C[i]," & ",main$IBS_0_to_5yr[i]," & ",
  fmt(main$improvement_harrell_C[i])," & ",fmt(main$improvement_IBS_0_to_5yr[i])," \\\\"),character(1))
row_b <- vapply(seq_len(nrow(robust)),function(i) paste0(robust$label[i]," & ",
  sprintf("%.5f",robust$mean_SD_harrell_C[i])," & ",
  sprintf("%.5f",robust$mean_range_harrell_C[i])," & ",
  sprintf("%.5f",robust$mean_SD_IBS_0_to_5yr[i])," & ",
  sprintf("%.5f",robust$mean_range_IBS_0_to_5yr[i])," \\\\"),character(1))
tex <- c("\\begin{table}[htbp]","\\centering",
  "\\caption{Architectural sensitivity and training-seed robustness.}",
  "\\label{tab:architectural_sensitivity}","\\begingroup\\scriptsize",
  "\\setlength{\\tabcolsep}{3pt}",
  "\\begin{tabular}{lcccc}","\\toprule",
  "\\multicolumn{5}{l}{\\textbf{A. Sensitivity scenarios (reference seed)}} \\\\",
  "Configuration & Harrell $C$ & IBS & $\\Delta C$ & $\\Delta$IBS \\\\","\\midrule",
  row_a,"\\bottomrule","\\end{tabular}","\\par\\smallskip",
  "\\begin{tabular}{lcccc}","\\toprule",
  "\\multicolumn{5}{l}{\\textbf{B. Within-fold seed variability (three seeds)}} \\\\",
  "Configuration & Mean SD ($C$) & Mean range ($C$) & Mean SD (IBS) & Mean range (IBS) \\\\",
  "\\midrule",row_b,"\\bottomrule","\\end{tabular}","\\endgroup",
  "\\par\\smallskip\\begin{minipage}{0.98\\linewidth}\\footnotesize",
  "Panel A reports outer-fold mean (SD). Differences favor the candidate when positive;",
  "$\\Delta C=C_{candidate}-C_{original}$ and $\\Delta$IBS $=IBS_{original}-IBS_{candidate}$.",
  "Panel B averages within-fold seed SDs and ranges across five outer folds; range is maximum minus minimum.",
  "The S13 scenario is selected separately within each outer fold using inner-fold IBS.",
  "S12 is exploratory and the fixed long-training configurations reuse the same outer folds.",
  "IBS, integrated Brier score over 0--5 years.","\\end{minipage}","\\end{table}")

# 10. SAVE RESULTS AND REPRODUCIBILITY INFORMATION ----------------------------
out <- file.path(results_dir,"manuscript","Table04",format(Sys.time(),"%Y%m%d_%H%M%S"))
if (dir.exists(out)) stop("Output directory exists; run again.")
dir.create(out,recursive=TRUE)
save <- function(x,name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,na="")
save(main,"Table04_Architectural_Sensitivity")
save(robust,"Table04_Seed_Robustness")
save(perf,"Table04_Sensitivity_Performance_Long")
save(paired,"Table04_Paired_Sensitivity_Comparisons")
save(seed_detail,"Table04_Seed_Fold_Audit")
save(seed_summary,"Table04_Seed_Robustness_Long")
save(selected,"Table04_Inner_Selection_Audit")
save(data.frame(file=basename(input_paths),md5=unname(tools::md5sum(input_paths))),
     "Table04_Input_Manifest")
writeLines(tex,file.path(out,"Table04_Architectural_Sensitivity_and_Robustness.tex"))
writeLines(capture.output(sessionInfo()),file.path(out,"Table04_sessionInfo.txt"))
cat("\nTABLE 4A: SENSITIVITY SCENARIOS\n"); print(main,row.names=FALSE)
cat("\nTABLE 4B: SEED ROBUSTNESS\n"); print(robust,row.names=FALSE)
cat("\nAll sensitivity and robustness checks passed. No models refitted.\n")
cat("\nResults saved in:\n",normalizePath(out,winslash="/"),"\n")
print(list.files(out))
cat("\nSCRIPT 21D COMPLETED SUCCESSFULLY\n")
