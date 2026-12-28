# ==============================================================================
# SCRIPT 21E: MANUSCRIPT TABLE 5 -- STATISTICAL UNCERTAINTY AND COMPARATIVE INFERENCE
# Enock Kumi Ackaah | TCGA-KIRC | Reanalysis of saved Script 16 bootstrap draws.
# No model fitting, tuning, external validation, or new bootstrap resampling.
# ==============================================================================
options(stringsAsFactors = FALSE)
root <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT",
  unset = getwd())
if (!dir.exists(root) && dir.exists(file.path(getwd(), "results"))) root <- getwd()
results_dir <- file.path(normalizePath(root, winslash = "/", mustWork = TRUE), "results")
stopifnot(dir.exists(results_dir))

# 1. INPUTS AND DEFINITIONS ----------------------------------------------------
ids <- c("10A_clinical_ridge_cox","10B_genomic_elastic_net_cox",
  "10C_multimodal_elastic_net_cox","10D_survival_forest","10E_neural_cox",
  "11_original_transformer","13_inner_selected","14A_full_S12",
  "14B_no_attention","14C_clinical_only","14D_genomic_only")
codes <- c("10A","10B","10C","10D","10E","11","13","14A","14B","14C","14D")
labels <- c("Clinical ridge Cox","Genomic elastic net Cox",
  "Multimodal elastic net Cox","Multimodal survival forest","Multimodal neural Cox",
  "Initial anchored transformer","Inner-selected transformer","Full unanchored transformer",
  "No-attention control","Clinical-only transformer","Genomic-only transformer")
metrics <- c("harrell_C","ipcw_C_5yr","IBS_0_to_5yr","pooled_IBS",
  "AUC_1yr","AUC_3yr","AUC_5yr","Brier_1yr","Brier_3yr","Brier_5yr",
  paste0("risk_gap_",c("1yr","3yr","5yr")),
  paste0("calibration_intercept_",c("1yr","3yr","5yr")),
  paste0("calibration_slope_",c("1yr","3yr","5yr")))
main_metrics <- c("harrell_C","IBS_0_to_5yr")
ci_cols <- c("metric","estimate","bootstrap_SE","lower_95","upper_95",
  "n_requested","n_valid","valid_fraction","status")
paths <- character()
read_input <- function(path, required) {
  if (!file.exists(path)) stop("Missing input: ", path)
  x <- read.csv(path, check.names = FALSE)
  stopifnot(nrow(x)>0L, all(required %in% names(x)))
  paths <<- unique(c(paths,path))
  x
}
rd <- function(suffix, required) {
  read_input(file.path(results_dir,
    paste0("TCGA_KIRC_statistical_uncertainty_",suffix,".csv")),required)
}
near <- function(x,y) {
  stopifnot(length(x)==length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(x-y)<1e-8))
}
cfg <- rd("analysis_config",c("setting","value"))
design <- rd("contrast_design",c("candidate","comparator","contrast_id"))
abs_ci <- rd("model_confidence_intervals",c("model","analysis",ci_cols))
pair_ci <- rd("paired_confidence_intervals",
  c("candidate","comparator","contrast_id","candidate_estimate","comparator_estimate",
    ci_cols,"interval_excludes_zero"))
draws <- rd("model_bootstrap_draws",c("model","replicate",metrics))
resamp <- rd("resampling_audit",c("replicate","n_drawn","n_unique"))
# Check the original computation's metric/censoring/calibration reproduction.
for (s in c("outer_metric_reproduction_audit","full_grid_reproduction_audit",
            "calibration_reproduction_audit")) {
  a <- rd(s,"passed")
  stopifnot(all(!is.na(a$passed) & a$passed))
}
a <- rd("censoring_reproduction_audit","supported")
stopifnot(all(!is.na(a$supported) & a$supported))

# 2. VERIFY BOOTSTRAP DESIGN AND THE FROZEN COHORT -------------------------------
stopifnot(!anyDuplicated(cfg$setting))
config <- setNames(cfg$value,cfg$setting)
stopifnot(all(c("patients","events","folds","B","B_cal","confidence_level") %in% names(config)),
  as.integer(config["patients"])==529L, as.integer(config["events"])==159L,
  as.integer(config["folds"])==5L)
B <- as.integer(config["B"]); B_cal <- as.integer(config["B_cal"])
stopifnot(B==2000L,B_cal==1000L,as.numeric(config["confidence_level"])==0.95,
  nrow(resamp)==B+1L, setequal(resamp$replicate,0:B), !anyDuplicated(resamp$replicate),
  all(resamp$n_drawn==529), all(resamp$n_unique>=1 & resamp$n_unique<=529),
  resamp$n_unique[resamp$replicate==0]==529L,
  nrow(draws)==length(ids)*(B+1L), setequal(draws$model,ids),
  !anyDuplicated(draws[c("model","replicate")]),
  nrow(abs_ci)==length(ids)*length(metrics),
  !anyDuplicated(abs_ci[c("model","metric")]),setequal(abs_ci$model,ids),
  nrow(design)==8L,setequal(design$contrast_id,paste0("C",1:8)),
  !anyDuplicated(design$contrast_id),
  all(design$candidate %in% ids),all(design$comparator %in% ids),
  nrow(pair_ci)==8L*length(metrics),
  !anyDuplicated(pair_ci[c("contrast_id","metric")]))
design <- design[match(paste0("C",1:8),design$contrast_id),]
stopifnot(all(design$candidate==ids[c(6,7,8,8,8,8,8,10)]),
          all(design$comparator==ids[c(1,1,1,6,9,10,11,1)]))
D <- setNames(lapply(ids,function(id) {
  x <- draws[draws$model==id,]
  stopifnot(setequal(x$replicate,0:B))
  x[match(0:B,x$replicate),]
}),ids)

# 3. RECOMPUTE ALL PERCENTILE INTERVALS FROM THE SAVED DRAWS --------------------
audit <- list()
check_ci <- function(v,z,metric,kind,id) {
  stopifnot(nrow(z)==1L,z$status=="ok",is.finite(v[1]))
  N <- if (startsWith(metric,"calibration_")) B_cal else B
  expected <- seq_len(N)+1L
  stopifnot(all(is.finite(v[expected])),
            sum(is.finite(v[-1]))==N, z$n_requested==N, z$n_valid==N,
            z$valid_fraction==1)
  boot <- v[expected]
  lim <- quantile(boot,c(.025,.975),type=7,names=FALSE)
  actual <- c(v[1],sd(boot),lim)
  saved <- unlist(z[c("estimate","bootstrap_SE","lower_95","upper_95")],
                  use.names=FALSE)
  near(actual,saved)
  audit[[length(audit)+1L]] <<- data.frame(
    kind=kind,id=id,metric=metric,n_requested=N,n_valid=length(boot),
    max_abs_difference=max(abs(actual-saved)),passed=TRUE)
}
for (id in ids) {
  for (m in metrics) {
    z <- abs_ci[abs_ci$model==id & abs_ci$metric==m,]
    stopifnot(nrow(z)==1L,z$analysis==if (id %in% ids[8:11]) "seed_mean" else "fixed")
    check_ci(D[[id]][[m]],z,m,"absolute",id)
  }
  cat("Verified all 19 absolute intervals:",id,"\n")
}

# 4. VERIFY PAIRED CONTRASTS USING IDENTICAL BOOTSTRAP REPLICATES ---------------
# Every difference is oriented so that positive favors the candidate.
advantage <- function(x,y,m) {
  if (grepl("^(IBS_|pooled_IBS$|Brier_)",m)) return(y-x)
  if (grepl("^(risk_gap_|calibration_intercept_)",m)) return(abs(y)-abs(x))
  if (startsWith(m,"calibration_slope_")) return(abs(y-1)-abs(x-1))
  x-y
}
for (i in seq_len(nrow(design))) {
  d <- design[i,]
  for (m in metrics) {
    z <- pair_ci[pair_ci$contrast_id==d$contrast_id & pair_ci$metric==m,]
    stopifnot(nrow(z)==1L,z$candidate==d$candidate,z$comparator==d$comparator)
    x <- D[[d$candidate]][[m]]; y <- D[[d$comparator]][[m]]
    near(c(x[1],y[1]),c(z$candidate_estimate,z$comparator_estimate))
    check_ci(advantage(x,y,m),z,m,"paired",d$contrast_id)
    stopifnot(z$interval_excludes_zero==(z$lower_95>0 | z$upper_95<0))
  }
  cat("Verified all 19 paired intervals:",d$contrast_id,"\n")
}
audit <- do.call(rbind,audit)
stopifnot(nrow(audit)==361L,all(audit$passed))

# 5. RECONCILE POINT ESTIMATES WITH VERIFIED MANUSCRIPT TABLE 2 ------------------
t2_paths <- list.files(file.path(results_dir,"manuscript","Table02"),
  pattern="^Table02_Performance_Mean_SD_Long[.]csv$",recursive=TRUE,full.names=TRUE)
if (!length(t2_paths)) stop("Run revised Script 21B to generate Table 2 first.")
# Prefer the latest timestamped Table 2 run; verify actual values below.
t2_path <- sort(t2_paths,decreasing=TRUE)[1]
t2 <- read_input(t2_path,c("model","metric","mean","n_outer_folds","seeds_per_fold"))
macro <- c("harrell_C","ipcw_C_5yr","IBS_0_to_5yr","AUC_1yr","AUC_3yr","AUC_5yr")
check <- merge(abs_ci[abs_ci$metric %in% macro,c("model","metric","estimate")],
               t2[t2$metric %in% macro,c("model","metric","mean","n_outer_folds","seeds_per_fold")],
               by=c("model","metric"))
stopifnot(nrow(check)==66L,!anyDuplicated(check[c("model","metric")]),
          all(check$n_outer_folds==5L),
          all(check$seeds_per_fold==ifelse(check$model %in% ids[8:11],3L,1L)))
near(check$estimate,check$mean)
check$abs_difference <- abs(check$estimate-check$mean)
# Horizon Brier estimates in Script 16 are pooled patient-weighted values.
# Do not force them to equal the fold-macro Brier estimates in Table 2.

# 6. CONSTRUCT MANUSCRIPT PANELS -----------------------------------------------
fmt <- function(z,signed=FALSE) {
  if (signed) sprintf("%+.5f [%+.5f, %+.5f]",z$estimate,z$lower_95,z$upper_95)
  else sprintf("%.4f [%.4f, %.4f]",z$estimate,z$lower_95,z$upper_95)
}
abs_ci$label <- labels[match(abs_ci$model,ids)]
abs_ci$reported <- fmt(abs_ci)
pair_ci$reported <- fmt(pair_ci,TRUE)
pair_ci$interpretation <- ifelse(pair_ci$lower_95>0,"Favors candidate",
  ifelse(pair_ci$upper_95<0,"Favors comparator","Interval includes zero"))
panel_A <- data.frame(model=ids,code=codes,label=labels)
for (m in main_metrics) {
  z <- abs_ci[abs_ci$metric==m,]
  panel_A[[m]] <- z$reported[match(ids,z$model)]
}
panel_B <- design
panel_B$comparison <- paste(codes[match(design$candidate,ids)],"vs",
                           codes[match(design$comparator,ids)])
for (m in main_metrics) {
  z <- pair_ci[pair_ci$metric==m,]
  z <- z[match(design$contrast_id,z$contrast_id),]
  panel_B[[m]] <- z$reported
  panel_B[[paste0(m,"_excludes_zero")]] <- z$interval_excludes_zero
}
stopifnot(nrow(panel_A)==11L,nrow(panel_B)==8L,!anyNA(panel_A),!anyNA(panel_B))

# 7. PUBLICATION-READY LATEX (REQUIRES BOOKTABS) --------------------------------
row_end <- paste0(" ",intToUtf8(c(92,92)))
latex <- c(
  "\\begin{table}[htbp]","\\centering",
  "\\caption{Conditional bootstrap uncertainty and paired model comparisons.}",
  "\\label{tab:statistical_uncertainty}",
  "\\begingroup\\scriptsize","\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}{llcc}","\\toprule",
  paste0("\\multicolumn{4}{l}{\\textbf{A. Absolute performance: estimate [95\\% CI]}}",row_end),
  paste0("ID & Model & Harrell $C$ & IBS",row_end),"\\midrule",
  paste0(panel_A$code," & ",panel_A$label," & ",panel_A$harrell_C,
         " & ",panel_A$IBS_0_to_5yr,row_end),
  "\\bottomrule","\\end{tabular}","\\par\\smallskip",
  "\\begin{tabular}{llcc}","\\toprule",
  paste0("\\multicolumn{4}{l}{\\textbf{B. Paired advantages: estimate [95\\% CI]}}",row_end),
  paste0("Contrast & Candidate vs comparator & $\\Delta C$ & $\\Delta$IBS",row_end),
  "\\midrule",
  paste0(panel_B$contrast_id," & ",panel_B$comparison," & ",panel_B$harrell_C,
         " & ",panel_B$IBS_0_to_5yr,row_end),
  "\\bottomrule","\\end{tabular}","\\endgroup","\\par\\smallskip",
  "\\begin{minipage}{0.98\\linewidth}","\\footnotesize",
  "Percentile intervals from 2,000 paired patient bootstrap replicates within fixed outer folds.",
  "Harrell $C$ and IBS are outer-fold macro averages; models 14A--14D average three fixed seeds.",
  "Positive differences favor the candidate: $\\Delta C=C_{candidate}-C_{comparator}$;",
  "$\\Delta$IBS $=IBS_{comparator}-IBS_{candidate}$.",
  "Intervals are conditional on fitted models, preprocessing, tuning, and training censoring estimates;",
  "no retraining, seed resampling, multiplicity adjustment, or external validation was performed.",
  "Comparisons are exploratory. IBS, integrated Brier score over 0--5 years.",
  "\\end{minipage}","\\end{table}")

# 8. SAVE ALL OUTPUTS ----------------------------------------------------------
output_dir <- file.path(results_dir,"manuscript","Table05",format(Sys.time(),"%Y%m%d_%H%M%S"))
if (dir.exists(output_dir)) stop("Output directory already exists; run again.")
dir.create(output_dir,recursive=TRUE)
save_csv <- function(x,name) write.csv(x,file.path(output_dir,paste0(name,".csv")),row.names=FALSE,na="")
save_csv(panel_A,"Table05_Model_Confidence_Intervals")
save_csv(panel_B,"Table05_Paired_Comparisons")
save_csv(abs_ci,"Table05_All_Model_Intervals")
save_csv(pair_ci,"Table05_All_Paired_Intervals")
save_csv(audit,"Table05_Bootstrap_Reproduction_Audit")
save_csv(check,"Table05_Table02_Consistency_Audit")
save_csv(cfg,"Table05_Analysis_Config")
save_csv(data.frame(file=basename(paths),md5=unname(tools::md5sum(paths))),"Table05_Input_Manifest")
writeLines(latex,file.path(output_dir,"Table05_Statistical_Uncertainty.tex"))
writeLines(capture.output(sessionInfo()),file.path(output_dir,"Table05_sessionInfo.txt"))

# 9. FINAL REPORT --------------------------------------------------------------
cat("\nPANEL A -- ABSOLUTE PERFORMANCE\n"); print(panel_A,row.names=FALSE)
cat("\nPANEL B -- PAIRED COMPARISONS\n"); print(panel_B,row.names=FALSE)
cat("\nVerified:",nrow(abs_ci),"absolute and",nrow(pair_ci),"paired confidence intervals.\n")
cat("Maximum absolute reconstruction error:",max(audit$max_abs_difference),"\n")
cat("\nResults saved in:\n",normalizePath(output_dir,winslash="/"),"\n")
cat("\nGenerated files:\n"); print(list.files(output_dir))
cat("\n================================================================\n")
cat("SCRIPT 21E COMPLETED SUCCESSFULLY\n")
cat("================================================================\n")
