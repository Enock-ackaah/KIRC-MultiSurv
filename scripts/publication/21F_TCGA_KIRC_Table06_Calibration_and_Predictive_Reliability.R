# ==============================================================================
# SCRIPT 21F: MANUSCRIPT TABLE 6 -- CALIBRATION AND PREDICTIVE RELIABILITY
# Enock Kumi Ackaah | TCGA-KIRC | Consolidation of Scripts 15 and 16 and Table 5.
# No model fitting, recalibration, tuning, resampling or external validation.
# ==============================================================================
options(stringsAsFactors = FALSE)
root <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT",
  unset = getwd())
if (!dir.exists(root) && dir.exists(file.path(getwd(),"results"))) root <- getwd()
results_dir <- file.path(normalizePath(root,winslash="/",mustWork=TRUE),"results")
stopifnot(dir.exists(results_dir))

# 1. DEFINITIONS AND INPUT HELPERS ----------------------------------------------
ids <- c("10A_clinical_ridge_cox","10B_genomic_elastic_net_cox",
  "10C_multimodal_elastic_net_cox","10D_survival_forest","10E_neural_cox",
  "11_original_transformer","13_inner_selected","14A_full_S12",
  "14B_no_attention","14C_clinical_only","14D_genomic_only")
codes <- c("10A","10B","10C","10D","10E","11","13","14A","14B","14C","14D")
labels <- c("Clinical ridge Cox","Genomic elastic net Cox","Multimodal elastic net Cox",
  "Multimodal survival forest","Multimodal neural Cox","Initial anchored transformer",
  "Inner-selected transformer","Full unanchored transformer","No-attention control",
  "Clinical-only transformer","Genomic-only transformer")
horizons <- c(365L,1095L,1825L)
ms <- c("mean_predicted_risk","observed_IPCW_risk",
  "risk_gap_IPCW_minus_mean_prediction","weighted_risk_gap","calibration_intercept",
  "calibration_slope","ICI","E50","E90","Emax","ICI_supported_fraction","Brier")
ci_map <- c(Brier="Brier",risk_gap="risk_gap_IPCW_minus_mean_prediction",
  calibration_intercept="calibration_intercept",calibration_slope="calibration_slope")
paths <- character()
read_input <- function(path,required) {
  if (!file.exists(path)) stop("Missing input: ",path)
  x <- read.csv(path,check.names=FALSE)
  stopifnot(nrow(x)>0L,all(required %in% names(x)))
  paths <<- unique(c(paths,path))
  x
}
rd <- function(suffix,required) read_input(file.path(results_dir,
  paste0("TCGA_KIRC_survival_calibration_",suffix,".csv")),required)
ru <- function(suffix,required) read_input(file.path(results_dir,
  paste0("TCGA_KIRC_statistical_uncertainty_",suffix,".csv")),required)
key <- function(x,cols) do.call(paste,c(x[cols],sep="|"))
near <- function(x,y) {
  stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)),all(abs(x-y)<1e-8))
}

# 2. LOAD FROZEN SOURCES --------------------------------------------------------
cfg <- rd("analysis_config",c("setting","value"))
ucfg <- ru("analysis_config",c("setting","value"))
p <- rd("patient_horizon_predictions",c("patient_id","PFI_time_days","PFI_event",
  "outer_fold","model","seed_offset","time_days","predicted_risk","predicted_survival",
  "horizon_outcome","IPCW","Brier_contribution"))
w <- rd("patient_IPCW",c("patient_id","outer_fold","time_days","horizon_outcome","IPCW"))
pool <- rd("pooled_metrics",c("model","seed_offset","time_days","scope","n","n_known",
  "n_cases","n_controls","n_unknown","effective_n","mean_IPCW_predicted_risk",
  "intercept_status","slope_status","curve_status",ms))
s <- rd("seed_summary",c("model","time_days","metric","n_seeds","n_valid_seeds",
  "seed_mean","seed_SD","seed_min","seed_max"))
sup <- rd("censoring_support",c("outer_fold","time_days","n_train","n_eval",
  "cases","controls","censored_before_or_at_t","G_training_t","effective_n","supported"))
pa <- rd("prediction_audit",c("model","seed_offset","n_patients","n_events",
  "cohort_alignment","fold_alignment","probabilities_valid","survival_monotone"))
ba <- rd("Brier_reproduction_audit",c("model","seed_offset","time_days","passed"))
ua <- ru("calibration_reproduction_audit",
  c("model","seed_offset","time_days","metric","calculated","reference","passed"))
se <- ru("seed_specific_confidence_intervals",
  c("model","seed_offset","metric","estimate","status"))
ci_cols <- c("model","metric","estimate","bootstrap_SE","lower_95","upper_95",
  "n_requested","n_valid","valid_fraction","status")
ci <- ru("model_confidence_intervals",ci_cols)
t5_paths <- list.files(file.path(results_dir,"manuscript","Table05"),
  pattern="^Table05_All_Model_Intervals[.]csv$",recursive=TRUE,full.names=TRUE)
if (!length(t5_paths)) stop("Run Script 21E first.")
t5 <- read_input(sort(t5_paths,decreasing=TRUE)[1],ci_cols)
ref <- read_input(file.path(results_dir,"TCGA_KIRC_clinical_ridge_cox_out_of_fold_predictions.csv"),
  c("patient_id","PFI_time_days","PFI_event","outer_fold"))
c0 <- setNames(cfg$value,cfg$setting); c1 <- setNames(ucfg$value,ucfg$setting)
stopifnot(!anyDuplicated(cfg$setting),!anyDuplicated(ucfg$setting),
  as.integer(c0["n_patients"])==529L,as.integer(c0["n_events"])==159L,
  as.integer(c0["outer_folds"])==5L,c0["horizons_days"]=="365;1095;1825",
  as.integer(c1["patients"])==529L,as.integer(c1["events"])==159L,
  as.integer(c1["folds"])==5L,as.integer(c1["B"])==2000L,
  as.integer(c1["B_cal"])==1000L,as.numeric(c1["confidence_level"])==0.95)

# 3. AUDIT COHORT, HORIZONS, CENSORING AND PREDICTIONS ---------------------------
stopifnot(nrow(ref)==529L,!anyDuplicated(ref$patient_id),sum(ref$PFI_event)==159L,
  all(ref$PFI_event %in% 0:1),all(ref$outer_fold %in% 1:5),
  all(is.finite(ref$PFI_time_days)&ref$PFI_time_days>0),
  nrow(w)==1587L,!anyDuplicated(key(w,c("patient_id","time_days"))),
  setequal(w$time_days,horizons),setequal(w$patient_id,ref$patient_id),
  all(is.finite(w$IPCW)&w$IPCW>=0),all(is.na(w$horizon_outcome)==(w$IPCW==0)),
  nrow(p)==30153L,setequal(p$model,ids),setequal(p$time_days,horizons),
  !anyDuplicated(key(p,c("model","seed_offset","time_days","patient_id"))),
  nrow(pool)==57L,all(pool$scope=="pooled"),
  !anyDuplicated(key(pool,c("model","seed_offset","time_days"))),
  all(pool$intercept_status=="ok"),all(pool$slope_status=="ok"),all(pool$curve_status=="ok"),
  nrow(s)==396L,!anyDuplicated(key(s,c("model","time_days","metric"))),
  nrow(sup)==15L,!anyDuplicated(key(sup,c("outer_fold","time_days"))),all(sup$supported),
  all(sup$G_training_t>=as.numeric(c0["min_training_G"])),
  nrow(pa)==19L,!anyDuplicated(key(pa,c("model","seed_offset"))),
  all(pa$n_patients==529L),all(pa$n_events==159L),
  all(pa$cohort_alignment&pa$fold_alignment&pa$probabilities_valid&pa$survival_monotone),
  nrow(ba)==57L,!anyDuplicated(key(ba,c("model","seed_offset","time_days"))),all(ba$passed),
  nrow(ua)==228L,!anyDuplicated(key(ua,c("model","seed_offset","time_days","metric"))),
  all(ua$passed))
stopifnot(all(is.finite(p$predicted_risk)&p$predicted_risk>=0&p$predicted_risk<=1))
near(p$predicted_risk+p$predicted_survival,rep(1,nrow(p)))
j <- match(p$patient_id,ref$patient_id); stopifnot(!anyNA(j))
for (nm in c("PFI_time_days","PFI_event","outer_fold")) near(p[[nm]],ref[[nm]][j])
j <- match(key(p,c("patient_id","time_days")),key(w,c("patient_id","time_days")))
stopifnot(!anyNA(j),all(p$outer_fold==w$outer_fold[j]),
  identical(is.na(p$horizon_outcome),is.na(w$horizon_outcome[j])))
near(p$IPCW,w$IPCW[j])
kn <- p$IPCW>0
near(p$horizon_outcome[kn],w$horizon_outcome[j][kn])
expected <- ifelse(p$PFI_time_days>p$time_days,0,
  ifelse(p$PFI_event==1,1,NA_real_))
stopifnot(identical(is.na(expected),is.na(p$horizon_outcome)))
near(expected[kn],p$horizon_outcome[kn])
bc <- numeric(nrow(p))
bc[kn] <- p$IPCW[kn]*(p$horizon_outcome[kn]-p$predicted_risk[kn])^2
near(bc,p$Brier_contribution)

# 4. REPRODUCE POOLED DIAGNOSTICS FROM PATIENT-LEVEL RESULTS ----------------------
patient_audit <- list(); horizon_support <- list()
for (t in horizons) {
  x <- w[w$time_days==t,]; k <- x$IPCW>0
  stopifnot(nrow(x)==529L,setequal(x$patient_id,ref$patient_id))
  for (f in 1:5) {
    a <- x[x$outer_fold==f,]; b <- sup[sup$outer_fold==f&sup$time_days==t,]
    stopifnot(nrow(b)==1L,b$n_eval==nrow(a),b$n_train==529L-nrow(a),
      b$cases==sum(a$horizon_outcome==1,na.rm=TRUE),
      b$controls==sum(a$horizon_outcome==0,na.rm=TRUE),
      b$censored_before_or_at_t==sum(a$IPCW==0))
    near(b$effective_n,sum(a$IPCW)^2/sum(a$IPCW^2))
  }
  horizon_support[[length(horizon_support)+1L]] <- data.frame(time_days=t,n=529L,
    n_known=sum(k),cases=sum(x$horizon_outcome==1,na.rm=TRUE),
    controls=sum(x$horizon_outcome==0,na.rm=TRUE),n_unknown=sum(!k),
    effective_n=sum(x$IPCW)^2/sum(x$IPCW^2),
    observed_IPCW_risk=weighted.mean(x$horizon_outcome[k],x$IPCW[k]))
}
horizon_support <- do.call(rbind,horizon_support)
for (id in ids) {
  offs <- if (id %in% ids[8:11]) c(0,100000,200000) else 0
  for (t in horizons) {
    v <- pool[pool$model==id&pool$time_days==t,]
    stopifnot(nrow(v)==length(offs),setequal(v$seed_offset,offs))
    for (o in offs) {
      x <- p[p$model==id&p$time_days==t&p$seed_offset==o,]
      z <- v[v$seed_offset==o,]; k <- x$IPCW>0
      stopifnot(nrow(x)==529L,setequal(x$patient_id,ref$patient_id),
        z$n==529L,z$n_known==sum(k),z$n_unknown==sum(!k),
        z$n_cases==sum(x$horizon_outcome==1,na.rm=TRUE),
        z$n_controls==sum(x$horizon_outcome==0,na.rm=TRUE))
      obs <- weighted.mean(x$horizon_outcome[k],x$IPCW[k])
      pr <- mean(x$predicted_risk); wp <- weighted.mean(x$predicted_risk[k],x$IPCW[k])
      r <- range(x$predicted_risk[k])
      calc <- c(mean_predicted_risk=pr,observed_IPCW_risk=obs,
        mean_IPCW_predicted_risk=wp,risk_gap_IPCW_minus_mean_prediction=obs-pr,
        weighted_risk_gap=obs-wp,Brier=mean(x$Brier_contribution),
        effective_n=sum(x$IPCW)^2/sum(x$IPCW^2),
        ICI_supported_fraction=mean(x$predicted_risk>=r[1]&x$predicted_risk<=r[2]))
      saved <- unlist(z[names(calc)],use.names=FALSE); near(unname(calc),saved)
      stopifnot(nrow(ba[ba$model==id&ba$time_days==t&ba$seed_offset==o,])==1L,
        nrow(pa[pa$model==id&pa$seed_offset==o,])==1L)
      for (m in names(ci_map)) {
        name <- unname(ci_map[m]); metric <- paste0(m,"_",t/365,"yr")
        u <- ua[ua$model==id&ua$seed_offset==o&ua$time_days==t&ua$metric==m,]
        zci <- se[se$model==id&se$seed_offset==o&se$metric==metric,]
        stopifnot(nrow(u)==1L,nrow(zci)==1L,zci$status=="ok")
        near(c(u$calculated,u$reference,zci$estimate),rep(z[[name]],3))
      }
      patient_audit[[length(patient_audit)+1L]] <- data.frame(model=id,seed_offset=o,
        time_days=t,n_patients=nrow(x),max_abs_difference=max(abs(calc-saved)),passed=TRUE)
    }
  }
  cat("Verified patient-level pooled diagnostics:",id,"\n")
}
patient_audit <- do.call(rbind,patient_audit)
stopifnot(nrow(patient_audit)==57L)

# 5. RECONCILE ALL 396 SEED SUMMARIES AND 132 CONFIDENCE INTERVALS ---------------
long <- list(); cinc <- list()
for (id in ids) for (t in horizons) {
  x <- pool[pool$model==id&pool$time_days==t,]
  n <- if (id %in% ids[8:11]) 3L else 1L
  for (m in ms) {
    z <- s[s$model==id&s$time_days==t&s$metric==m,]
    v <- x[[m]]
    stopifnot(nrow(z)==1L,length(v)==n,z$n_seeds==n,z$n_valid_seeds==n,
      all(is.finite(v)))
    near(c(mean(v),min(v),max(v)),c(z$seed_mean,z$seed_min,z$seed_max))
    if (n==3L) near(sd(v),z$seed_SD) else stopifnot(is.na(z$seed_SD))
    long[[length(long)+1L]] <- z
  }
  for (m in names(ci_map)) {
    metric <- paste0(m,"_",t/365,"yr")
    a <- ci[ci$model==id&ci$metric==metric,]
    b <- t5[t5$model==id&t5$metric==metric,]
    N <- if (startsWith(m,"calibration_")) 1000L else 2000L
    stopifnot(nrow(a)==1L,nrow(b)==1L,a$status=="ok",b$status=="ok",
      a$n_requested==N,a$n_valid==N,a$valid_fraction==1,
      b$n_requested==N,b$n_valid==N,b$valid_fraction==1,a$lower_95<=a$upper_95)
    nums <- c("estimate","bootstrap_SE","lower_95","upper_95")
    near(unlist(a[nums]),unlist(b[nums]))
    est <- mean(x[[unname(ci_map[m])]])
    near(est,a$estimate)
    cinc[[length(cinc)+1L]] <- data.frame(model=id,time_days=t,metric=m,n_seeds=n,
      estimate=a$estimate,bootstrap_SE=a$bootstrap_SE,lower_95=a$lower_95,
      upper_95=a$upper_95,n_requested=N,n_valid=N,point_from_S15=est,
      abs_difference=abs(est-a$estimate),table05_match=TRUE)
  }
}
long <- do.call(rbind,long); rownames(long) <- NULL
cinc <- do.call(rbind,cinc); rownames(cinc) <- NULL
stopifnot(nrow(long)==396L,nrow(cinc)==132L,all(cinc$table05_match))

# 6. CONSTRUCT TABLE 6 AND COMPANION INTERVAL TABLE ------------------------------
main <- data.frame(model=rep(ids,times=3),code=rep(codes,times=3),
  label=rep(labels,times=3),time_days=rep(horizons,each=11),
  n_seeds=rep(c(rep(1L,7),rep(3L,4)),times=3))
for (m in ms) {
  z <- long[long$metric==m,]
  j <- match(key(main,c("model","time_days")),key(z,c("model","time_days")))
  stopifnot(!anyNA(j)); main[[m]] <- z$seed_mean[j]
}
wide <- main[c("model","code","label","time_days","n_seeds")]
for (m in names(ci_map)) {
  z <- cinc[cinc$metric==m,]
  j <- match(key(wide,c("model","time_days")),key(z,c("model","time_days")))
  stopifnot(!anyNA(j))
  wide[[m]] <- sprintf("%.3f [%.3f, %.3f]",z$estimate[j],z$lower_95[j],z$upper_95[j])
}
stopifnot(nrow(main)==33L,nrow(wide)==33L,!anyNA(main),!anyNA(wide))
# ICI is a descriptive, supported-risk spline diagnostic; no bootstrap CI exists.

# 7. LATEX TABLES (BOOKTABS REQUIRED) -------------------------------------------
E <- paste0(" ",intToUtf8(c(92,92)))
f <- function(x) sprintf("%.3f",x)
header <- function(caption,label,cols) c("\\begin{table}[htbp]","\\centering",
  paste0("\\caption{",caption,"}"),paste0("\\label{",label,"}"),
  "\\begingroup\\scriptsize","\\setlength{\\tabcolsep}{3pt}",
  paste0("\\begin{tabular}{",cols,"}"),"\\toprule")
end <- function(note) c("\\bottomrule","\\end{tabular}","\\endgroup",
  "\\par\\smallskip","\\begin{minipage}{0.98\\linewidth}","\\footnotesize",
  note,"\\end{minipage}","\\end{table}")
tex <- c(header("Pooled out-of-fold calibration and predictive reliability.",
  "tab:calibration_reliability","llccccc"),
  paste0("ID & Model & Brier & Risk gap & Intercept & Slope & ICI (support)",E))
tex_ci <- c(header("Conditional percentile intervals for calibration diagnostics.",
  "tab:supp_calibration_intervals","lcccc"),
  paste0("ID & Brier & Risk gap & Intercept & Slope",E))
for (t in horizons) {
  x <- main[main$time_days==t,]; y <- wide[wide$time_days==t,]
  tex <- c(tex,"\\midrule",paste0("\\multicolumn{7}{l}{\\textbf{",t/365,
    "-year horizon}}",E),paste0(x$code," & ",x$label," & ",f(x$Brier)," & ",
    f(x$risk_gap_IPCW_minus_mean_prediction)," & ",f(x$calibration_intercept)," & ",
    f(x$calibration_slope)," & ",f(x$ICI)," (",sprintf("%.1f",100*x$ICI_supported_fraction),
    "\\%)",E))
  tex_ci <- c(tex_ci,"\\midrule",paste0("\\multicolumn{5}{l}{\\textbf{",t/365,
    "-year horizon}}",E),paste0(y$code," & ",y$Brier," & ",y$risk_gap," & ",
    y$calibration_intercept," & ",y$calibration_slope,E))
}
tex <- c(tex,end(c(
  "Brier scores are pooled patient-weighted IPCW estimates, not outer-fold macro averages.",
  "Risk gap is normalized IPCW observed risk minus the unweighted mean predicted risk;",
  "ideal gap and intercept are zero, ideal slope is one; smaller Brier and ICI are better.",
  "ICI is apparent spline-based calibration error over the supported prediction range;",
  "parentheses show the percentage of patients in that range (seed averages for 14A--14D).",
  "Models 14A--14D are averages of three fixed-seed metrics, not prediction ensembles.",
  "No recalibration or external validation; ICI has no bootstrap interval.")))
tex_ci <- c(tex_ci,end(c(
  "Model IDs follow Table~\\ref{tab:calibration_reliability}.",
  "Pointwise 95\\% conditional percentile intervals use 2,000 paired patient bootstrap replicates",
  "for Brier and risk gap, and 1,000 for calibration intercept and slope.",
  "Fixed outer folds, fitted models, censoring weights and seed metrics; no retraining",
  "or multiplicity adjustment. ICI is omitted because no interval was estimated.")))

# 8. SAVE OUTPUTS --------------------------------------------------------------
output_dir <- file.path(results_dir,"manuscript","Table06",format(Sys.time(),"%Y%m%d_%H%M%S"))
if (dir.exists(output_dir)) stop("Output directory already exists; run again.")
dir.create(output_dir,recursive=TRUE)
save_csv <- function(x,name) write.csv(x,file.path(output_dir,paste0(name,".csv")),
  row.names=FALSE,na="")
save_csv(main,"Table06_Calibration_and_Predictive_Reliability")
save_csv(long,"Table06_Calibration_Metrics_Long")
save_csv(pool,"Table06_Seed_Pooled_Metrics")
save_csv(cinc,"Table06_Calibration_Confidence_Intervals")
save_csv(patient_audit,"Table06_Patient_Reproduction_Audit")
save_csv(horizon_support,"Table06_Horizon_Support")
save_csv(data.frame(file=basename(paths),md5=unname(tools::md5sum(paths))),"Table06_Input_Manifest")
writeLines(tex,file.path(output_dir,"Table06_Calibration_and_Predictive_Reliability.tex"))
writeLines(tex_ci,file.path(output_dir,"Table06_Calibration_Confidence_Intervals.tex"))
writeLines(capture.output(sessionInfo()),file.path(output_dir,"Table06_sessionInfo.txt"))
cat("\nHORIZON SUPPORT\n"); print(horizon_support,row.names=FALSE)
cat("\nTABLE 6 -- MAIN RESULTS\n")
print(main[c("code","time_days","Brier","risk_gap_IPCW_minus_mean_prediction",
 "calibration_intercept","calibration_slope","ICI","ICI_supported_fraction")],row.names=FALSE)
cat("\nVerified:",nrow(patient_audit),"model-seed-horizon patient audits;",
 nrow(long),"seed summaries;",nrow(cinc),"confidence intervals.\n")
cat("Results saved in:\n",normalizePath(output_dir,winslash="/"),"\n")
cat("\nGenerated files:\n"); print(list.files(output_dir))
cat("\n============================================================\n")
cat("SCRIPT 21F COMPLETED SUCCESSFULLY\n")
cat("============================================================\n")
