# ==============================================================================
# SCRIPT 22: FINAL MANUSCRIPT AND SUPPLEMENTARY MATERIALS CONSOLIDATION
# Enock Kumi Ackaah | TCGA-KIRC
# Copies only the exact verified publication assets; no model refitting.
# ==============================================================================
options(stringsAsFactors=FALSE)
root <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT",
  unset=getwd())
if (!dir.exists(root) && dir.exists(file.path(getwd(),"results"))) root <- getwd()
root <- normalizePath(root,winslash="/",mustWork=TRUE)
results_dir <- file.path(root,"results")
stopifnot(dir.exists(results_dir))
table_root <- Sys.getenv("TCGA_KIRC_TABLE_ROOT",file.path(results_dir,"manuscript"))
figure_dir <- Sys.getenv("TCGA_KIRC_FIGURE_DIR",file.path(root,"figures","main_figures"))
# Set TCGA_KIRC_FIGURE_DIR if the five downloaded PDFs are in another folder.
# The asset manifest pins the exact bytes that were independently verified.
assets <- read.csv(text="kind,file,destination,md5\ntable,Table01_Clinical_Coding_Audit.csv,reproducibility/table_audits/Table01_Clinical_Coding_Audit.csv,3a4fdee5ea88d3f7673f29c221ed0e4b\ntable,Table01_Input_Manifest.csv,reproducibility/table_audits/Table01_Input_Manifest.csv,d55447885c0986e9c31eb9f712f830c2\ntable,Table01_Patient_Characteristics.csv,main/data/Table01_Patient_Characteristics.csv,68ab0ff7470841c6a8db493e07047901\ntable,Table01_Patient_Characteristics.tex,main/tables/Table01_Patient_Characteristics.tex,ed38d374fe4d1f4f6e27b91fe2bb44b8\ntable,Table01_sessionInfo.txt,reproducibility/table_audits/Table01_sessionInfo.txt,368f98812f1b786374bb26ce84084fc1\ntable,Table02_All_Performance_Metrics.csv,supplementary/data/Table02_All_Performance_Metrics.csv,6781f0f2d4cbe3e028b31f82f43d05e3\ntable,Table02_Comparative_Model_Performance.csv,main/data/Table02_Comparative_Model_Performance.csv,7530bba9f8615225e94c53c1a13a947d\ntable,Table02_Comparative_Model_Performance.tex,main/tables/Table02_Comparative_Model_Performance.tex,2826e9371546c4a4b3a8e8327c67379b\ntable,Table02_Input_Manifest.csv,reproducibility/table_audits/Table02_Input_Manifest.csv,f5aa44336ee66bf362c19697022cc1c4\ntable,Table02_Outer_Fold_Counts.csv,reproducibility/table_audits/Table02_Outer_Fold_Counts.csv,10a5194812536450f69d6481825a1fd2\ntable,Table02_Outer_Fold_Metric_Audit.csv,reproducibility/table_audits/Table02_Outer_Fold_Metric_Audit.csv,0b3f51c72fb3afd9ec1508dec6e010b8\ntable,Table02_Performance_Mean_SD_Long.csv,supplementary/data/Table02_Performance_Mean_SD_Long.csv,8f684e5e6151d05c86f53433f4e4f749\ntable,Table02_sessionInfo.txt,reproducibility/table_audits/Table02_sessionInfo.txt,368f98812f1b786374bb26ce84084fc1\ntable,Table03_Ablation_Performance_Long.csv,supplementary/data/Table03_Ablation_Performance_Long.csv,0a078e7f7f2021f59cf45cf2a1056d6e\ntable,Table03_Ablation_Studies.csv,main/data/Table03_Ablation_Studies.csv,a4ac3521cc3f150a6537e75d9e7e75ee\ntable,Table03_Ablation_Studies.tex,main/tables/Table03_Ablation_Studies.tex,1fe35e68a0adf89f7ffcdd322f578b68\ntable,Table03_Input_Manifest.csv,reproducibility/table_audits/Table03_Input_Manifest.csv,b16953c57114a7352efb473e719a35b4\ntable,Table03_Outer_Fold_Metric_Audit.csv,reproducibility/table_audits/Table03_Outer_Fold_Metric_Audit.csv,c40501c6870e7f697117abe5062b6e5b\ntable,Table03_Paired_Full_Advantage.csv,supplementary/data/Table03_Paired_Full_Advantage.csv,83a1a9f81f9faf85c2ecf5dad654eb2d\ntable,Table03_sessionInfo.txt,reproducibility/table_audits/Table03_sessionInfo.txt,368f98812f1b786374bb26ce84084fc1\ntable,Table04_Architectural_Sensitivity.csv,main/data/Table04_Architectural_Sensitivity.csv,e3c3a73a214fe74ea59c1c51886fa00d\ntable,Table04_Architectural_Sensitivity_and_Robustness.tex,main/tables/Table04_Architectural_Sensitivity_and_Robustness.tex,3cca94ac712516677e226f63c307d0b6\ntable,Table04_Inner_Selection_Audit.csv,reproducibility/table_audits/Table04_Inner_Selection_Audit.csv,a1a67f12da273477c71501076b49b250\ntable,Table04_Input_Manifest.csv,reproducibility/table_audits/Table04_Input_Manifest.csv,797b2c8dee18f09be53b32e5d3f79a47\ntable,Table04_Paired_Sensitivity_Comparisons.csv,supplementary/data/Table04_Paired_Sensitivity_Comparisons.csv,e19dc753fdaf1435844f31f5bee19930\ntable,Table04_Seed_Fold_Audit.csv,reproducibility/table_audits/Table04_Seed_Fold_Audit.csv,ac92d322f1d0848749fc0690aa383136\ntable,Table04_Seed_Robustness.csv,main/data/Table04_Seed_Robustness.csv,41833502c68c5e0b86f1dcdfef9b701d\ntable,Table04_Seed_Robustness_Long.csv,supplementary/data/Table04_Seed_Robustness_Long.csv,d8715451052b2bfe034f7c13460f03a8\ntable,Table04_Sensitivity_Performance_Long.csv,supplementary/data/Table04_Sensitivity_Performance_Long.csv,a919779501d55577e96f00013f5040be\ntable,Table04_sessionInfo.txt,reproducibility/table_audits/Table04_sessionInfo.txt,368f98812f1b786374bb26ce84084fc1\ntable,Table05_All_Model_Intervals.csv,supplementary/data/Table05_All_Model_Intervals.csv,03dcebf903e856a3e4627adba2c67eb1\ntable,Table05_All_Paired_Intervals.csv,supplementary/data/Table05_All_Paired_Intervals.csv,e1807ef2e0234a08832c60c5cf8e5931\ntable,Table05_Analysis_Config.csv,reproducibility/table_audits/Table05_Analysis_Config.csv,f9a649b042ce8100211646a076002e4f\ntable,Table05_Bootstrap_Reproduction_Audit.csv,reproducibility/table_audits/Table05_Bootstrap_Reproduction_Audit.csv,06485407ce8671ceb75876abf61073b5\ntable,Table05_Input_Manifest.csv,reproducibility/table_audits/Table05_Input_Manifest.csv,049e11291ff3216bbf05b5188fd925ae\ntable,Table05_Model_Confidence_Intervals.csv,main/data/Table05_Model_Confidence_Intervals.csv,fd7bc9b6606340e4235bff2d1d7d53a9\ntable,Table05_Paired_Comparisons.csv,main/data/Table05_Paired_Comparisons.csv,90132ff7105c40805d78c92c30a3913d\ntable,Table05_Statistical_Uncertainty.tex,main/tables/Table05_Statistical_Uncertainty.tex,e1830626218abf3b4004b89348000e56\ntable,Table05_Table02_Consistency_Audit.csv,reproducibility/table_audits/Table05_Table02_Consistency_Audit.csv,498c6f30da8c9ea1839650391c518c85\ntable,Table05_sessionInfo.txt,reproducibility/table_audits/Table05_sessionInfo.txt,368f98812f1b786374bb26ce84084fc1\ntable,Table06_Calibration_Confidence_Intervals.csv,supplementary/data/Table06_Calibration_Confidence_Intervals.csv,1c0a331dd0d3572bc09816bd5ad69879\ntable,Table06_Calibration_Confidence_Intervals.tex,supplementary/tables/Table06_Calibration_Confidence_Intervals.tex,f43a2a033577495045dc7d1f44dc8986\ntable,Table06_Calibration_Metrics_Long.csv,supplementary/data/Table06_Calibration_Metrics_Long.csv,9cf1b9658ae54c9554da1f0cc316c024\ntable,Table06_Calibration_and_Predictive_Reliability.csv,main/data/Table06_Calibration_and_Predictive_Reliability.csv,12cb47d9c50efa6035a42383a3e2f6de\ntable,Table06_Calibration_and_Predictive_Reliability.tex,main/tables/Table06_Calibration_and_Predictive_Reliability.tex,e240f3b5d6e534fc8e484eb45eaa31b8\ntable,Table06_Horizon_Support.csv,supplementary/data/Table06_Horizon_Support.csv,c85329565a938f1d41c02f9fe03363b7\ntable,Table06_Input_Manifest.csv,reproducibility/table_audits/Table06_Input_Manifest.csv,7b2f71c765ce7e63770e04aafd5ab563\ntable,Table06_Patient_Reproduction_Audit.csv,reproducibility/table_audits/Table06_Patient_Reproduction_Audit.csv,1ba5f0e85ca4305d866d681c09526998\ntable,Table06_Seed_Pooled_Metrics.csv,supplementary/data/Table06_Seed_Pooled_Metrics.csv,3e0896aac1b677c5dbcfbbcf25d7fbea\ntable,Table06_sessionInfo.txt,reproducibility/table_audits/Table06_sessionInfo.txt,368f98812f1b786374bb26ce84084fc1\nfigure,Figure_01_Workflow.pdf,main/figures/Figure_01_Workflow.pdf,5c50b1fba5b72a15378fc054e032dc34\nfigure,Figure_02_Architecture.pdf,main/figures/Figure_02_Architecture.pdf,49770984c638dcb9c5e5c7db4130499d\nfigure,Figure_03_Statistical_Uncertainty.pdf,main/figures/Figure_03_Statistical_Uncertainty.pdf,199f022771710af3a3b6eaa56e88e241\nfigure,Figure_04_Predictive_Reliability.pdf,main/figures/Figure_04_Predictive_Reliability.pdf,8bbe3cb540aa00f4d8bd9c8ee2f67c3c\nfigure,Figure_05_Feature_Importance.pdf,main/figures/Figure_05_Feature_Importance.pdf,71eaf2d373f8aae32d1a45ffc60bd10b\nresult,TCGA_KIRC_transformer_ablation_paired_fold_advantage.pdf,supplementary/figures/TCGA_KIRC_transformer_ablation_paired_fold_advantage.pdf,074e40c88198cb0e53ca3450914444ba\nresult,TCGA_KIRC_transformer_sensitivity_residual_strength.pdf,supplementary/figures/TCGA_KIRC_transformer_sensitivity_residual_strength.pdf,f435379a2f2d8d7ea769c843604ef3b9\nresult,TCGA_KIRC_transformer_long_ablation_cross_fitted_Brier_curves.pdf,supplementary/figures/TCGA_KIRC_transformer_long_ablation_cross_fitted_Brier_curves.pdf,a700c17c17016ff2a6190895c0ed04c2\nresult,TCGA_KIRC_transformer_long_ablation_seed_robustness.pdf,supplementary/figures/TCGA_KIRC_transformer_long_ablation_seed_robustness.pdf,a809738c91e146e891b456984b287e15\nresult,TCGA_KIRC_statistical_uncertainty_model_confidence_intervals.pdf,supplementary/figures/TCGA_KIRC_statistical_uncertainty_model_confidence_intervals.pdf,810cead61fd8aa475d0b335c56bc9de0\nresult,TCGA_KIRC_statistical_uncertainty_paired_Brier_curves.pdf,supplementary/figures/TCGA_KIRC_statistical_uncertainty_paired_Brier_curves.pdf,4058860e3c781f3f55113c99b4b03dd2\nresult,TCGA_KIRC_survival_calibration_calibration_curves.pdf,supplementary/figures/TCGA_KIRC_survival_calibration_calibration_curves.pdf,b27b34e39155d7d50fdc458a770c1ddd\nresult,TCGA_KIRC_survival_calibration_calibration_metric_comparison.pdf,supplementary/figures/TCGA_KIRC_survival_calibration_calibration_metric_comparison.pdf,6b249d5f86e74abccf5bdce66944b134\nresult,TCGA_KIRC_survival_calibration_calibration_seed_robustness.pdf,supplementary/figures/TCGA_KIRC_survival_calibration_calibration_seed_robustness.pdf,e0ffb47158f6786567fca52db63d369c\nresult,TCGA_KIRC_survival_calibration_patient_seed_variability.pdf,supplementary/figures/TCGA_KIRC_survival_calibration_patient_seed_variability.pdf,d513243ffc37b460ebf481c37b504902\nresult,TCGA_KIRC_transformer_interpretability_attention_heatmap.pdf,supplementary/figures/TCGA_KIRC_transformer_interpretability_attention_heatmap.pdf,52a38b3cf911004b469be59ef26517c3\nresult,TCGA_KIRC_transformer_interpretability_importance_stability.pdf,supplementary/figures/TCGA_KIRC_transformer_interpretability_importance_stability.pdf,164b9c90c644555d2140de103631903a\nresult,TCGA_KIRC_transformer_interpretability_importance_summary.csv,supplementary/data/TCGA_KIRC_transformer_interpretability_importance_summary.csv,37ea8a0ed7486b42ba9867c61e964308\nresult,TCGA_KIRC_transformer_interpretability_importance_fold_seed.csv,supplementary/data/TCGA_KIRC_transformer_interpretability_importance_fold_seed.csv,9a9c463e24ec578ced47cf30b047118a\nresult,TCGA_KIRC_external_CPTAC_18D1_analysis_decision.csv,reproducibility/external_feasibility/TCGA_KIRC_external_CPTAC_18D1_analysis_decision.csv,48fbe9d014273f924277213cefe5c1c8\nresult,TCGA_KIRC_external_19A_eligibility_decision.csv,reproducibility/external_feasibility/TCGA_KIRC_external_19A_eligibility_decision.csv,c8b043a84a71b307853f5974ee1a72b8",check.names=FALSE)

stopifnot(nrow(assets)==71L,!anyDuplicated(assets$destination),
          sum(assets$kind=="table")==50L,sum(assets$kind=="figure")==5L)
md5 <- function(path) unname(tools::md5sum(path))
source_paths <- rep(NA_character_,nrow(assets))

# 1. Resolve each complete timestamped table output, never mixing stale runs.
for (i in 1:6) {
  tab <- sprintf("Table%02d",i)
  ii <- which(assets$kind=="table" & startsWith(assets$file,paste0(tab,"_")))
  parent <- file.path(table_root,tab)
  dirs <- unique(c(parent,if(dir.exists(parent)) list.dirs(parent,recursive=FALSE) else character(),
                   table_root))
  dirs <- sort(dirs[dir.exists(dirs)],decreasing=TRUE)
  good <- vapply(dirs,function(d) {
    pp <- file.path(d,assets$file[ii])
    all(file.exists(pp)) && identical(md5(pp),assets$md5[ii])
  },logical(1))
  if (!any(good)) stop("No complete byte-identical verified output found for ",tab,
    ". Restore the uploaded verified outputs together; do not combine runs.")
  source_paths[ii] <- file.path(dirs[which(good)[1]],assets$file[ii])
  cat("Verified complete bundle:",tab,"
")
}

# 2. Resolve main vector PDFs and existing aggregate diagnostics.
fig_dirs <- unique(c(figure_dir,file.path(root,"figures"),file.path(root,"main_figures"),
  file.path(root,"output","pdf","main_figures"),file.path(results_dir,"manuscript","main_figures")))
for (i in which(assets$kind!="table")) {
  dirs <- if (assets$kind[i]=="figure") fig_dirs else results_dir
  pp <- unique(file.path(dirs,assets$file[i]))
  pp <- pp[file.exists(pp)]
  ok <- if (length(pp)) md5(pp)==assets$md5[i] else logical()
  if (!any(ok)) stop("Missing or changed verified asset: ",assets$file[i],
    " (main figures: set TCGA_KIRC_FIGURE_DIR to extracted Figure_01...Figure_05 PDFs).")
  source_paths[i] <- pp[which(ok)[1]]
}
stopifnot(!anyNA(source_paths),identical(md5(source_paths),assets$md5))

# 3. Check the source hashes recorded by each verified table.
#    Missing upstream files are flagged; a checksum mismatch stops packaging.
audit <- list()
for (i in 1:6) {
  tab <- sprintf("Table%02d",i)
  j <- match(paste0(tab,"_Input_Manifest.csv"),assets$file)
  m <- read.csv(source_paths[j],check.names=FALSE)
  stopifnot(all(c("file","md5") %in% names(m)),!anyDuplicated(m$file))
  for (k in seq_len(nrow(m))) {
    candidates <- unique(c(file.path(results_dir,m$file[k]),
      file.path(root,"data","analysis",m$file[k]),
      source_paths[assets$file==m$file[k]]))
    candidates <- candidates[file.exists(candidates)]
    h <- if(length(candidates)) md5(candidates) else character()
    status <- if (!length(h)) "MISSING_LOCALLY" else if (any(h==m$md5[k])) "MATCH" else "MISMATCH"
    audit[[length(audit)+1L]] <- data.frame(table=tab,file=m$file[k],
      expected_md5=m$md5[k],status=status)
  }
}
audit <- do.call(rbind,audit)
stopifnot(nrow(audit)==72L)
if(any(audit$status=="MISMATCH")) {
  print(audit[audit$status=="MISMATCH",])
  stop("Upstream checksum mismatch. Resolve before packaging.")
}

# 4. Create a new dated results package; no overwrites.
output_dir <- file.path(results_dir,"manuscript","Publication_Consolidation",
  paste0("TCGA_KIRC_Publication_Results_",format(Sys.time(),"%Y%m%d_%H%M%S")))
if(dir.exists(output_dir)) stop("Output directory exists; rerun after one second.")
dir.create(output_dir,recursive=TRUE)
for(i in seq_len(nrow(assets))) {
  dst <- file.path(output_dir,assets$destination[i])
  dir.create(dirname(dst),recursive=TRUE,showWarnings=FALSE)
  stopifnot(file.copy(source_paths[i],dst,overwrite=FALSE),
            identical(md5(dst),assets$md5[i]))
}
write.csv(assets,file.path(output_dir,"Source_Asset_Manifest.csv"),row.names=FALSE)
write.csv(audit,file.path(output_dir,"reproducibility","Input_Source_Audit.csv"),row.names=FALSE)

# 5. Write Overleaf layout preview and integration fragments.
writeLines("\\documentclass[10pt]{article}\n\\usepackage[margin=0.8in]{geometry}\n\\usepackage{booktabs,graphicx}\n\\usepackage{pdfpages}\n\\usepackage[hidelinks]{hyperref}\n\\begin{document}\n\\section*{TCGA-KIRC results layout preview}\nThis document is a layout preview only, not the submission manuscript.\n\\clearpage\n\\input{main_results.tex}\n\\input{supplementary_results.tex}\n\\end{document}\n",file.path(output_dir,"results_preview.tex"),useBytes=TRUE)
writeLines("\\input{main/tables/Table01_Patient_Characteristics.tex}\n\\clearpage\n\\input{main/tables/Table02_Comparative_Model_Performance.tex}\n\\clearpage\n\\input{main/tables/Table03_Ablation_Studies.tex}\n\\clearpage\n\\input{main/tables/Table04_Architectural_Sensitivity_and_Robustness.tex}\n\\clearpage\n\\input{main/tables/Table05_Statistical_Uncertainty.tex}\n\\clearpage\n\\input{main/tables/Table06_Calibration_and_Predictive_Reliability.tex}\n\\clearpage\n\\clearpage\n\\begin{figure}[p]\n\\centering\n\\includegraphics[width=0.98\\textwidth,height=0.83\\textheight,keepaspectratio]{main/figures/Figure_01_Workflow.pdf}\n\\caption{Disease cohort construction, leakage-controlled preprocessing, nested cross-validation and statistical evaluation workflow.}\n\\label{fig:workflow}\n\\end{figure}\n\\clearpage\n\\begin{figure}[p]\n\\centering\n\\includegraphics[width=0.98\\textwidth,height=0.83\\textheight,keepaspectratio]{main/figures/Figure_02_Architecture.pdf}\n\\caption{Clinical-anchored multimodal transformer architecture used in the original model.}\n\\label{fig:architecture}\n\\end{figure}\n\\clearpage\n\\begin{figure}[p]\n\\centering\n\\includegraphics[width=0.98\\textwidth,height=0.83\\textheight,keepaspectratio]{main/figures/Figure_03_Statistical_Uncertainty.pdf}\n\\caption{Conditional paired bootstrap advantages in discrimination and integrated Brier score; positive values favor the candidate.}\n\\label{fig:statistical_uncertainty}\n\\end{figure}\n\\clearpage\n\\begin{figure}[p]\n\\centering\n\\includegraphics[width=0.98\\textwidth,height=0.83\\textheight,keepaspectratio]{main/figures/Figure_04_Predictive_Reliability.pdf}\n\\caption{Horizon-specific predictive reliability and calibration diagnostics for selected models.}\n\\label{fig:predictive_reliability}\n\\end{figure}\n\\clearpage\n\\begin{figure}[p]\n\\centering\n\\includegraphics[width=0.98\\textwidth,height=0.83\\textheight,keepaspectratio]{main/figures/Figure_05_Feature_Importance.pdf}\n\\caption{Grouped held-out permutation importance for the frozen unanchored transformer; changes in concordance and IBS are predictive diagnostics, not causal effects.}\n\\label{fig:feature_importance}\n\\end{figure}\n\\clearpage\n",file.path(output_dir,"main_results.tex"),useBytes=TRUE)
writeLines("\\clearpage\n\\section*{Supplementary results inventory}\n\\renewcommand{\\thetable}{S\\arabic{table}}\n\\setcounter{table}{0}\n\\input{supplementary/tables/Table06_Calibration_Confidence_Intervals.tex}\n\\clearpage\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_transformer_ablation_paired_fold_advantage.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_transformer_sensitivity_residual_strength.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_transformer_long_ablation_cross_fitted_Brier_curves.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_transformer_long_ablation_seed_robustness.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_statistical_uncertainty_model_confidence_intervals.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_statistical_uncertainty_paired_Brier_curves.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_survival_calibration_calibration_curves.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_survival_calibration_calibration_metric_comparison.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_survival_calibration_calibration_seed_robustness.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_survival_calibration_patient_seed_variability.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_transformer_interpretability_attention_heatmap.pdf}\n\\includepdf[pages=-,pagecommand={\\thispagestyle{plain}}]{supplementary/figures/TCGA_KIRC_transformer_interpretability_importance_stability.pdf}\n",file.path(output_dir,"supplementary_results.tex"),useBytes=TRUE)
writeLines("TCGA-KIRC | Script 22 | Publication RESULTS package\nAuthor: Enock Kumi Ackaah\n\nThis archive consolidates the already verified six main tables and five main\nfigures, a supplementary calibration interval table, other aggregate data,\n12 existing diagnostic PDFs, and reproducibility evidence.\n\nNo refitting, imputation, new outcomes, external inference or source mutation.\nThe manuscript text, bibliography, author declarations, and journal-specific\nsubmission files are not included: they must be assembled and reviewed next.\nThis is not a finalized submission-ready manuscript or a public software release.\n\nOVERLEAF:\n1. Extract/upload the package preserving its directory hierarchy.\n2. Set results_preview.tex as main document to check layout only.\n3. Use main_results.tex and supplementary_results.tex as integration aids.\n   Follow the journal instructions for separate tables/figures and supplement.\n4. Inspect all pages, captions, table widths and cross-references.\n   The supplementary diagnostic PDFs are an inventory for review, not a decision\n   that every PDF must be submitted. Some contain multiple pages.\n5. Keep reproducibility/ private until reviewing what the journal/repository needs.\n   No patient-level predictions, raw expression data, fitted model binaries,\n   external subject metadata or restricted data are copied here.\n\nSource_Asset_Manifest.csv pins the exact previously verified publication assets.\nInput_Source_Audit.csv records source MD5 checks (missing sources remain flagged).\nPublication_File_Manifest.csv hashes all staged files except itself.\nThe archive does not self-hash. Missing upstream inputs do not change prior\ntable results; restore and check them on the original research workstation.\n\nScientific safeguards:\n- 529 patients, 159 events, diagnosis-indexed progression-free interval.\n- Conditional bootstrap intervals use fixed held-out predictions; no refitting,\n  multiplicity adjustment or independent external validation.\n- Pooled horizon Brier and fold-macro estimates are distinct estimands.\n- Three fixed seed metrics are averaged, not ensembled predictions.\n- ICI is descriptive, restricted to supported risks, with no bootstrap interval.\n- Post-hoc analyses reuse outer folds; external validation remains blocked.\n",file.path(output_dir,"README.txt"),useBytes=TRUE)

# 6. Record computational environment and verify all staged output bytes.
writeLines(capture.output(sessionInfo()),file.path(output_dir,"reproducibility","Script22_sessionInfo.txt"))
files <- sort(list.files(output_dir,recursive=TRUE,full.names=FALSE))
ff <- file.path(output_dir,files)
manifest <- data.frame(file=files,size_bytes=file.info(ff)$size,md5=md5(ff))
write.csv(manifest,file.path(output_dir,"Publication_File_Manifest.csv"),row.names=FALSE)
stopifnot(identical(md5(ff),manifest$md5),
  sum(startsWith(files,"main/tables/"))==6L,
  sum(startsWith(files,"main/figures/"))==5L,
  sum(startsWith(files,"supplementary/figures/"))==12L)

# 7. Optional ZIP; the folder remains the canonical output if ZIP is unavailable.
zip_path <- paste0(output_dir,".zip")
if (requireNamespace("zip",quietly=TRUE)) {
  zip::zipr(zip_path,files=list.files(output_dir,recursive=TRUE),
            root=output_dir,include_directories=FALSE)
} else if (nzchar(Sys.which("zip"))) {
  local({
    old <- setwd(output_dir);on.exit(setwd(old))
    utils::zip(zip_path,list.files(".",recursive=TRUE),flags="-q")
  })
} else {
  cat("ZIP tool unavailable: use the verified output folder or compress it in Windows.
")
}
if (file.exists(zip_path)) {
  inventory <- utils::unzip(zip_path,list=TRUE)$Name
  stopifnot(setequal(inventory,list.files(output_dir,recursive=TRUE)))
  cat("ZIP archive:",zip_path,"
")
}
cat("
Upstream source audit:
");print(table(audit$status))
if(any(audit$status=="MISSING_LOCALLY")) cat("Restore missing upstream files on the research workstation.
")
cat("
Verified publication assets:",nrow(assets),"
")
cat("Main tables: 6 | Main figures: 5 | Supplementary diagnostic PDFs: 12
")
cat("Results saved in:
",normalizePath(output_dir,winslash="/"),"
")
cat("SCRIPT 22 COMPLETED -- RESULTS PACKAGE ASSEMBLED
")
cat("Final manuscript writing, layout, references, and submission review are still pending.
")
