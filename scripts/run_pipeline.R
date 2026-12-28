#!/usr/bin/env Rscript
# Plan-first dispatcher. All execution requires --execute and a separate analysis root.
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1L], "--")) stop("Missing value: ", flag)
  args[i + 1L]
}
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Run using Rscript, not source().")
pkg <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg), winslash = "/")))
m <- read.csv(file.path(pkg,"config","script_manifest.csv"), colClasses="character",
              stringsAsFactors=FALSE)
upstream <- c("01","02","03","04","05","06","07","08","09A","09A2","09A3")
modeling <- c("10A","10B","10C","10D","10E","11","12","13","14")
evaluation <- c("15","16","17","20")
tables <- c("21A","21B","21C","21D","21E","21F")
profiles <- list(upstream=upstream, preprocessing=sprintf("%02d",2:8),
                 temporal=c("09A","09A2","09A3"), modeling=modeling,
                 evaluation=evaluation, tables=tables,
                 internal=c(modeling,evaluation,tables),
                 full=c(upstream,modeling,evaluation,tables))
if ("--help" %in% args) {
  cat("Rscript scripts/run_pipeline.R --profile internal [--root ANALYSIS_COPY --execute]\n",
      "Profiles: upstream, preprocessing, temporal, modeling, evaluation, tables, internal, full.\n",
      "Use --stage ID for one stage. --allow-network permits download/network stages.\n",
      "Optional external feasibility: --allow-optional; not part of the main study.\n",
      "Full replay execution additionally requires --allow-full-replay.\n",sep="")
  quit(save="no")
}
profile <- get_arg("--profile","internal")
stage <- get_arg("--stage")
if (is.null(stage)) {
  if (!profile %in% names(profiles)) stop("Unknown profile: ",profile)
  stage <- profiles[[profile]]
}
if (any(!stage %in% m$stage)) stop("Unknown stage: ",paste(setdiff(stage,m$stage),collapse=", "))
selected <- m[match(stage,m$stage),]
print(selected[c("stage","group","status","file")],row.names=FALSE)
if (!"--execute" %in% args) {
  cat("\nPLAN ONLY. No analyses run. Add --root ANALYSIS_COPY --execute after review.\n")
  quit(save="no")
}
if (any(selected$status %in% c("superseded","archived_byte_exact_consolidation_only")))
  stop("Historical or byte-pinned archival stage disabled in dispatcher.")
if (any(selected$group == "external_feasibility") && !"--allow-optional" %in% args)
  stop("External feasibility requires --allow-optional; does not establish external validation.")
if (any(stage %in% c("01","03","09A2","09A3")) ||
    any(selected$group == "external_feasibility")) {
  if (!"--allow-network" %in% args) stop("Network/data acquisition may occur. Review inputs, access rights and use --allow-network.")
}
if (identical(stage, profiles$full) && !"--allow-full-replay" %in% args)
  stop("Full run is unverified. Validate staged runs first; then explicitly allow full replay.")
root <- get_arg("--root")
if (is.null(root)) stop("--root must point to a separate working copy of the original analysis, or a new empty directory.")
root <- normalizePath(root,winslash="/",mustWork=TRUE)
if (!dir.exists(root) || identical(root,pkg)) stop("Use a separate analysis directory.")
if (identical(stage[1],"01")) {
  dir.create(file.path(root,"data"),recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(root,"results"),recursive=TRUE,showWarnings=FALSE)
} else if (!dir.exists(file.path(root,"data")) || !dir.exists(file.path(root,"results"))) {
  stop("Expected existing data/ and results/ within the analysis copy.")
}
Sys.setenv(TCGA_KIRC_PROJECT_ROOT=root,
           TCGA_KIRC_SCRIPT12=file.path(pkg,m$file[match("12",m$stage)]))
log_dir <- file.path(root,"results","software_release_logs",
                    format(Sys.time(),"%Y%m%d-%H%M%S"))
if (!dir.create(log_dir,recursive=TRUE)) stop("Unable to create distinct run log directory.")
capture.output(sessionInfo(),file=file.path(log_dir,"launcher_sessionInfo.txt"))
rscript <- file.path(R.home("bin"),if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
checked_inputs <- FALSE
for (i in seq_len(nrow(selected))) {
  if (selected$group[i] == "models" && !checked_inputs) {
    # Validate only after upstream stages, not before a fresh run.
    code <- new.env(parent=globalenv())
    sys.source(file.path(pkg,"tests","check_study_inputs.R"),envir=code)
    counts <- code$check_study_inputs(root)
    write.csv(counts,file.path(log_dir,"study_input_counts.csv"),row.names=FALSE)
    checked_inputs <- TRUE
  }
  file <- file.path(pkg,selected$file[i])
  logfile <- file.path(log_dir,paste0(selected$stage[i],".log"))
  parse(file=file)
  cat("Running",selected$stage[i],"; log:",logfile,"\n")
  status <- system2(rscript,c("--vanilla",shQuote(file)),stdout=logfile,stderr=logfile)
  if (status != 0L) stop("Stage ",selected$stage[i]," failed. Review ",logfile)
}
cat("Selected stages completed; review outputs and logs before interpreting.\n")
