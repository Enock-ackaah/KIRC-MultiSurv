# In RStudio setwd() to the extracted package root and source this script.
# Optional: Sys.setenv(TCGA_KIRC_PROJECT_ROOT = "PATH/TO/ANALYSIS_COPY")
# No network, no package installs, no patient-level output, no study model fitting.
local({
  root <- normalizePath(getwd(),winslash="/",mustWork=TRUE)
  stopifnot(file.exists(file.path(root,"config","script_manifest.csv")))
  out <- file.path(root,"validation_results",format(Sys.time(),"%Y%m%d-%H%M%S"))
  dir.create(out,recursive=TRUE)
  results <- list()
  check <- function(name,expr) {
    status <- tryCatch({force(expr); "PASS"},error=function(e){
      message("FAIL: ",name," — ",conditionMessage(e)); "FAIL"})
    results[[length(results)+1L]] <<- data.frame(test=name,status=status)
    cat(name,": ",status,"\n",sep="")
  }
  skip <- function(name) {
    results[[length(results)+1L]] <<- data.frame(test=name,status="NOT_RUN")
    cat(name,": NOT_RUN\n",sep="")
  }
  check("R syntax parsing", {
    paths <- c(list.files("scripts",pattern="\\.R$",recursive=TRUE,full.names=TRUE),
               list.files("tests",pattern="\\.R$",recursive=TRUE,full.names=TRUE),
               list.files("examples",pattern="\\.R$",recursive=TRUE,full.names=TRUE))
    stopifnot(length(paths)>0)
    for(p in paths) parse(file=p)
  })
  d <- read.csv("config/dependencies.csv",stringsAsFactors=FALSE,check.names=FALSE)
  d <- d[d$package!="R",,drop=FALSE]
  d$installed_version <- vapply(d$package,function(p) if(requireNamespace(p,quietly=TRUE))
    as.character(packageVersion(p)) else NA_character_,character(1))
  write.csv(d,file.path(out,"dependency_versions.csv"),row.names=FALSE)
  check("Required software dependencies",{
    required <- !grepl("^optional|^setup only",d$requirement,ignore.case=TRUE)
    stopifnot(!anyNA(d$installed_version[required]),
              packageVersion("glmnet") >= "5.0")
  })
  if (!requireNamespace("torch",quietly=TRUE)) {
    skip("Native torch backend");skip("Efron loss and gradient synthetic test")
  } else {
    check("Native torch backend",stopifnot(torch::torch_is_installed()))
    if(isTRUE(tryCatch(torch::torch_is_installed(),error=function(e) FALSE)))
      check("Efron loss and gradient synthetic test",sys.source("tests/test_efron.R",envir=new.env(parent=globalenv())))
    else skip("Efron loss and gradient synthetic test")
  }
  if(requireNamespace("survival",quietly=TRUE))
    check("Synthetic Cox baseline",sys.source("examples/synthetic_cox.R",envir=new.env(parent=globalenv())))
  else skip("Synthetic Cox baseline")
  check("Frozen aggregate reference files",{
    man <- read.csv("config/reference_manifest.csv")
    stopifnot(nrow(man)==8L,all(file.exists(file.path("reference_results",man$file))))
    if(requireNamespace("digest",quietly=TRUE))
      stopifnot(identical(unname(vapply(file.path("reference_results",man$file),
        function(p) digest::digest(p,algo="sha256",serialize=FALSE,file=TRUE),character(1))),man$sha256))
    else stop("digest not available for SHA-256 verification")
  })
  study <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT",unset="")
  if (nzchar(study)) {
    check("Original study inputs and nested CV",{
      code <- new.env(parent=globalenv())
      sys.source("tests/check_study_inputs.R",envir=code)
      counts <- code$check_study_inputs(study)
      write.csv(counts,file.path(out,"study_input_counts.csv"),row.names=FALSE)
    })
  } else skip("Original study inputs and nested CV")
  skip("Complete model reproduction")
  skip("Regenerated publication table comparison")
  report <- do.call(rbind,results)
  write.csv(report,file.path(out,"validation_status.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  cat("\nValidation summary (NOT_RUN is not a pass):\n");print(report,row.names=FALSE)
  cat("\nReport directory:",out,"\n")
  if(any(report$status=="FAIL")) stop("At least one validation failed; resolve before release.")
})
