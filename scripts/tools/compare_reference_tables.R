# Run from package root after explicit regeneration of all six main tables.
# Copy the eight newly generated aggregate CSVs from that specific run to one
# reviewed directory. Never select unrelated latest files from mixed runs.
args <- commandArgs(TRUE)
i <- match("--actual-dir",args)
if (is.na(i) || i==length(args)) stop("Use --actual-dir DIRECTORY containing eight regenerated main CSVs.")
actual <- normalizePath(args[i+1],winslash="/",mustWork=TRUE)
stopifnot(actual!=normalizePath("reference_results",winslash="/",mustWork=TRUE))
man <- read.csv("config/reference_manifest.csv",stringsAsFactors=FALSE)
result <- lapply(man$file,function(f) {
  ref <- read.csv(file.path("reference_results",f),check.names=FALSE,stringsAsFactors=FALSE)
  p <- file.path(actual,f)
  if(!file.exists(p)) return(data.frame(file=f,status="MISSING",details="Regenerated file not found"))
  got <- read.csv(p,check.names=FALSE,stringsAsFactors=FALSE)
  cmp <- all.equal(ref,got,tolerance=1e-8,check.attributes=TRUE)
  data.frame(file=f,status=if(isTRUE(cmp))"MATCH" else "DIFFERENT",
             details=if(isTRUE(cmp))"" else paste(cmp,collapse="; "))
})
result <- do.call(rbind,result)
print(result,row.names=FALSE)
write.csv(result,file.path(actual,"reference_comparison.csv"),row.names=FALSE)
if(any(result$status!="MATCH")) stop("Investigate differences. Do not edit frozen reference values.")
