# Optional read-only provenance snapshot of authorized raw data.
# Run from the package root with TCGA_KIRC_PROJECT_ROOT set to a study copy.
# The resulting manifest may contain private filenames; keep it local.
root <- Sys.getenv("TCGA_KIRC_PROJECT_ROOT",unset="")
if(!nzchar(root)) stop("Set TCGA_KIRC_PROJECT_ROOT to your authorized study copy.")
root <- normalizePath(root,winslash="/",mustWork=TRUE)
raw <- file.path(root,"data","raw")
stopifnot(dir.exists(raw),requireNamespace("digest",quietly=TRUE))
files <- list.files(raw,recursive=TRUE,full.names=TRUE,all.files=FALSE)
files <- files[!dir.exists(files)]
stopifnot(length(files)>0)
manifest <- data.frame(file=substring(files,nchar(root)+2L),bytes=file.info(files)$size,
  sha256=vapply(files,function(f) digest::digest(f,algo="sha256",serialize=FALSE,file=TRUE),character(1)))
out <- file.path(root,"results",paste0("private_input_manifest_",format(Sys.time(),"%Y%m%d-%H%M%S"),".csv"))
dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE)
write.csv(manifest,out,row.names=FALSE)
cat("Private raw-data inventory written; review before sharing. Files:",nrow(manifest),"\n")
