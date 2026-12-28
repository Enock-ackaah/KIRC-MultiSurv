# Report by default; install only when explicitly requested.
args <- commandArgs(TRUE)
cran <- c("survival","glmnet","ranger","torch","matrixStats","irlba","readxl",
          "httr","jsonlite","xml2","digest","curl","BiocManager")
bioc <- c("TCGAbiolinks","SummarizedExperiment")
optional <- c("zip","renv")
if ("--install" %in% args) {
  missing <- cran[!vapply(cran,requireNamespace,logical(1),quietly=TRUE)]
  if (requireNamespace("glmnet",quietly=TRUE) && packageVersion("glmnet") < "5.0")
    missing <- unique(c(missing,"glmnet"))
  if (length(missing)) install.packages(missing,repos="https://cloud.r-project.org")
}
if ("--bioconductor" %in% args) {
  if (!requireNamespace("BiocManager",quietly=TRUE)) stop("Install BiocManager first.")
  missing <- bioc[!vapply(bioc,requireNamespace,logical(1),quietly=TRUE)]
  if (length(missing)) BiocManager::install(missing,ask=FALSE,update=FALSE)
}
if ("--optional" %in% args) {
  missing <- optional[!vapply(optional,requireNamespace,logical(1),quietly=TRUE)]
  if (length(missing)) install.packages(missing,repos="https://cloud.r-project.org")
}
if ("--torch-backend" %in% args) {
  if (!requireNamespace("torch",quietly=TRUE)) stop("Install R torch first.")
  if (!torch::torch_is_installed()) torch::install_torch()
}
pkgs <- c(cran,bioc,optional)
versions <- vapply(pkgs,function(p) if(requireNamespace(p,quietly=TRUE))
 as.character(packageVersion(p)) else NA_character_,character(1))
print(data.frame(package=pkgs,version=unname(versions),
                 required=pkgs %in% c(cran,bioc)),row.names=FALSE)
if (requireNamespace("BiocManager",quietly=TRUE))
  cat("Bioconductor version:",as.character(BiocManager::version()),"\n")
if (requireNamespace("torch",quietly=TRUE))
  cat("Torch backend installed:",torch::torch_is_installed(),"\n")
if (anyNA(versions[c(cran,bioc)]) ||
    (!is.na(versions["glmnet"]) && packageVersion("glmnet") < "5.0"))
  stop("Missing required package or glmnet < 5.0; resolve before full analysis.")
if (!torch::torch_is_installed()) stop("Native torch backend not installed.")
print(sessionInfo())
cat("Dependency check complete; an exact original environment lock remains pending.\n")
