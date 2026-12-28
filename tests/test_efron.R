# Run from package root. Executes the original Script 12 numerical self-test
# on four synthetic observations; no model fit or patient data is loaded.
library(torch)
stopifnot(torch_is_installed())
script <- "scripts/models/12_TCGA_KIRC_transformer_ablation_studies.R"
env <- new.env(parent=globalenv())
wanted <- c("efron_design","cox_loss","test_efron_loss")
found <- character()
for(e in parse(script, keep.source=FALSE)) {
  if(is.call(e) && identical(e[[1]],as.name("<-")) && is.symbol(e[[2]]) &&
     as.character(e[[2]]) %in% wanted) {
    eval(e,env); found <- c(found,as.character(e[[2]]))
  }
}
stopifnot(setequal(found,wanted))
env$test_efron_loss()
