# Read-only input validation; returns aggregate fold counts, never patient IDs.
# Requires the original authorized analysis copy. Does not train or prove leakage absence.
check_study_inputs <- function(root) {
  cohort_path <- file.path(root,"results","TCGA_KIRC_legacy_procurement_audit_529.csv")
  partition_path <- file.path(root,"data","experimental_design","TCGA_KIRC_nested_cv_partitions.rds")
  stopifnot(file.exists(cohort_path),file.exists(partition_path))
  cohort <- read.csv(cohort_path,check.names=FALSE,stringsAsFactors=FALSE)
  cols <- c("patient_id","PFI_time_days","PFI_event")
  stopifnot(all(cols %in% names(cohort)),nrow(cohort)==529L)
  ids <- as.character(cohort$patient_id)
  time <- as.numeric(cohort$PFI_time_days)
  event <- as.integer(cohort$PFI_event)
  stopifnot(!anyNA(ids),all(nzchar(ids)),!anyDuplicated(ids),
            all(is.finite(time)),all(time>0),!anyNA(event),
            all(event %in% 0:1),sum(event)==159L)
  folds <- readRDS(partition_path)
  stopifnot(length(folds)==5L)
  distinct <- function(x) !anyNA(x) && !anyDuplicated(x)
  test_all <- unlist(lapply(folds,function(f) as.character(f$test_ids)),use.names=FALSE)
  stopifnot(length(test_all)==529L,distinct(test_all),setequal(test_all,ids))
  model_root <- file.path(root,"data","multimodal_modeling")
  features <- c("age_z","gender_Male","stage_II","stage_III","stage_IV","grade_G2","grade_G3","grade_G4")
  check_split <- function(dir,expected) {
    p <- readRDS(file.path(dir,"modeling_predictors.rds"))
    y <- as.data.frame(readRDS(file.path(dir,"survival_outcomes.rds")))
    pid <- as.character(p$patient_ids)
    oid <- as.character(y$patient_id)
    stopifnot(distinct(pid),distinct(oid),setequal(pid,expected),setequal(oid,expected),
              all(cols %in% names(y)))
    for (nm in c("clinical","genomic_genes","genomic_PCA")) {
      X <- as.matrix(p[[nm]])
      stopifnot(nrow(X)==length(pid),all(is.finite(X)))
      if(!is.null(rownames(X)) && any(rownames(X)%in%pid))
        stopifnot(identical(as.character(rownames(X)),pid))
    }
    stopifnot(setequal(colnames(p$clinical),features), ncol(p$clinical)==8L,
              ncol(p$genomic_genes)==2000L,ncol(p$genomic_PCA)==50L,
              distinct(colnames(p$genomic_genes)),!is.null(colnames(p$genomic_genes)))
    y <- y[match(expected,oid),,drop=FALSE]
    ix <- match(expected,ids)
    stopifnot(!anyNA(ix),all(as.numeric(y$PFI_time_days)==time[ix]),
              all(as.integer(y$PFI_event)==event[ix]))
    colnames(p$genomic_genes)
  }
  counts <- list()
  check_pair <- function(k,part,train,eval) {
    dir <- file.path(model_root,paste0("outer_fold_",k),part)
    stopifnot(distinct(train),distinct(eval),!length(intersect(train,eval)))
    stopifnot(identical(check_split(file.path(dir,"training"),train),
                        check_split(file.path(dir,"evaluation"),eval)))
    data.frame(outer_fold=k,partition=part,n_train=length(train),
      n_eval=length(eval),train_events=sum(event[match(train,ids)]),
      eval_events=sum(event[match(eval,ids)]))
  }
  for (k in 1:5) {
    f <- folds[[k]]
    dev <- as.character(f$development_ids); test <- as.character(f$test_ids)
    stopifnot(distinct(dev),distinct(test),!length(intersect(dev,test)),
              setequal(c(dev,test),ids),length(f$inner_partitions)==5L)
    val_all <- unlist(lapply(f$inner_partitions,function(q) as.character(q$validation_ids)),
                      use.names=FALSE)
    stopifnot(distinct(val_all),setequal(val_all,dev))
    for(j in 1:5) {
      q <- f$inner_partitions[[j]]
      train <- as.character(q$train_ids); valid <- as.character(q$validation_ids)
      stopifnot(setequal(c(train,valid),dev),!length(intersect(c(train,valid),test)))
      counts[[length(counts)+1L]] <- check_pair(k,paste0("inner_fold_",j),train,valid)
    }
    counts[[length(counts)+1L]] <- check_pair(k,"outer_refit",dev,test)
  }
  result <- do.call(rbind,counts)
  stopifnot(nrow(result)==30L,sum(result$partition=="outer_refit")==5L,
            sum(result$eval_events[result$partition=="outer_refit"])==159L)
  result
}
