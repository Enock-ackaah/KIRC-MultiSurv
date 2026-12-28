# ==============================================================================
# SCRIPT 18A: EXTERNAL COHORT ACQUISITION AND ELIGIBILITY AUDIT
# Candidate: NCI GDC CPTAC-3 kidney / clear cell renal cell carcinoma
# Development reference: TCGA-KIRC, 529 patients and 159 diagnosis-indexed PFI events.
# No fitting, tuning, external normalization, survival metric or PFI derivation.
# A different endpoint (OS, postsurgery DFS, treatment-indexed PFS) is NOT PFI.
#
# Sources:
# https://gdc.cancer.gov/about-data/publications/CPTAC-3_2019_1
# https://gdc.cancer.gov/about-data/publications/CPTAC-3_2023_1
# https://docs.gdc.cancer.gov/API/Users_Guide/Search_and_Retrieval/
# https://docs.gdc.cancer.gov/API/Users_Guide/Appendix_A_Available_Fields/
# https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/
# https://pmc.ncbi.nlm.nih.gov/articles/PMC6066282/ (TCGA-CDR PFI definition)
# ==============================================================================

# 1. Configuration ------------------------------------------------------------
rm(list=ls())
options(stringsAsFactors=FALSE,timeout=600)
project_root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(project_root))
setwd(project_root)
results_dir <- file.path(project_root,"results")
external_dir <- file.path(project_root,"data","external_validation","CPTAC_CCRCC")
raw_dir <- file.path(external_dir,"raw_metadata")
pilot_dir <- file.path(external_dir,"pilot_expression")
for (d in c(results_dir,external_dir,raw_dir,pilot_dir))
  dir.create(d,recursive=TRUE,showWarnings=FALSE)
prefix <- "TCGA_KIRC_external_CPTAC_"
for(p in c("httr","jsonlite")) {
  if(!requireNamespace(p,quietly=TRUE))
    stop("Missing or incompatible package. Run scripts/tools/install_dependencies.R first.")
  stopifnot(requireNamespace(p,quietly=TRUE))
}
api <- "https://api.gdc.cancer.gov"
project <- "CPTAC-3"
pilot_n <- 3L # only a few matched open-access RNA files, not the full cohort
offsets <- c(0L,100000L,200000L)
retrieved_at <- format(Sys.time(),tz="UTC",usetz=TRUE)
writeLines(c(retrieved_at,paste("Source:",api)),file.path(raw_dir,"retrieval_provenance.txt"))
write_result <- function(d,s) write.csv(d,
  file.path(results_dir,paste0(prefix,s,".csv")),row.names=FALSE,na="")
bind <- function(z,empty=NULL) {
  z <- Filter(function(x) !is.null(x) && nrow(x)>0,z)
  if(length(z)) do.call(rbind,z) else if(!is.null(empty)) empty else data.frame()
}
scalar <- function(x) {
  if(is.null(x)||length(x)!=1L||is.list(x)) return(NA_character_)
  trimws(as.character(x))
}
value <- function(x,n) scalar(x[[n]])
text_all <- function(x) {
  y <- unique(trimws(as.character(unlist(x,use.names=FALSE))))
  y <- y[!is.na(y)&nzchar(y)]
  if(length(y)) paste(y,collapse="; ") else NA_character_
}
lower <- function(x) tolower(trimws(as.character(x)))
known <- function(x) !is.na(x)&nzchar(trimws(x))&
  !lower(x)%in%c("not reported","unknown","not available","not applicable",
    "[not available]","[not applicable]","[unknown]","[discrepancy]","--","na","n/a")
number <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  y[!is.finite(y)] <- NA_real_
  y
}
atleast1 <- function(x) length(x)>0
filter_in <- function(field,values) list(op="in",content=list(
  field=field,value=as.list(as.character(values))))
filter_and <- function(...) list(op="and",content=list(...))

# 2. Frozen TCGA reference; no edits -----------------------------------------
ref_path <- file.path(results_dir,"TCGA_KIRC_legacy_procurement_audit_529.csv")
if(!file.exists(ref_path)) stop("Missing original TCGA frozen cohort: ",ref_path)
tcga <- read.csv(ref_path,check.names=FALSE)
stopifnot(nrow(tcga)==529L,!anyDuplicated(tcga$patient_id),
  !anyNA(tcga[,c("patient_id","PFI_time_days","PFI_event")]),
  all(tcga$PFI_time_days>0),all(tcga$PFI_event%in%0:1),sum(tcga$PFI_event)==159L)
cat("Frozen development reference: 529 patients; 159 events.\n")

# 3. GDC API metadata retrieval with complete pagination ----------------------
# Each page is preserved verbatim, along with its exact query. No hidden
# fallback from one dataset or specimen type to another.
get_json <- function(endpoint,body=NULL) {
  url <- paste0(api,endpoint)
  resp <- if(is.null(body)) httr::RETRY("GET",url,httr::timeout(180),times=4,
    terminate_on=c(400,401,403,404)) else httr::RETRY("POST",url,body=body,
    encode="json",httr::timeout(300),times=4,terminate_on=c(400,401,403,404))
  httr::stop_for_status(resp)
  txt <- httr::content(resp,as="text",encoding="UTF-8")
  list(text=txt,obj=jsonlite::fromJSON(txt,simplifyVector=FALSE))
}
query_all <- function(endpoint,filters,fields,expand=NULL,stem,id_field,page_size=150L) {
  start <- 0L; total <- NULL; out <- list(); qn <- 0L
  repeat {
    qn <- qn+1L
    body <- list(filters=filters,format="JSON",size=page_size,from=start,
      fields=paste(fields,collapse=","),sort=paste0(id_field,":asc"))
    if(!is.null(expand)) body$expand <- paste(expand,collapse=",")
    stem2 <- paste0(stem,"_page_",sprintf("%03d",qn))
    writeLines(jsonlite::toJSON(body,auto_unbox=TRUE,pretty=TRUE),
               file.path(raw_dir,paste0(stem2,"_query.json")),useBytes=TRUE)
    a <- get_json(endpoint,body)
    writeLines(a$text,file.path(raw_dir,paste0(stem2,"_response.json")),useBytes=TRUE)
    h <- a$obj$data$hits; p <- a$obj$data$pagination
    stopifnot(!is.null(p$total),!is.null(p$count),
      as.integer(p$count)==length(h))
    if(is.null(total)) total <- as.integer(p$total)
    stopifnot(as.integer(p$total)==total)
    out <- c(out,h)
    cat(stem,":",length(out),"/",total,"\n")
    if(length(out)==total) break
    if(length(h)==0L||length(out)>total) stop("Incomplete pagination: ",stem)
    start <- start+length(h)
  }
  ids <- vapply(out,value,character(1),n=id_field)
  stopifnot(length(out)==total,!anyNA(ids),!anyDuplicated(ids))
  out
}
case_filter <- filter_and(filter_in("project.project_id",project),
                          filter_in("primary_site","Kidney"))
case_fields <- c("case_id","submitter_id","primary_site","disease_type",
                 "index_date","project.project_id")
cat("\nRetrieving CPTAC-3 kidney cases and clinical records...\n")
cases <- query_all("/cases",case_filter,case_fields,
  expand=c("demographic","diagnoses","diagnoses.treatments","follow_ups","project"),
  stem="clinical",id_field="case_id")
if(!length(cases)) stop("No CPTAC-3 kidney cases returned. Inspect saved query.")
case_ids <- vapply(cases,value,character(1),n="case_id")
submitters <- vapply(cases,value,character(1),n="submitter_id")
stopifnot(!anyNA(submitters),!anyDuplicated(submitters),
  all(vapply(cases,function(h) identical(value(h$project,"project_id"),project),logical(1))))
# Compare identifiers as an initial overlap screen (not proof of no shared
# patients across institutions/publications).
overlap <- toupper(submitters)%in%toupper(tcga$patient_id)|grepl("^TCGA-",toupper(submitters))
case_tbl <- bind(lapply(cases,function(h) data.frame(
  case_id=value(h,"case_id"),patient_id=value(h,"submitter_id"),
  primary_site=text_all(h$primary_site),disease_type=text_all(h$disease_type),
  index_date=value(h,"index_date"),gender=value(h$demographic,"gender"),
  vital_status=value(h$demographic,"vital_status"),
  days_to_death=number(value(h$demographic,"days_to_death")),
  days_to_birth=number(value(h$demographic,"days_to_birth")),
  project_id=value(h$project,"project_id"),
  n_diagnoses=length(h$diagnoses),n_followups=length(h$follow_ups))))
case_tbl$possible_TCGA_ID_overlap <- overlap

# 4. Preserve diagnosis and follow-up records individually -------------------
# Do not pool measurements from different diagnoses or replace a missing
# event with "no event". Record raw strings and timing for later adjudication.
dx_fields <- c("diagnosis_id","submitter_id","primary_diagnosis","morphology",
  "classification_of_tumor","age_at_diagnosis","days_to_diagnosis",
  "ajcc_pathologic_stage","ajcc_clinical_stage","ajcc_staging_system_edition",
  "tumor_stage","tumor_grade","prior_malignancy","prior_treatment",
  "days_to_last_follow_up","days_to_last_known_disease_status",
  "last_known_disease_status","progression_or_recurrence","days_to_recurrence")
fu_fields <- c("follow_up_id","submitter_id","days_to_follow_up",
  "progression_or_recurrence","progression_or_recurrence_type",
  "days_to_recurrence","days_to_progression","disease_response",
  "disease_status","evidence_of_recurrence_type","last_known_disease_status",
  "days_to_last_known_disease_status","vital_status","days_to_death")
tx_fields <- c("treatment_id","submitter_id","treatment_type",
  "treatment_or_therapy","days_to_treatment_start","days_to_treatment_end")
flatten <- function(nodes,fields,h,diagnosis_id=NA_character_) {
  if(!length(nodes)) return(NULL)
  bind(lapply(nodes,function(d) {
    a <- as.data.frame(as.list(setNames(vapply(fields,function(n) value(d,n),
             character(1)),fields)),check.names=FALSE)
    cbind(data.frame(case_id=value(h,"case_id"),patient_id=value(h,"submitter_id"),
       parent_diagnosis_id=diagnosis_id),a)
  }))
}
empty_records <- function(fields) {
  as.data.frame(setNames(replicate(length(fields)+3L,character(),simplify=FALSE),
              c("case_id","patient_id","parent_diagnosis_id",fields)))
}
dx <- bind(lapply(cases,function(h) flatten(h$diagnoses,dx_fields,h)),
           empty_records(dx_fields))
fu <- bind(lapply(cases,function(h) flatten(h$follow_ups,fu_fields,h)),
           empty_records(fu_fields))
tx <- bind(lapply(cases,function(h) bind(lapply(h$diagnoses,function(d)
  flatten(d$treatments,tx_fields,h,value(d,"diagnosis_id"))))),empty_records(tx_fields))
# Histology screen: explicit clear cell renal diagnosis OR ICD-O morphology
# 8310/3 with the queried kidney site. No generic RCC or non-clear-cell proxy.
is_cc <- function(d) {
  p <- lower(d$primary_diagnosis); mo <- trimws(d$morphology)
  text_match <- !is.na(p)&grepl("clear[ -]*cell",p)&grepl("renal|kidney",p)&
    !grepl("non[ -]*clear|papillary|chromophobe",p)
  morph_match <- !is.na(mo)&mo=="8310/3"&
    (is.na(p)|!grepl("papillary|chromophobe|non[ -]*clear",p))
  text_match|morph_match
}
dx$ccRCC_candidate <- is_cc(dx)
write_result(case_tbl,"case_inventory")
write_result(dx,"diagnosis_records")
write_result(fu,"followup_records")
write_result(tx,"treatment_records")

# 5. Retrieve exact sample-to-aliquot hierarchy -------------------------------
# Link file associated_entities UUID to a unique biospecimen parent.
# A case-only linkage is insufficient to identify a primary RNA specimen.
cat("\nRetrieving exact CPTAC biospecimen hierarchy...\n")
bio <- query_all("/cases",case_filter,case_fields,
  expand=c("samples","samples.portions","samples.portions.analytes",
           "samples.portions.analytes.aliquots","project"),
  stem="biospecimen",id_field="case_id")
stopifnot(setequal(vapply(bio,value,character(1),n="case_id"),case_ids))
samples <- list(); entities <- list()
for(h in bio) for(s in h$samples) {
  cid <- value(h,"case_id"); sid <- value(s,"sample_id")
  if(is.na(sid)) next
  samples[[length(samples)+1L]] <- data.frame(case_id=cid,
    patient_id=value(h,"submitter_id"),sample_id=sid,
    sample_submitter_id=value(s,"submitter_id"),sample_type=value(s,"sample_type"),
    days_to_collection=number(value(s,"days_to_collection")),
    days_to_sample_procurement=number(value(s,"days_to_sample_procurement")),
    tissue_type=value(s,"tissue_type"),tumor_descriptor=value(s,"tumor_descriptor"))
  add_entity <- function(node,id_name,ty) {
    id <- value(node,id_name)
    if(!is.na(id)) entities[[length(entities)+1L]] <<- data.frame(entity_id=id,
      entity_type=ty,case_id=cid,sample_id=sid)
  }
  add_entity(s,"sample_id","sample")
  for(p in s$portions) {
    add_entity(p,"portion_id","portion")
    for(a in p$analytes) {
      add_entity(a,"analyte_id","analyte")
      for(l in a$aliquots) add_entity(l,"aliquot_id","aliquot")
    }
  }
}
samples <- unique(bind(samples))
entities <- unique(bind(entities))
if(!nrow(samples)||!nrow(entities)) stop("No sample hierarchy retrieved.")
stopifnot(!anyDuplicated(samples$sample_id))
write_result(samples,"biospecimen_inventory")
saveRDS(entities,file.path(external_dir,"CPTAC_entity_sample_map.rds"))

# 6. Inventory open-access harmonized RNA-seq quantification ------------------
# Query all kidney cases, then require exact associated-entity/sample linkage.
file_filters <- filter_and(filter_in("cases.project.project_id",project),
  filter_in("cases.primary_site","Kidney"),
  filter_in("data_category","Transcriptome Profiling"),
  filter_in("data_type","Gene Expression Quantification"),
  filter_in("experimental_strategy","RNA-Seq"),
  filter_in("analysis.workflow_type","STAR - Counts"),
  filter_in("access","open"))
cat("\nRetrieving open STAR Counts file manifest...\n")
files <- query_all("/files",file_filters,
  c("file_id","file_name","md5sum","file_size","access","state","data_type","data_format",
    "experimental_strategy","analysis.workflow_type","cases.case_id",
    "cases.submitter_id","associated_entities.entity_id","associated_entities.entity_type",
    "associated_entities.case_id","associated_entities.entity_submitter_id"),
  expand=NULL,stem="rna_files",id_field="file_id",page_size=200L)
if(!length(files)) stop("No open CPTAC kidney STAR Counts files returned.")
file_tbl <- bind(lapply(files,function(f) {
  cids <- unique(vapply(f$cases,value,character(1),n="case_id"))
  eids <- unique(vapply(f$associated_entities,value,character(1),n="entity_id"))
  ecids <- unique(vapply(f$associated_entities,value,character(1),n="case_id"))
  # Missing or unmapped entities are never silently disregarded.
  idx <- match(eids,entities$entity_id)
  matches <- entities[idx[!is.na(idx)],,drop=FALSE]
  ambiguous <- any(eids%in%entities$entity_id[duplicated(entities$entity_id)])
  sid <- unique(matches$sample_id); mcid <- unique(matches$case_id)
  linked <- length(cids)==1L&&!anyNA(cids)&&cids%in%case_ids&&
    length(eids)>0L&&!anyNA(eids)&&!anyNA(idx)&&!ambiguous&&length(sid)==1L&&
    length(mcid)==1L&&identical(mcid,cids)&&
    (length(ecids)==0L||all(is.na(ecids)|ecids==cids))
  sm <- if(linked) samples[match(sid,samples$sample_id),,drop=FALSE] else NULL
  data.frame(file_id=value(f,"file_id"),file_name=value(f,"file_name"),
    md5sum=value(f,"md5sum"),file_size=number(value(f,"file_size")),
    access=value(f,"access"),state=value(f,"state"),data_format=value(f,"data_format"),
    workflow=value(f$analysis,"workflow_type"),
    case_id=if(length(cids)==1L)cids else NA_character_,
    entity_count=length(eids),mapped_entity_count=sum(!is.na(idx)),
    exact_link=linked,sample_id=if(linked)sid else NA_character_,
    sample_type=if(linked)sm$sample_type else NA_character_,
    sample_submitter_id=if(linked)sm$sample_submitter_id else NA_character_)
}))
stopifnot(!anyDuplicated(file_tbl$file_id),all(file_tbl$access=="open"),
  all(file_tbl$workflow=="STAR - Counts"))
file_tbl$primary_tumor <- file_tbl$exact_link &
  !is.na(file_tbl$sample_type)&lower(file_tbl$sample_type)=="primary tumor"
write_result(file_tbl,"RNA_file_inventory")

# 7. Conservative patient-level eligibility screen ---------------------------
# No automatic selection among competing diagnoses, files or tumor segments.
# These are candidates only; the actual endpoint still requires adjudication.
screen <- bind(lapply(seq_len(nrow(case_tbl)),function(i) {
  z <- case_tbl[i,,drop=FALSE]
  d <- dx[dx$case_id==z$case_id,,drop=FALSE]
  cc <- d[d$ccRCC_candidate,,drop=FALSE]
  u <- fu[fu$case_id==z$case_id,,drop=FALSE]
  f <- file_tbl[!is.na(file_tbl$case_id)&file_tbl$case_id==z$case_id&
                  file_tbl$primary_tumor,,drop=FALSE]
  cc_unique <- nrow(cc)==1L&&nrow(d)==1L
  age <- if(cc_unique)number(cc$age_at_diagnosis) else NA_real_
  # Retain raw pathologic stage and grade labels; no proxy/automatic recoding.
  stage <- if(cc_unique)cc$ajcc_pathologic_stage else NA_character_
  grade <- if(cc_unique)cc$tumor_grade else NA_character_
  age_ok <- !is.na(age)&&age>0
  sex_ok <- known(z$gender)&&lower(z$gender)%in%c("male","female")
  stage_ok <- known(stage)&&grepl("^stage[ ]+(i|ii|iii|iv)([a-c])?$",lower(stage))
  grade_ok <- known(grade)&&grepl("^(g|grade[ ]*)?[1-4]$",lower(grade))
  any_yes <- any(lower(c(d$progression_or_recurrence,u$progression_or_recurrence))=="yes",
                  na.rm=TRUE)
  any_no <- any(lower(c(d$progression_or_recurrence,u$progression_or_recurrence))=="no",
                 na.rm=TRUE)
  timed <- number(c(d$days_to_recurrence,u$days_to_recurrence,u$days_to_progression))
  follow <- number(c(d$days_to_last_follow_up,d$days_to_last_known_disease_status,
                     u$days_to_follow_up,u$days_to_last_known_disease_status))
  exact_file <- nrow(f)==1L
  sid <- if(exact_file)f$sample_id else NA_character_
  sm <- samples[match(sid,samples$sample_id),,drop=FALSE]
  data.frame(case_id=z$case_id,patient_id=z$patient_id,
    possible_TCGA_ID_overlap=z$possible_TCGA_ID_overlap,
    n_diagnoses=nrow(d),n_ccRCC_diagnoses=nrow(cc),unique_ccRCC_diagnosis=cc_unique,
    diagnosis=text_all(cc$primary_diagnosis),morphology=text_all(cc$morphology),
    age_at_diagnosis_days=age,gender=z$gender,
    pathologic_stage_raw=stage,tumor_grade_raw=grade,
    staging_edition=if(cc_unique)cc$ajcc_staging_system_edition else NA_character_,
    prior_treatment=if(cc_unique)cc$prior_treatment else NA_character_,
    prior_malignancy=if(cc_unique)cc$prior_malignancy else NA_character_,
    age_available=age_ok,gender_recognized=sex_ok,
    stage_label_recognized=stage_ok,grade_label_recognized=grade_ok,
    all_four_clinical_fields=age_ok&&sex_ok&&stage_ok&&grade_ok,
    n_primary_RNA_files=nrow(f),n_primary_RNA_samples=length(unique(f$sample_id)),
    single_primary_file=exact_file,selected_file_id=if(exact_file)f$file_id else NA_character_,
    selected_sample_id=sid,days_to_collection=sm$days_to_collection,
    days_to_sample_procurement=sm$days_to_sample_procurement,
    index_date=z$index_date,vital_status=z$vital_status,days_to_death=z$days_to_death,
    n_followups=nrow(u),any_progression_yes=any_yes,any_progression_no=any_no,
    any_positive_event_timing=any(timed>0,na.rm=TRUE),
    any_positive_followup_timing=any(follow>0,na.rm=TRUE),
    raw_endpoint_timing_evidence=any(timed>0,na.rm=TRUE)||any(follow>0,na.rm=TRUE)||
       (!is.na(z$days_to_death)&&z$days_to_death>0),
    PFI_equivalence="UNADJUDICATED",
    stringsAsFactors=FALSE)
}))
screen$metadata_candidate <- with(screen,!possible_TCGA_ID_overlap&
  unique_ccRCC_diagnosis&single_primary_file&all_four_clinical_fields)
screen$manual_review_reason <- vapply(seq_len(nrow(screen)),function(i) {
  z <- screen[i,]; reasons <- c(
    if(z$possible_TCGA_ID_overlap)"Possible TCGA identifier overlap",
    if(!z$unique_ccRCC_diagnosis)"Histology or multiple diagnoses need adjudication",
    if(!z$single_primary_file)"Missing or multiple mapped primary RNA files",
    if(!z$all_four_clinical_fields)"Missing or unfamiliar clinical labels",
    if(!z$raw_endpoint_timing_evidence)"No positive clinical timing field found",
    "PFI definition, predictor availability, grade scheme and patient independence not yet verified")
  paste(reasons,collapse="; ")
},character(1))
write_result(screen,"patient_eligibility_audit")
write_result(screen[screen$metadata_candidate,,drop=FALSE],"metadata_candidates")
write_result(screen[!screen$metadata_candidate|!screen$raw_endpoint_timing_evidence,,drop=FALSE],
             "manual_review_cases")
# Export exact-file candidates, excluding ambiguous cases. No outcome filtering.
manifest <- merge(screen[screen$metadata_candidate,c("case_id","patient_id","selected_file_id")],
  file_tbl,by.x=c("case_id","selected_file_id"),by.y=c("case_id","file_id"),
  all.x=TRUE,sort=FALSE)
write_result(manifest,"candidate_RNA_manifest")
write.table(data.frame(id=manifest$selected_file_id,filename=manifest$file_name,
  md5=manifest$md5sum,size=manifest$file_size,state=manifest$state),
  file.path(external_dir,"CPTAC_candidate_GDC_manifest.tsv"),sep="\t",
  row.names=FALSE,quote=FALSE,na="")

# 8. Recover frozen development gene-panel identifiers and inventory ----------
# Script 14 metadata contains 2000 genes, PCA rotation and token scaling.
# The original gene and clinical preprocessing parameters BEFORE this step are
# required too. Do not estimate any external means, SDs or PCA.
model_dir <- file.path(project_root,"data","models","transformer_long_training_ablation")
panel_rows <- model_check <- list()
for(k in 1:5) for(off in offsets) {
  fold <- file.path(model_dir,paste0("outer_fold_",k),"14A_full_S12",paste0("seed_",off))
  mp <- file.path(fold,"model_metadata.rds")
  sp <- file.path(fold,"model_state.pt")
  genes <- character(); pca_ok <- FALSE; train_ok <- FALSE; clinical_ok <- FALSE
  read_ok <- FALSE
  if(file.exists(mp)) {
    meta <- tryCatch(readRDS(mp),error=function(e) NULL)
    if(!is.null(meta)) {
      read_ok <- TRUE
      genes <- as.character(meta$genes)
      pca_ok <- is.matrix(meta$pca_rotation)&&nrow(meta$pca_rotation)==2000L&&
        ncol(meta$pca_rotation)==50L&&identical(rownames(meta$pca_rotation),genes)
      clinical_ok <- length(meta$clinical_scaling$feature)==8L
      train_ok <- length(meta$training_ids)%in%c(423L,424L)&&
        all(meta$training_ids%in%tcga$patient_id)
    }
  }
  valid <- read_ok&&length(genes)==2000L&&!anyNA(genes)&&!anyDuplicated(genes)&&
    pca_ok&&clinical_ok&&train_ok
  if(valid) panel_rows[[length(panel_rows)+1L]] <- data.frame(
    outer_fold=k,seed_offset=off,gene_order=seq_along(genes),gene_id=genes)
  model_check[[length(model_check)+1L]] <- data.frame(outer_fold=k,seed_offset=off,
    metadata_path=mp,state_path=sp,metadata_readable=read_ok,
    state_file_exists=file.exists(sp),gene_count=length(genes),
    PCA_rotation_verified=pca_ok,clinical_token_scaling_present=clinical_ok,
    training_IDs_screened=train_ok,gene_panel_verified=valid,
    metadata_md5=if(file.exists(mp))unname(tools::md5sum(mp))else NA_character_)
}
panels <- bind(panel_rows,data.frame(outer_fold=integer(),seed_offset=integer(),
                                    gene_order=integer(),gene_id=character()))
model_check <- bind(model_check)
model_check$same_order_across_seeds <- FALSE
# Confirm identical gene ORDER across three fixed seeds within each fold.
for(k in 1:5) {
  zz <- panels[panels$outer_fold==k,]
  three <- lapply(offsets,function(off)zz$gene_id[zz$seed_offset==off])
  ok <- all(lengths(three)==2000L)&&identical(three[[1]],three[[2]])&&
    identical(three[[1]],three[[3]])
  model_check$same_order_across_seeds[model_check$outer_fold==k] <- ok
}
write_result(model_check,"frozen_model_inventory")
write_result(panels,"frozen_gene_panels")
# List candidate PRE-MODEL preprocessing artefacts; this is an inventory,
# not evidence that training transformation metadata are complete.
roots <- c(file.path(project_root,"data"),results_dir)
paths <- unique(unlist(lapply(roots,function(r) list.files(r,recursive=TRUE,full.names=TRUE))))
paths <- paths[!grepl("[/\\\\]external_validation[/\\\\]|[/\\\\]models[/\\\\]",paths)]
hits <- paths[grepl("preprocess|scal|imput|normaliz|normalis|filter|gene_selection|transform|clinical_parameter",
                   basename(paths),ignore.case=TRUE)&
  grepl("\\.(rds|csv|tsv|R|txt)$",paths,ignore.case=TRUE)]
script_paths <- list.files(project_root,pattern="\\.R$",recursive=TRUE,full.names=TRUE)
script_paths <- script_paths[grepl("(^|[/\\\\])(0[1-9]|10A)",script_paths)]
hits <- unique(c(hits,script_paths))
write_result(data.frame(path=hits,size_bytes=file.info(hits)$size,
  audit_status=rep("not yet verified for external transformation",length(hits))),
  "development_preprocessing_inventory")

# 9. Download only a few explicitly matched pilot expression files ------------
# Pilot selection uses sorted candidate IDs, never outcomes or model scores.
# If conservative clinical filters leave no candidates, use unique primary
# RNA files with unique clear-cell diagnosis, solely for molecular format audit.
pilot_source <- manifest
if(!nrow(pilot_source)) {
  p <- screen[!screen$possible_TCGA_ID_overlap&screen$unique_ccRCC_diagnosis&
                screen$single_primary_file,c("case_id","patient_id","selected_file_id")]
  pilot_source <- merge(p,file_tbl,by.x=c("case_id","selected_file_id"),
    by.y=c("case_id","file_id"),all.x=TRUE,sort=FALSE)
}
pilot_source <- pilot_source[order(pilot_source$patient_id,pilot_source$selected_file_id),]
pilot <- head(pilot_source,pilot_n)
parse_star <- function(path) {
  # GDC STAR files may start with a comment naming the annotation version.
  header <- readLines(path,n=12L,warn=FALSE)
  line <- which(grepl("^gene_id\\t",header))
  if(length(line)!=1L) stop("Cannot identify STAR table header: ",path)
  d <- read.delim(path,skip=line-1L,check.names=FALSE,
    quote="",comment.char="",stringsAsFactors=FALSE)
  need <- c("gene_id","gene_name","gene_type","unstranded","tpm_unstranded",
            "fpkm_unstranded","fpkm_uq_unstranded")
  stopifnot(all(need%in%names(d)))
  d <- d[grepl("^ENSG",d$gene_id),,drop=FALSE] # ignore STAR summary count rows
  stopifnot(nrow(d)>0,!anyNA(d$gene_id),!anyDuplicated(d$gene_id))
  d
}
download_one <- function(row) {
  id <- row$selected_file_id
  stopifnot(grepl("^[0-9a-fA-F-]{36}$",id),known(row$md5sum))
  dest <- file.path(pilot_dir,paste0(id,".tsv"))
  md5 <- function(p) lower(unname(tools::md5sum(p)))
  if(!file.exists(dest)||!identical(md5(dest),lower(row$md5sum))) {
    tmp <- paste0(dest,".partial")
    if(file.exists(tmp)) unlink(tmp)
    resp <- httr::RETRY("GET",paste0(api,"/data/",id),httr::write_disk(tmp,overwrite=TRUE),
      httr::timeout(600),times=4,terminate_on=c(400,401,403,404))
    httr::stop_for_status(resp)
    if(!identical(md5(tmp),lower(row$md5sum))) {
      unlink(tmp);stop("GDC MD5 mismatch: ",id)
    }
    if(file.exists(dest)) unlink(dest)
    stopifnot(file.rename(tmp,dest))
  }
  dest
}
# Match exact identifiers first; stripping versions is only exploratory and
# never silently accepted for scoring. Gene symbols can be ambiguous.
unversion <- function(x) sub("\\.[0-9]+$","",x)
coverage_rows <- pilot_rows <- list()
for(i in seq_len(nrow(pilot))) {
  x <- pilot[i,,drop=FALSE]
  cat("\nPilot RNA file",i,"of",nrow(pilot),":",x$selected_file_id,"\n")
  path <- tryCatch(download_one(x),error=function(e) {
    message(conditionMessage(e));NA_character_
  })
  if(is.na(path)) {
    pilot_rows[[i]] <- data.frame(patient_id=x$patient_id,file_id=x$selected_file_id,
      md5_verified=FALSE,parsed=FALSE,n_genes=NA_integer_,
      columns=NA_character_,annotation_header=NA_character_)
    next
  }
  d <- tryCatch(parse_star(path),error=function(e) {
    message(conditionMessage(e));NULL
  })
  pilot_rows[[i]] <- data.frame(patient_id=x$patient_id,file_id=x$selected_file_id,
    md5_verified=TRUE,parsed=!is.null(d),n_genes=if(is.null(d))NA_integer_ else nrow(d),
    columns=if(is.null(d))NA_character_ else paste(names(d),collapse=";"),
    annotation_header=paste(readLines(path,n=2L,warn=FALSE)[1],collapse=""))
  if(is.null(d)) next
  ids <- as.character(d$gene_id); uid <- unversion(ids)
  sy <- as.character(d$gene_name)
  for(k in 1:5) {
    g <- panels$gene_id[panels$outer_fold==k&panels$seed_offset==0L]
    if(!length(g)) next
    exact <- g%in%ids
    unv <- unversion(g)
    unique_unv <- unv%in%uid[!duplicated(uid)&!duplicated(uid,fromLast=TRUE)]
    unique_sym <- g%in%sy[!duplicated(sy)&!duplicated(sy,fromLast=TRUE)]
    coverage_rows[[length(coverage_rows)+1L]] <- data.frame(
       file_id=x$selected_file_id,patient_id=x$patient_id,outer_fold=k,
       required_genes=length(g),exact_Ensembl_matches=sum(exact),
       exploratory_unique_versionless_matches=sum(unique_unv),
       exploratory_unique_symbol_matches=sum(unique_sym),
       exact_coverage=mean(exact),
       review_required=!all(exact),matches_do_not_prove_expression_scale=TRUE)
  }
}
pilots <- bind(pilot_rows,data.frame(patient_id=character(),file_id=character(),
  md5_verified=logical(),parsed=logical(),n_genes=integer(),columns=character(),
  annotation_header=character()))
coverage <- bind(coverage_rows,data.frame(file_id=character(),patient_id=character(),
  outer_fold=integer(),required_genes=integer(),exact_Ensembl_matches=integer(),
  exploratory_unique_versionless_matches=integer(),exploratory_unique_symbol_matches=integer(),
  exact_coverage=numeric(),review_required=logical(),matches_do_not_prove_expression_scale=logical()))
write_result(pilots,"pilot_expression_audit")
write_result(coverage,"pilot_gene_coverage")

# 10. Cohort feasibility and decision gates ----------------------------------
# Counts are explicitly descriptive and do NOT establish usable PFI events.
counts <- data.frame(step=c("CPTAC-3 kidney cases returned",
  "Explicit clear-cell histology candidate (at least one diagnosis)",
  "Unique clear-cell diagnosis and no competing diagnosis",
  "At least one exactly mapped primary RNA file",
  "Single mapped primary RNA file",
  "All four clinical fields recognized (unique ccRCC diagnosis)",
  "Conservative metadata candidates",
  "Metadata candidates with raw event/followup timing evidence",
  "Metadata candidates with any positive progression/recurrence indicator",
  "Verified PFI-equivalent patients (not adjudicated)"),
  n=c(nrow(screen),sum(screen$n_ccRCC_diagnoses>0),sum(screen$unique_ccRCC_diagnosis),
  sum(screen$n_primary_RNA_files>0),sum(screen$single_primary_file),
  sum(screen$all_four_clinical_fields),sum(screen$metadata_candidate),
  sum(screen$metadata_candidate&screen$raw_endpoint_timing_evidence),
  sum(screen$metadata_candidate&screen$any_progression_yes),NA_integer_))
write_result(counts,"cohort_feasibility_summary")
avail <- data.frame(field=c("Age","Gender","Pathologic stage","Tumor grade",
  "Direct sample collection days","Direct sample procurement days",
  "Progression/recurrence positive flag","Progression/recurrence negative flag",
  "Positive event timing","Positive follow-up timing","Death timing"),
  available=c(sum(screen$age_available),sum(screen$gender_recognized),
    sum(screen$stage_label_recognized),sum(screen$grade_label_recognized),
    sum(!is.na(screen$days_to_collection)),sum(!is.na(screen$days_to_sample_procurement)),
    sum(screen$any_progression_yes),sum(screen$any_progression_no),
    sum(screen$any_positive_event_timing),sum(screen$any_positive_followup_timing),
    sum(!is.na(screen$days_to_death))),
  denominator=nrow(screen))
avail$fraction <- avail$available/avail$denominator
write_result(avail,"field_availability")
gates <- data.frame(gate=c("GDC metadata retrieval","Metadata candidate count",
  "Frozen 15 model artifacts and gene panels","Pilot file integrity",
  "Pilot exact gene identifier match","Patient/cohort independence",
  "Diagnosis-indexed PFI endpoint equivalence","Clinical staging and grading equivalence",
  "Sample/clinical predictor temporal availability","Original training raw expression transformation",
  "Original training gene and clinical imputation/scaling","External score evaluation"),
  status=c("PASS",if(any(screen$metadata_candidate))"CANDIDATES_FOUND"else"REVIEW",
    if(nrow(model_check)==15&&all(model_check$gene_panel_verified&
      model_check$state_file_exists&model_check$same_order_across_seeds))"PASS"else"REVIEW",
    if(nrow(pilots)>0&&all(pilots$md5_verified&pilots$parsed))"PASS"else"REVIEW",
    if(nrow(coverage)==nrow(pilots)*5L&&nrow(coverage)>0&&all(coverage$exact_coverage==1))"PILOT_ONLY"else"REVIEW",
    "PENDING","PENDING","PENDING","PENDING","PENDING","PENDING","BLOCKED"),
  rationale=c("Complete case, biospecimen and file pagination preserved",
    "Strict screening only; no final eligible sample size",
    "Checks gene order/PCA metadata and model file existence, not original raw gene scaling",
    "Downloads only open-access, unambiguous pilot files and checks MD5",
    "Exact ID inventory only; no inferred version or symbol mapping",
    "Identifier screen alone cannot establish independence",
    "Requires diagnosis origin, progression/recurrence/new tumor/death-with-tumor and censoring reconciliation",
    "Verify AJCC edition, grading system and original reference coding",
    "Review collection dates, diagnosis origin and treatment timing; do not equate missing with baseline",
    "Confirm exact TCGA raw expression units, library normalization and log transform",
    "Locate or reconstruct original training-only preprocessing with reproduction checks",
    "No inference allowed until previous gaps are resolved"))
write_result(gates,"external_validation_gates")
saveRDS(list(retrieved_at=retrieved_at,project=project,case_table=case_tbl,
  diagnoses=dx,followups=fu,treatments=tx,samples=samples,files=file_tbl,
  screen=screen,manifest=manifest,model_check=model_check,panels=panels,
  pilot_audit=pilots,pilot_gene_coverage=coverage,counts=counts,availability=avail,
  gates=gates),file.path(external_dir,"CPTAC_external_cohort_audit.rds"))
write_result(data.frame(retrieved_UTC=retrieved_at,external_project=project,
  frozen_TCGA_n=529L,frozen_TCGA_events=159L,TCGA_reference_md5=unname(tools::md5sum(ref_path)),
  pilot_max=pilot_n,endpoint="UNADJUDICATED: diagnosis-indexed TCGA-CDR PFI required",
  source="NCI Genomic Data Commons API",status="FEASIBILITY_ONLY"),"analysis_config")
writeLines(capture.output(sessionInfo()),file.path(results_dir,paste0(prefix,"sessionInfo.txt")))
cat("\nSCRIPT 18A METADATA AND FEASIBILITY AUDIT COMPLETE\n")
print(counts,row.names=FALSE);print(gates[,1:2],row.names=FALSE)
cat("\nResults:",results_dir,"\nRaw JSON, candidate manifest, pilot files and RDS:",external_dir,
    "\nEXTERNAL MODEL SCORING REMAINS BLOCKED pending adjudication.\n")
