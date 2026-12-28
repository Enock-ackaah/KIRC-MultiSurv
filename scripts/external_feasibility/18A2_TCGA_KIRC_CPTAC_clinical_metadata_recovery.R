# ==============================================================================
# SCRIPT 18A.2 - CPTAC CLINICAL METADATA RECOVERY AND HISTOLOGY VERIFICATION
# Reuses Script 18A results. No refitting, PFI derivation or model scoring.
# Sources:
# https://docs.gdc.cancer.gov/Data_Dictionary/Release_Notes/Data_Dictionary_Release_Notes/
# https://pdc.cancer.gov/pdc/publicapi-documentation
# https://pdc.cancer.gov/pdc-docs/api-documentation
# ==============================================================================

rm(list=ls())
options(stringsAsFactors=FALSE, timeout=600)
root <- normalizePath(Sys.getenv("TCGA_KIRC_PROJECT_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
stopifnot(dir.exists(root))
setwd(root)
results <- file.path(root,"results")
ext <- file.path(root,"data","external_validation","CPTAC_CCRCC")
raw18 <- file.path(ext,"raw_metadata")
raw <- file.path(ext,"metadata_recovery")
pilot_dir <- file.path(ext,"pilot_expression")
for(d in c(results,raw,pilot_dir))
  dir.create(d,recursive=TRUE,showWarnings=FALSE)

for(p in c("httr","jsonlite")) {
  if(!requireNamespace(p,quietly=TRUE))
    stop("Missing or incompatible package. Run scripts/tools/install_dependencies.R first.")
  stopifnot(requireNamespace(p,quietly=TRUE))
}
old_prefix <- "TCGA_KIRC_external_CPTAC_"
prefix <- "TCGA_KIRC_external_CPTAC_18A2_"
gdc <- "https://api.gdc.cancer.gov"
pdc <- "https://pdc.cancer.gov/graphql"
pilot_n <- 3L
stamp <- format(Sys.time(),tz="UTC",usetz=TRUE)
save_csv <- function(x,s) write.csv(x,file.path(results,paste0(prefix,s,".csv")),
                                  row.names=FALSE,na="")
read_old <- function(s) {
  f <- file.path(results,paste0(old_prefix,s,".csv"))
  if(!file.exists(f)) stop("Missing Script 18A result: ",f)
  read.csv(f,check.names=FALSE,na.strings=c("","NA"))
}
lower <- function(x) tolower(trimws(as.character(x)))
canonical <- function(x) gsub("[^a-z0-9]","",lower(x))
scalar <- function(x) {
  if(is.null(x)||length(x)!=1L||is.list(x)) return(NA_character_)
  trimws(as.character(x))
}
val <- function(x,key) scalar(x[[key]])
known_sex <- function(x) !is.na(x)&lower(x)%in%c("male","female")
num <- function(x) suppressWarnings(as.numeric(x))
bind <- function(z,empty=data.frame()) {
  z <- Filter(function(d)!is.null(d)&&nrow(d)>0L,z)
  if(length(z)) do.call(rbind,z) else empty
}
post_json <- function(url,body,stem) {
  writeLines(jsonlite::toJSON(body,auto_unbox=TRUE,pretty=TRUE),
             file.path(raw,paste0(stem,"_query.json")),useBytes=TRUE)
  r <- httr::RETRY("POST",url,body=body,encode="json",
    httr::timeout(300),times=4,terminate_on=c(400,401,403,404))
  txt <- httr::content(r,as="text",encoding="UTF-8")
  writeLines(txt,file.path(raw,paste0(stem,"_response.json")),useBytes=TRUE)
  httr::stop_for_status(r)
  jsonlite::fromJSON(txt,simplifyVector=FALSE)
}

# 1. Freeze and verify Script 18A input tables --------------------------------
cases <- read_old("case_inventory")
dx <- read_old("diagnosis_records")
fu <- read_old("followup_records")
files <- read_old("RNA_file_inventory")
samples <- read_old("biospecimen_inventory")
old <- read_old("patient_eligibility_audit")
panels <- read_old("frozen_gene_panels")
model_inv <- read_old("frozen_model_inventory")
stopifnot(nrow(cases)==261L,!anyDuplicated(cases$case_id),
  !anyDuplicated(cases$patient_id),!anyDuplicated(old$case_id),
  setequal(cases$case_id,old$case_id),!anyDuplicated(files$file_id),
  !anyDuplicated(samples$sample_id),nrow(panels)==30000L,
  nrow(model_inv)==15L,all(model_inv$gene_panel_verified),
  all(model_inv$same_order_across_seeds),
  !anyDuplicated(panels[,c("outer_fold","seed_offset","gene_order")]),
  !anyDuplicated(panels[,c("outer_fold","seed_offset","gene_id")]))
old <- old[match(cases$case_id,old$case_id),]
stopifnot(identical(as.character(old$patient_id),as.character(cases$patient_id)))
linked <- files[files$exact_link,,drop=FALSE]
j <- match(linked$sample_id,samples$sample_id)
stopifnot(!anyNA(j),all(linked$case_id==samples$case_id[j]),
 all(linked$sample_type==samples$sample_type[j]))
for(k in 1:5) {
  g <- lapply(c(0L,100000L,200000L),function(s) {
    z <- panels[panels$outer_fold==k & panels$seed_offset==s,]
    z <- z[order(z$gene_order),]
    stopifnot(nrow(z)==2000L,all(z$gene_order==1:2000))
    as.character(z$gene_id)
  })
  stopifnot(identical(g[[1]],g[[2]]),identical(g[[1]],g[[3]]))
}
cat("Script 18A cohort and frozen gene panels verified.\n")

# 2. Recover sex_at_birth from the original GDC JSON ---------------------------
sex_rows <- function(h) bind(lapply(h,function(z) data.frame(
  case_id=val(z,"case_id"),patient_id=val(z,"submitter_id"),
  sex_at_birth=val(z$demographic,"sex_at_birth"),
  legacy_gender=val(z$demographic,"gender"))),
  data.frame(case_id=character(),patient_id=character(),
             sex_at_birth=character(),legacy_gender=character()))
json_paths <- sort(list.files(raw18,
  pattern="^clinical_page_[0-9]+_response\\.json$",
  full.names=TRUE))
raw_hits <- list()
for(f in json_paths) {
  z <- jsonlite::fromJSON(f,simplifyVector=FALSE)
  raw_hits <- c(raw_hits,z$data$hits)
}
original_sex <- sex_rows(raw_hits)
if(nrow(original_sex)>0L &&
   (!setequal(original_sex$case_id,cases$case_id)||
    anyDuplicated(original_sex$case_id))) {
  message("Saved clinical JSON is not the exact frozen case set. Requerying demographics.")
  original_sex <- original_sex[0,]
}
idx <- match(cases$case_id,original_sex$case_id)
sex <- data.frame(case_id=cases$case_id,patient_id=cases$patient_id,
  raw_sex_at_birth=original_sex$sex_at_birth[idx],
  legacy_gender_raw=original_sex$legacy_gender[idx],
  requery_sex_at_birth=NA_character_,sex_source=NA_character_)
if(nrow(original_sex)) {
  ii <- !is.na(idx)
  stopifnot(all(original_sex$patient_id[idx[ii]]==cases$patient_id[ii]))
}
sex$sex_at_birth <- lower(sex$raw_sex_at_birth)
sex$sex_source[known_sex(sex$sex_at_birth)] <- "18A_raw_GDC_JSON"
# Only query missing/unknown entries. Never impute sex.
pending <- which(!known_sex(sex$sex_at_birth))
if(length(pending)) {
  cat("Recovering missing sex_at_birth for",length(pending),"cases...\n")
  chunks <- split(pending,ceiling(seq_along(pending)/75L))
  for(b in seq_along(chunks)) {
    ii <- chunks[[b]]
    ids <- cases$case_id[ii]
    a <- post_json(paste0(gdc,"/cases"),list(
      filters=list(op="in",content=list(field="case_id",value=as.list(ids))),
      fields="case_id,submitter_id,demographic.sex_at_birth",
      format="JSON",size=length(ids),from=0L),
      paste0("GDC_sex_batch_",sprintf("%02d",b)))
    h <- sex_rows(a$data$hits)
    stopifnot(as.integer(a$data$pagination$total)==length(ids),
      nrow(h)==length(ids),!anyDuplicated(h$case_id),setequal(h$case_id,ids))
    h <- h[match(ids,h$case_id),]
    stopifnot(all(h$patient_id==cases$patient_id[ii]))
    sex$requery_sex_at_birth[ii] <- h$sex_at_birth
    sex$sex_at_birth[ii] <- lower(h$sex_at_birth)
    sex$sex_source[ii[known_sex(h$sex_at_birth)]] <- "GDC_sex_at_birth_requery"
  }
}
sex$legacy_conflict <- known_sex(sex$legacy_gender_raw)&
  known_sex(sex$sex_at_birth)&lower(sex$legacy_gender_raw)!=sex$sex_at_birth
sex$sex_recognized <- known_sex(sex$sex_at_birth)&!sex$legacy_conflict
save_csv(sex,"sex_recovery_audit")
cat("Recognized sex_at_birth:",sum(sex$sex_recognized),"/",nrow(sex),"\n")

# 3. Retrieve PDC public case-level histology via documented allCases query ----
# The PDC UUID is separate from the GDC UUID; use exact shared submitter IDs.
# Keep raw responses, verify pagination and avoid fuzzy patient-name matches.
pdc_rows <- list()
offset <- 0L
limit <- 500L
for(page in 1:200) {
  query <- sprintf(paste0("{ allCases(offset: %d limit: %d) ",
    "{ case_id case_submitter_id project_submitter_id disease_type primary_site } }"),
    offset,limit)
  a <- post_json(pdc,list(query=query),
                 paste0("PDC_cases_",sprintf("%03d",page)))
  if(length(a$errors)) stop("PDC GraphQL error. Inspect raw response: ",
                            jsonlite::toJSON(a$errors,auto_unbox=TRUE))
  if(is.null(a$data)||!"allCases"%in%names(a$data)||is.null(a$data$allCases))
    stop("Missing PDC allCases response.")
  h <- a$data$allCases
  if(!length(h)) break
  z <- bind(lapply(h,function(v) data.frame(
    pdc_case_id=val(v,"case_id"),patient_id=val(v,"case_submitter_id"),
    pdc_project=val(v,"project_submitter_id"),pdc_disease=val(v,"disease_type"),
    pdc_primary_site=val(v,"primary_site"))))
  stopifnot(nrow(z)==length(h),!anyNA(z$pdc_case_id),!anyDuplicated(z$pdc_case_id))
  if(length(pdc_rows)&&any(z$pdc_case_id%in%bind(pdc_rows)$pdc_case_id))
    stop("PDC pagination repeated case UUIDs; do not silently use partial metadata.")
  pdc_rows[[length(pdc_rows)+1L]] <- z
  offset <- offset+nrow(z)
  cat("PDC case records retrieved:",offset,"\n")
  if(page==200L) stop("PDC pagination limit reached; no incomplete results accepted.")
}
pdc_all <- bind(pdc_rows)
stopifnot(nrow(pdc_all)>0L,!anyDuplicated(pdc_all$pdc_case_id))
# Keep exact matches to the frozen GDC submitter IDs only in the results table.
pdc_matches <- pdc_all[pdc_all$patient_id%in%cases$patient_id,,drop=FALSE]
pdc_matches$cptac3_project <- !is.na(pdc_matches$pdc_project)&
  grepl("^cptac3",canonical(pdc_matches$pdc_project))
pdc_matches$kidney_site <- !is.na(pdc_matches$pdc_primary_site)&
  canonical(pdc_matches$pdc_primary_site)=="kidney"
pdc_matches$clear_cell_label <- !is.na(pdc_matches$pdc_disease)&
  canonical(pdc_matches$pdc_disease)=="clearcellrenalcellcarcinoma"
save_csv(pdc_matches,"PDC_exact_ID_matches")

# 4. Adjudicate histology and preserve conflicting diagnoses -------------------
hist <- bind(lapply(seq_len(nrow(cases)),function(i) {
  c0 <- cases[i,]
  d <- dx[dx$case_id==c0$case_id,,drop=FALSE]
  p <- pdc_matches[pdc_matches$patient_id==c0$patient_id,,drop=FALSE]
  q <- p[p$cptac3_project&p$kidney_site,,drop=FALSE]
  one_dx <- nrow(d)==1L
  raw_dx <- if(one_dx)as.character(d$primary_diagnosis)else NA_character_
  raw_morph <- if(one_dx)as.character(d$morphology)else NA_character_
  explicit_cc <- one_dx&&isTRUE(d$ccRCC_candidate)
  rcc_nos <- one_dx&&identical(lower(raw_dx),"renal cell carcinoma, nos")&&
    identical(raw_morph,"8312/3")
  confirmed <- one_dx&&nrow(q)==1L&&isTRUE(q$clear_cell_label)&&
    (explicit_cc||rcc_nos)
  status <- if(confirmed) "PDC_CONFIRMED_CCRCC" else
    if(!one_dx) "GDC_DIAGNOSIS_AMBIGUOUS" else
    if(!nrow(p)) "NO_PDC_EXACT_ID_MATCH" else
    if(nrow(q)!=1L) "PDC_PROJECT_SITE_OR_UUID_AMBIGUOUS" else
    if(!isTRUE(q$clear_cell_label)) "PDC_NOT_EXPLICIT_CCRCC" else
    "GDC_PDC_HISTOLOGY_CONFLICT"
  data.frame(case_id=c0$case_id,patient_id=c0$patient_id,
    gdc_primary_diagnosis=raw_dx,gdc_morphology=raw_morph,
    gdc_explicit_ccRCC=explicit_cc,gdc_RCC_NOS=rcc_nos,
    n_PDC_exact_matches=nrow(p),n_PDC_CPTAC3_kidney_matches=nrow(q),
    pdc_case_id=if(nrow(q)==1L)q$pdc_case_id else NA_character_,
    pdc_project=if(nrow(q)==1L)q$pdc_project else NA_character_,
    pdc_primary_site=if(nrow(q)==1L)q$pdc_primary_site else NA_character_,
    pdc_disease=if(nrow(q)==1L)q$pdc_disease else NA_character_,
    histology_status=status,ccRCC_confirmed=confirmed)
}))
save_csv(hist,"histology_verification")
cat("PDC-confirmed clear cell RCC:",sum(hist$ccRCC_confirmed),"\n")

# 5. Reconstruct an outcome-independent preliminary cohort --------------------
# Age in days is preserved. No PFI definition, stage harmonization or coding yet.
stopifnot(identical(hist$case_id,cases$case_id),identical(sex$case_id,cases$case_id))
screen <- bind(lapply(seq_len(nrow(cases)),function(i) {
  z <- cases[i,]; a <- old[i,]
  d <- dx[dx$case_id==z$case_id,,drop=FALSE]
  one <- nrow(d)==1L
  age <- if(one)num(d$age_at_diagnosis)else NA_real_
  stage <- if(one)as.character(d$ajcc_pathologic_stage)else NA_character_
  grade <- if(one)as.character(d$tumor_grade)else NA_character_
  edition <- if(one)as.character(d$ajcc_staging_system_edition)else NA_character_
  age_ok <- is.finite(age)&&age>0
  stage_ok <- !is.na(stage)&&grepl("^stage[ ]+(i|ii|iii|iv)([a-c])?$",lower(stage))
  grade_ok <- !is.na(grade)&&grepl("^(g|grade[ ]*)?[1-4]$",lower(grade))
  f <- files[!is.na(files$case_id)&files$case_id==z$case_id&
             files$exact_link&files$primary_tumor,,drop=FALSE]
  single <- nrow(f)==1L
  stopifnot(nrow(f)==a$n_primary_RNA_files)
  clinical <- age_ok&&sex$sex_recognized[i]&&stage_ok&&grade_ok
  eligible <- hist$ccRCC_confirmed[i]&&single&&clinical&&
    !z$possible_TCGA_ID_overlap
  reason <- c(if(!hist$ccRCC_confirmed[i])hist$histology_status[i],
    if(!single)"Missing or multiple primary RNA files",
    if(!clinical)"Unrecognized/missing clinical predictor",
    if(z$possible_TCGA_ID_overlap)"Potential TCGA overlap")
  data.frame(case_id=z$case_id,patient_id=z$patient_id,
    histology_status=hist$histology_status[i],
    ccRCC_confirmed=hist$ccRCC_confirmed[i],
    age_at_diagnosis_days=age,sex_at_birth=sex$sex_at_birth[i],
    sex_source=sex$sex_source[i],pathologic_stage_raw=stage,tumor_grade_raw=grade,
    staging_edition=edition,age_available=age_ok,sex_recognized=sex$sex_recognized[i],
    stage_label_recognized=stage_ok,grade_label_recognized=grade_ok,
    all_four_clinical_fields=clinical,n_primary_RNA_files=nrow(f),
    single_primary_file=single,selected_file_id=if(single)f$file_id else NA_character_,
    selected_sample_id=if(single)f$sample_id else NA_character_,
    days_to_collection=a$days_to_collection,
    days_to_sample_procurement=a$days_to_sample_procurement,
    prior_treatment=if(one)as.character(d$prior_treatment)else NA_character_,
    prior_malignancy=if(one)as.character(d$prior_malignancy)else NA_character_,
    index_date=z$index_date,vital_status=z$vital_status,days_to_death=z$days_to_death,
    any_progression_yes=a$any_progression_yes,any_progression_no=a$any_progression_no,
    any_positive_event_timing=a$any_positive_event_timing,
    any_positive_followup_timing=a$any_positive_followup_timing,
    raw_endpoint_timing_evidence=a$raw_endpoint_timing_evidence,
    possible_TCGA_ID_overlap=z$possible_TCGA_ID_overlap,
    preliminary_metadata_candidate=eligible,
    screening_reason=if(length(reason))paste(reason,collapse="; ")else"Preliminary only",
    PFI_equivalence="UNADJUDICATED",clinical_coding="UNADJUDICATED")
}))
cand <- screen[screen$preliminary_metadata_candidate,,drop=FALSE]
save_csv(screen,"patient_eligibility_revised")
save_csv(cand,"preliminary_candidates")
save_csv(screen[!screen$preliminary_metadata_candidate,,drop=FALSE],"manual_review")
manifest_from <- function(d) {
  merge(d[,c("case_id","patient_id","selected_file_id"),drop=FALSE],
    files,by.x=c("case_id","selected_file_id"),by.y=c("case_id","file_id"),
    all.x=TRUE,sort=FALSE)
}
manifest <- manifest_from(cand)
stopifnot(nrow(manifest)==nrow(cand),!anyDuplicated(manifest$case_id),
  !anyDuplicated(manifest$selected_file_id))
save_csv(manifest,"candidate_RNA_manifest")
write.table(data.frame(id=manifest$selected_file_id,filename=manifest$file_name,
  md5=manifest$md5sum,size=manifest$file_size,state=manifest$state),
  file.path(ext,"CPTAC_18A2_candidate_GDC_manifest.tsv"),
  sep="\t",row.names=FALSE,quote=FALSE,na="")
cat("Preliminary metadata candidates:",nrow(cand),"\n")

# 6. Pilot expression download: up to three outcome-independent files --------
# If clinical eligibility is insufficient, confirmed histology with one exact
# RNA file may be used for a format-only pilot; not for external scoring.
source <- manifest
pilot_source <- "preliminary_candidate"
if(!nrow(source)) {
  source <- manifest_from(screen[screen$ccRCC_confirmed&screen$single_primary_file&
                                     !screen$possible_TCGA_ID_overlap,,drop=FALSE])
  pilot_source <- "histology_only_format_pilot"
}
source <- source[order(source$patient_id,source$selected_file_id),,drop=FALSE]
pilot <- head(source,pilot_n)
download <- function(x) {
  id <- as.character(x$selected_file_id); checksum <- lower(x$md5sum)
  stopifnot(isTRUE(x$exact_link),isTRUE(x$primary_tumor),x$access=="open",
    grepl("^[0-9a-fA-F-]{36}$",id),!is.na(checksum),grepl("^[0-9a-f]{32}$",checksum))
  dest <- file.path(pilot_dir,paste0(id,".tsv"))
  good <- function(f) file.exists(f)&&identical(lower(unname(tools::md5sum(f))),checksum)
  if(!good(dest)) {
    tmp <- paste0(dest,".partial")
    if(file.exists(tmp))unlink(tmp)
    r <- httr::RETRY("GET",paste0(gdc,"/data/",id),
      httr::write_disk(tmp,overwrite=TRUE),httr::timeout(600),times=4,
      terminate_on=c(400,401,403,404))
    httr::stop_for_status(r)
    if(!good(tmp)){unlink(tmp);stop("GDC checksum mismatch: ",id)}
    if(file.exists(dest))unlink(dest)
    stopifnot(file.rename(tmp,dest))
  }
  dest
}
parse_star <- function(f) {
  lines <- readLines(f,n=12L,warn=FALSE)
  header <- which(grepl("^gene_id\\t",lines))
  stopifnot(length(header)==1L)
  x <- read.delim(f,skip=header-1L,check.names=FALSE,quote="",comment.char="")
  required <- c("gene_id","gene_name","gene_type","unstranded","tpm_unstranded",
    "fpkm_unstranded","fpkm_uq_unstranded")
  stopifnot(all(required%in%names(x)))
  x <- x[grepl("^ENSG",x$gene_id),,drop=FALSE]
  stopifnot(nrow(x)>0,!anyNA(x$gene_id),!anyDuplicated(x$gene_id))
  x
}
unversion <- function(x) sub("\\.[0-9]+$","",x)
audit <- cov <- list()
for(i in seq_len(nrow(pilot))) {
  x <- pilot[i,]; cat("Pilot",i,"of",nrow(pilot),"\n")
  error <- NA_character_
  path <- tryCatch(download(x),error=function(e){error<<-conditionMessage(e);NA_character_})
  d <- if(!is.na(path))tryCatch(parse_star(path),error=function(e){
    error<<-conditionMessage(e);NULL})else NULL
  audit[[i]] <- data.frame(patient_id=x$patient_id,file_id=x$selected_file_id,
    source=pilot_source,download_md5_pass=!is.na(path),parsed=!is.null(d),
    n_genes=if(!is.null(d))nrow(d)else NA_integer_,
    annotation_header=if(!is.na(path))readLines(path,n=1L,warn=FALSE)[1]else NA_character_,
    columns=if(!is.null(d))paste(names(d),collapse=";")else NA_character_,error=error)
  if(is.null(d))next
  ids <- as.character(d$gene_id); uv <- unversion(ids)
  sy <- as.character(d$gene_name)
  for(k in 1:5) {
    g <- panels$gene_id[panels$outer_fold==k & panels$seed_offset==0L]
    stopifnot(length(g)==2000L)
    j <- match(g,ids); exact <- !is.na(j)
    # No automatic versionless or symbol substitution.
    finite_count <- if(all(exact))all(is.finite(num(d$unstranded[j]))&
                                      num(d$unstranded[j])>=0)else NA
    finite_tpm <- if(all(exact))all(is.finite(num(d$tpm_unstranded[j]))&
                                    num(d$tpm_unstranded[j])>=0)else NA
    cov[[length(cov)+1L]] <- data.frame(patient_id=x$patient_id,
      file_id=x$selected_file_id,outer_fold=k,required_genes=length(g),
      exact_matches=sum(exact),exact_coverage=mean(exact),
      exploratory_versionless_matches=sum(unversion(g)%in%
        uv[!duplicated(uv)&!duplicated(uv,fromLast=TRUE)]),
      exploratory_unique_symbol_matches=sum(g%in%
        sy[!duplicated(sy)&!duplicated(sy,fromLast=TRUE)]),
      exact_panel_finite_counts=finite_count,exact_panel_finite_TPM=finite_tpm,
      expression_scale_equivalence="UNVERIFIED")
  }
}
audit <- bind(audit,data.frame(patient_id=character(),file_id=character(),
  source=character(),download_md5_pass=logical(),parsed=logical(),n_genes=integer(),
  annotation_header=character(),columns=character(),error=character()))
cov <- bind(cov,data.frame(patient_id=character(),file_id=character(),outer_fold=integer(),
  required_genes=integer(),exact_matches=integer(),exact_coverage=numeric(),
  exploratory_versionless_matches=integer(),exploratory_unique_symbol_matches=integer(),
  exact_panel_finite_counts=logical(),exact_panel_finite_TPM=logical(),
  expression_scale_equivalence=character()))
save_csv(audit,"pilot_expression_audit")
save_csv(cov,"pilot_gene_coverage")

# 7. Gate external validation; never fabricate eligible events ----------------
counts <- data.frame(step=c("Frozen CPTAC kidney cases","Recognized sex_at_birth",
  "Any exact PDC case identifier match","PDC-confirmed ccRCC",
  "PDC-confirmed ccRCC with one exactly linked primary RNA file",
  "PDC-confirmed ccRCC with all four clinical labels",
  "Preliminary metadata candidates","Candidates with positive event timing",
  "Candidates with positive followup timing","Pilot files parsed",
  "Verified PFI-equivalent patients (not adjudicated)"),
  n=c(nrow(screen),sum(screen$sex_recognized),sum(hist$n_PDC_exact_matches>0),
    sum(screen$ccRCC_confirmed),sum(screen$ccRCC_confirmed&screen$single_primary_file),
    sum(screen$ccRCC_confirmed&screen$all_four_clinical_fields),nrow(cand),
    sum(cand$any_positive_event_timing),sum(cand$any_positive_followup_timing),
    sum(audit$parsed),NA_integer_))
save_csv(counts,"cohort_summary")
avail <- data.frame(field=c("Age","Sex at birth","Pathologic stage","Tumor grade"),
  all_kidney=c(sum(screen$age_available),sum(screen$sex_recognized),
               sum(screen$stage_label_recognized),sum(screen$grade_label_recognized)),
  confirmed_ccRCC=c(sum(screen$ccRCC_confirmed&screen$age_available),
    sum(screen$ccRCC_confirmed&screen$sex_recognized),
    sum(screen$ccRCC_confirmed&screen$stage_label_recognized),
    sum(screen$ccRCC_confirmed&screen$grade_label_recognized)),
  kidney_denominator=nrow(screen),ccRCC_denominator=sum(screen$ccRCC_confirmed))
save_csv(avail,"clinical_field_availability")
gates <- data.frame(gate=c("Frozen 18A inputs","GDC sex recovery","PDC histology verification",
  "Preliminary metadata candidate pool","Pilot file integrity","Pilot exact gene coverage",
  "Patient independence","PFI equivalence and censoring","Predictor timing",
  "Stage/grade/sex coding equivalence","Original preprocessing and expression units",
  "External inference"),
  status=c("PASS",if(all(sex$sex_recognized))"PASS"else"REVIEW",
    if(any(hist$ccRCC_confirmed))"CONFIRMED_SUBSET"else"REVIEW",
    if(nrow(cand))"PRELIMINARY_ONLY"else"REVIEW",
    if(nrow(audit)>0&&all(audit$download_md5_pass&audit$parsed))"PASS"else"REVIEW",
    if(nrow(cov)>0&&nrow(cov)==5L*nrow(audit)&&all(cov$exact_coverage==1))"PILOT_ONLY"else"REVIEW",
    rep("PENDING",5),"BLOCKED"))
save_csv(gates,"external_validation_gates")
saveRDS(list(retrieved_UTC=stamp,sex=sex,pdc_matches=pdc_matches,histology=hist,
  screen=screen,candidates=cand,manifest=manifest,pilot=audit,gene_coverage=cov,
  counts=counts,availability=avail,gates=gates),
  file.path(ext,"CPTAC_18A2_metadata_recovery.rds"))
input_names <- c("case_inventory","diagnosis_records","followup_records","RNA_file_inventory",
  "biospecimen_inventory","patient_eligibility_audit","frozen_gene_panels","frozen_model_inventory")
input_paths <- file.path(results,paste0(old_prefix,input_names,".csv"))
save_csv(data.frame(file=input_paths,md5=unname(tools::md5sum(input_paths))),"input_manifest")
writeLines(capture.output(sessionInfo()),file.path(results,paste0(prefix,"sessionInfo.txt")))
cat("\nSCRIPT 18A.2 COMPLETED\n")
print(counts,row.names=FALSE)
print(gates,row.names=FALSE)
cat("\nResults:",results,"\nExternal scoring remains BLOCKED pending harmonization.\n")
