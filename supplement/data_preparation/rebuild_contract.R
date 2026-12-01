#!/usr/bin/env Rscript
# Build and audit local licensed exports. No login, query or model fitting.
# This reconstructs the documented methodology; it cannot recover an absent
# historical vendor snapshot or invent the independent event evidence.
args <- commandArgs(TRUE)
if (identical(args,"--help")) {
  cat(paste(c("Rscript supplement/data_preparation/rebuild_contract.R --source=PRIVATE_EXPORTS --out=NEW_OUTPUT",
    "  --extraction-date=YYYY-MM-DD --valuation-rules=PRIVATE_REVIEWED_RULES.csv",
    "Requires 29 annual daily exports, small tables, five evidence bundles,",
    "and a reviewed halt rule. See supplement/data_preparation/README.md. No estimators are run."),collapse="\n"),"\n")
  quit(status=0L)
}
if(any(!grepl("^--[a-z-]+=.+",args)))stop("Use --name=value arguments; or --help.")
keys <- sub("=.*$","",sub("^--","",args))
allowed <- c("source","out","extraction-date","valuation-rules")
if(anyDuplicated(keys) || !setequal(keys,allowed))stop("Required: --source, --out, --extraction-date, --valuation-rules.")
opt <- setNames(sub("^[^=]*=","",args),keys)
entry <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
here <- dirname(normalizePath(entry,winslash="/",mustWork=TRUE))
root <- normalizePath(file.path(here,"..",".."),winslash="/",mustWork=TRUE)
source_dir <- normalizePath(opt[["source"]],winslash="/",mustWork=TRUE)
rules <- normalizePath(opt[["valuation-rules"]],winslash="/",mustWork=TRUE)
out <- normalizePath(opt[["out"]],winslash="/",mustWork=FALSE)
date <- as.Date(opt[["extraction-date"]],format="%Y-%m-%d")
if(is.na(date) || !identical(as.character(date),opt[["extraction-date"]]))stop("Invalid actual extraction date.")
if(dir.exists(out) && length(list.files(out,all.files=TRUE,no..=TRUE)))stop("Output must be new or empty.")
if(out==source_dir || startsWith(source_dir,paste0(out,"/")))stop("Output cannot contain source exports.")
for(package in c("data.table","jsonlite","digest"))
  if(!requireNamespace(package,quietly=TRUE))stop("Install R package: ",package)
source(file.path(root,"common.R"),encoding="UTF-8")
for(name in c("write_export_queries.R","build_wrds_contract.R","apply_valuation_adjustments.R",
               "build_documented_contract.R"))source(file.path(here,name),encoding="UTF-8")
queries <- empirical_export_queries()
paths <- file.path(source_dir,queries$csv_file)
daily <- grepl("^daily/",queries$csv_file)
for(i in which(daily)) {
  options <- c(paths[i],paste0(paths[i],".gz"))
  existing <- options[file.exists(options)]
  if(length(existing)!=1L)stop("Need exactly one CSV or gzip export for: ",queries$csv_file[i])
  paths[i] <- existing
}
if(any(!file.exists(paths)) || any(file.info(paths)$size<=0L))
  stop("Missing or empty exports. Generate query_manifest.csv and preserve every listed result, including header-only empty tables.")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
exports <- data.frame(file=queries$csv_file,bytes=file.info(paths)$size,
  sha256=vapply(paths,function(p)digest::digest(p,file=TRUE,algo="sha256"),""))
write.csv(exports,file.path(out,"local_export_identity.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"data_preparation_sessionInfo.txt"))
small <- function(name)file.path(source_dir,name)
strict_dir <- file.path(out,"contract_ciz")
build_wrds_contract(paths[daily],small("membership.csv"),small("calendar.csv"),
  small("rf.csv"),small("delists_anymember.csv"),strict_dir,
  c("crsp_a_stock.dsf_v2","crsp_a_stock.stkdelists","crsp_a_indexes.dsp500list_v2",
    "crsp_a_stock.metaexchangecalendar","ff.factors_daily"),as.character(date),
  calendar_date_col="caldt")
valuation_dir <- file.path(out,"contract_valuation")
apply_documented_valuation(strict_dir,rules,valuation_dir)

# The original builder expects a receipt per evidence bundle. This receipt
# records only identities of the reader's local exports, not original-vintage
# authenticity or an independent verification of the database-to-client transfer.
staged <- file.path(out,"source_evidence")
bundles <- c("wamu_followup","wamu_compustat","wamu_lookups","event_identity_lookups","focused_76149")
for(bundle in bundles) {
  selected <- startsWith(queries$csv_file,paste0(bundle,"/"))
  target <- file.path(staged,bundle)
  dir.create(target,recursive=TRUE,showWarnings=FALSE)
  if(!all(file.copy(paths[selected],target,overwrite=FALSE)))stop("Cannot stage source evidence.")
  receipt <- list(status="PASS",extraction_date=as.character(date),
    verification_scope="Local file identity only; no claim of original snapshot or independent transfer verification",
    files=data.frame(file=basename(paths[selected]),bytes=exports$bytes[selected],sha256=exports$sha256[selected]))
  jsonlite::write_json(receipt,file.path(target,"transfer_verification.json"),auto_unbox=TRUE,pretty=TRUE)
}
prepared <- build_documented_contract(valuation_dir,staged,file.path(out,"contract_documented"),strict_dir)
cfg <- paper_config("empirical")
cfg$portfolio$contract_dir <- prepared$contract_dir
summary <- run_empirical(cfg,file.path(out,"audit"),mode="audit-data")
jsonlite::write_json(list(status="PASS_DATA_AUDIT",extraction_date=as.character(date),
  original_study_vendor_date="2026-11-24",exact_original_snapshot_certified=FALSE,
  empirical_estimators_run=FALSE,summary=summary),file.path(out,"rebuild_status.json"),
  auto_unbox=TRUE,pretty=TRUE)
cat("PASS: local contract rebuilt and audited; no estimator was fitted.\n",
    "This does not certify identity with the unavailable original vendor snapshot.\n",sep="")
