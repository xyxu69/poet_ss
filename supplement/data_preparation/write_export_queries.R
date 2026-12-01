#!/usr/bin/env Rscript
# Generate read-only WRDS PostgreSQL COPY queries, not database connections.
# Relation/column names follow the research exports obtained on 2026-11-24.
# A current WRDS catalog and access entitlements must be checked by the reader.
empirical_export_queries <- function() {
  query <- list()
  add <- function(file, sql) query[[file]] <<- sql
  members <- paste(
    "SELECT DISTINCT permno FROM crsp_a_indexes.dsp500list_v2",
    "WHERE mbrstartdt < DATE '2024-01-01'",
    "AND (mbrenddt >= DATE '1995-01-01' OR mbrenddt IS NULL)")
  for (year in 1995:2023) add(sprintf("daily/daily_%d.csv", year), sprintf(paste(
    "SELECT d.permno,d.dlycaldt,d.dlyret,d.dlydelflg,",
    "d.dlyretdurflg,d.dlyretmissflg,d.dlyprc,d.dlyprcflg,",
    "d.dlyprevdt,d.dlyprevprc,d.dlyprevprcflg,d.tradingstatusflg,",
    "d.conditionaltype,d.primaryexch,d.securitytype,d.securitysubtype,",
    "d.sharetype,d.usincflg,d.issuertype,d.dlyretx,d.dlyreti,",
    "d.dlydistretflg,d.dlyorddivamt,d.dlynonorddivamt",
    "FROM crsp_a_stock.dsf_v2 d JOIN (%s) m ON d.permno=m.permno",
    "WHERE d.dlycaldt >= DATE '%d-01-01' AND d.dlycaldt < DATE '%d-01-01'"),
    members, year, year+1L))
  add("membership.csv", paste("SELECT * FROM crsp_a_indexes.dsp500list_v2",
    "WHERE mbrstartdt < DATE '2024-01-01'",
    "AND (mbrenddt >= DATE '1995-01-01' OR mbrenddt IS NULL)"))
  add("delists_anymember.csv", paste("SELECT d.* FROM crsp_a_stock.stkdelists d",
    "WHERE d.delistingdt BETWEEN DATE '1995-01-01' AND DATE '2023-12-31'",
    "AND d.permno IN (", members, ")"))
  add("calendar.csv", paste("SELECT * FROM crsp_a_stock.metaexchangecalendar",
    "WHERE caldt BETWEEN DATE '1995-01-01' AND DATE '2023-12-31'"))
  add("rf.csv", paste("SELECT date,rf FROM ff.factors_daily",
    "WHERE date BETWEEN DATE '1995-01-01' AND DATE '2023-12-31'"))
  add("metadata_columns.csv", paste("SELECT table_schema,table_name,column_name,data_type",
    "FROM information_schema.columns",
    "WHERE table_schema IN ('crsp_a_stock','crsp_a_indexes','ff','ff_all')"))
  add("wamu_followup/legacy_dsedelist.csv",
    "SELECT * FROM crsp_a_stock.dsedelist WHERE permno=81593 ORDER BY dlstdt")
  add("wamu_followup/ciz_stkdelists.csv",
    "SELECT * FROM crsp_a_stock.stkdelists WHERE permno=81593 ORDER BY delistingdt")
  add("wamu_followup/legacy_dsf.csv", paste(
    "SELECT permno,date,prc,ret,retx,bid,ask,openprc,vol,cfacpr,cfacshr",
    "FROM crsp_a_stock.dsf WHERE permno=81593",
    "AND date BETWEEN '2008-09-22' AND '2008-10-03' ORDER BY date"))
  add("wamu_followup/legacy_dsenames.csv", paste(
    "SELECT * FROM crsp_a_stock.dsenames WHERE permno=81593",
    "AND namedt <= '2008-10-10' AND nameendt >= '2008-09-01' ORDER BY namedt"))
  add("wamu_followup/ciz_securityinfohist.csv", paste(
    "SELECT * FROM crsp_a_stock.stksecurityinfohist WHERE permno=81593",
    "AND secinfostartdt <= '2008-10-10' AND secinfoenddt >= '2008-09-01'",
    "ORDER BY secinfostartdt"))
  add("wamu_followup/comp_ccm_metadata.csv", paste(
    "SELECT table_schema,table_name,column_name,data_type FROM information_schema.columns",
    "WHERE (table_schema LIKE 'comp%' AND table_name IN ('secd','security','securd'))",
    "OR (table_schema LIKE 'crsp%' AND table_name='ccmxpf_linktable')",
    "ORDER BY table_schema,table_name,ordinal_position"))
  add("wamu_compustat/ccm_links.csv", paste(
    "SELECT * FROM crsp_a_ccm.ccmxpf_linktable WHERE lpermno=81593 ORDER BY gvkey,liid,linkdt"))
  add("wamu_compustat/comp_security.csv", paste(
    "SELECT * FROM comp.security WHERE gvkey IN",
    "(SELECT gvkey FROM crsp_a_ccm.ccmxpf_linktable WHERE lpermno=81593)",
    "OR cusip LIKE '93932210%' ORDER BY gvkey,iid"))
  add("wamu_compustat/comp_daily.csv", paste(
    "SELECT * FROM comp.secd WHERE gvkey IN",
    "(SELECT gvkey FROM crsp_a_ccm.ccmxpf_linktable WHERE lpermno=81593)",
    "AND datadate BETWEEN '2008-09-22' AND '2008-10-03' ORDER BY gvkey,iid,datadate"))
  add("wamu_compustat/comp_reference_metadata.csv", paste(
    "SELECT table_schema,table_name,column_name,data_type FROM information_schema.columns",
    "WHERE table_schema IN ('comp','comp_na_daily_all','crsp_a_ccm')",
    "AND (lower(table_name) LIKE '%prc%stat%' OR lower(table_name) LIKE '%exchg%'",
    "OR lower(column_name) IN ('prcstdcd','prcstddesc'))",
    "ORDER BY table_schema,table_name,ordinal_position"))
  add("wamu_lookups/price_status_lookup.csv", "SELECT * FROM comp.r_prc_stat ORDER BY prcstdcd")
  add("wamu_lookups/exchange_tier_lookup.csv", "SELECT * FROM comp.r_exchgtier ORDER BY exchg,exchgtier")
  add("wamu_lookups/exchange_reference_metadata.csv", paste(
    "SELECT table_schema,table_name,column_name,data_type FROM information_schema.columns",
    "WHERE table_schema='comp' AND (lower(table_name) LIKE '%exch%'",
    "OR lower(column_name) IN ('exchgcd','exchgdesc')) ORDER BY table_name,ordinal_position"))
  add("event_identity_lookups/exchange_code_lookup.csv", "SELECT * FROM comp.r_ex_codes ORDER BY exchgcd")
  add("event_identity_lookups/names_76149.csv", paste(
    "SELECT * FROM crsp_a_stock.dsenames WHERE permno=76149",
    "AND namedt <= '2015-02-06' AND nameendt >= '2015-01-26' ORDER BY namedt"))
  add("focused_76149/focused_76149.csv", paste(
    "SELECT * FROM crsp_a_stock.dsf_v2 WHERE permno=76149",
    "AND dlycaldt BETWEEN '2015-01-26' AND '2015-02-06' ORDER BY dlycaldt"))
  add("focused_76149/delists_76149.csv", paste(
    "SELECT * FROM crsp_a_stock.stkdelists WHERE permno=76149",
    "AND delistingdt BETWEEN '2015-01-26' AND '2015-02-06' ORDER BY delistingdt"))
  data.frame(csv_file=names(query), sql=unname(unlist(query)), stringsAsFactors=FALSE)
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if (identical(args, "--help")) {
    cat("Rscript supplement/data_preparation/write_export_queries.R --out=private/queries\n",
        "Writes read-only SQL and an export manifest; does not connect or download.\n", sep="")
    quit(status=0L)
  }
  if (length(args)!=1L || !grepl("^--out=.+",args)) stop("Required: --out=NEW_DIRECTORY; or --help")
  out <- sub("^--out=", "", args)
  if(dir.exists(out) && length(list.files(out, all.files=TRUE, no..=TRUE))) stop("Output must be new or empty.")
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  queries <- empirical_export_queries()
  queries$sql_file <- sub("[.]csv$", ".sql", queries$csv_file)
  for(i in seq_len(nrow(queries))) {
    file <- file.path(out,queries$sql_file[i])
    dir.create(dirname(file), recursive=TRUE, showWarnings=FALSE)
    writeLines(c("-- Read-only export. Authentication is managed by the reader.",
      paste0("COPY (",queries$sql[i],") TO STDOUT WITH (FORMAT CSV, HEADER TRUE);")),file)
  }
  write.csv(queries[c("sql_file","csv_file")],file.path(out,"query_manifest.csv"),row.names=FALSE)
  cat(nrow(queries)," read-only queries written. No database connection was made.\n",sep="")
}
