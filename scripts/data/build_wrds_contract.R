# R-only, credential-free standardisation of preserved WRDS exports.
# Source this file and call build_wrds_contract() after the actual schema/export
# names are confirmed. It never queries credentials or changes original exports.

wrds_read_export <- function(path) {
  if (grepl("[.]rds$", path, ignore.case = TRUE)) return(as.data.frame(readRDS(path)))
  header_connection <- if (grepl("[.]gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  header <- names(read.csv(text = readLines(header_connection, n = 1L), nrows = 0L, check.names = FALSE))
  close(header_connection)
  # All-literal-NA columns otherwise infer logical NA even with na.strings="".
  # Preserve source flags as characters before automatic type inference.
  flag_columns <- header[grepl("(flg|flag|type)$", tolower(header))]
  character_classes <- setNames(rep("character", length(flag_columns)), flag_columns)
  if (grepl("[.]gz$", path, ignore.case = TRUE) && !requireNamespace("R.utils", quietly = TRUE)) {
    connection <- gzfile(path, "rt")
    on.exit(close(connection))
    return(read.csv(connection, na.strings = "", check.names = FALSE, stringsAsFactors = FALSE,
                    colClasses = character_classes))
  }
  # Literal "NA" is an actual CRSP Not Applicable flag, not necessarily missing.
  as.data.frame(data.table::fread(path, na.strings = "", check.names = FALSE,
                                 colClasses = character_classes, showProgress = FALSE))
}

wrds_export_columns <- function(x, required, label) {
  names(x) <- tolower(names(x))
  if (length(setdiff(required, names(x)))) stop(label, " lacks: ", paste(setdiff(required, names(x)), collapse = ", "))
  x
}

wrds_flag_not_missing <- function(x) !is.na(x) & trimws(as.character(x)) == "NA"

wrds_ciz_quality <- function(daily, calendar) {
  daily <- wrds_export_columns(daily, c("permno", "dlycaldt", "dlyret", "dlydelflg",
                                        "dlyretdurflg", "dlyretmissflg"), "daily")
  day <- as.Date(daily$dlycaldt)
  ret <- as.numeric(daily$dlyret)
  miss_ok <- wrds_flag_not_missing(daily$dlyretmissflg)
  ordinary <- is.finite(ret) & ret >= -1 & miss_ok & daily$dlydelflg == "N" &
    daily$dlyretdurflg %in% c("D1", "D2", "D3", "D4", "DU")
  terminal <- is.finite(ret) & ret >= -1 & miss_ok & daily$dlydelflg == "Y"
  ordinary[is.na(ordinary)] <- FALSE
  terminal[is.na(terminal)] <- FALSE
  # D1-D4/DU all span ONE TRADING DAY. P1-P9 are multiple trading days.
  # Official source: https://www.crsp.org/wp-content/uploads/appendix/FlagType_RD.html
  # DD is the special delist duration and is evaluated through the event ledger.
  previous_mismatch <- rep(FALSE, nrow(daily))
  if ("dlyprevdt" %in% names(daily)) {
    index <- match(day, calendar)
    prev <- as.Date(daily$dlyprevdt)
    at <- which(ordinary & !is.na(index) & index > 1L)
    previous_mismatch[at] <- is.na(prev[at]) | prev[at] != calendar[index[at] - 1L]
    ordinary[previous_mismatch] <- FALSE
  }
  code <- rep(0L, nrow(daily))
  code[ordinary] <- 1L
  code[terminal] <- 2L
  list(code = code, previous_mismatch = previous_mismatch)
}

build_wrds_contract <- function(daily_files, membership_file, calendar_file, rf_file,
                                 delists_file, out_dir, source_tables,
                                 extraction_utc, calendar_date_col = "date", rf_date_col = "date",
                                 start = "1995-01-01", end = "2023-12-31",
                                 allow_valued_closed = TRUE) {
  stopifnot(requireNamespace("data.table", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = FALSE))) {
    stop("Choose a new empty output directory; existing data are not overwritten.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  membership <- wrds_read_export(membership_file)
  names(membership) <- tolower(names(membership))
  if (all(c("mbrstartdt", "mbrenddt") %in% names(membership))) {
    membership$start <- membership$mbrstartdt
    membership$ending <- membership$mbrenddt
  }
  membership <- wrds_export_columns(membership, c("permno", "start", "ending"), "membership")
  membership$start <- as.Date(membership$start)
  membership$ending <- as.Date(membership$ending)
  membership <- unique(membership[membership$start <= as.Date(end) &
                         (is.na(membership$ending) | membership$ending >= as.Date(start)), c("permno", "start", "ending")])
  if (anyNA(membership$permno) || anyNA(membership$start)) stop("Invalid membership records.")
  ids <- sort(unique(as.integer(membership$permno)))
  assets <- paste0("perm_", ids)
  cal <- wrds_read_export(calendar_file)
  names(cal) <- tolower(names(cal))
  if ("tradingflg" %in% names(cal)) cal <- cal[!is.na(cal$tradingflg) & cal$tradingflg == "Y", , drop = FALSE]
  calendar <- sort(unique(as.Date(cal[[tolower(calendar_date_col)]])))
  calendar <- calendar[calendar >= as.Date(start) & calendar <= as.Date(end)]
  if (!length(calendar) || anyNA(calendar)) stop("Empty/invalid market calendar.")
  risk_free <- wrds_read_export(rf_file)
  names(risk_free) <- tolower(names(risk_free))
  rf_dates <- as.Date(risk_free[[tolower(rf_date_col)]])
  if (anyNA(rf_dates) || anyDuplicated(rf_dates)) stop("Invalid rf dates.")
  rf <- as.numeric(risk_free$rf[match(calendar, rf_dates)])
  if (any(!is.finite(rf))) stop("Risk-free data do not cover calendar.")
  raw <- quality <- matrix(NA_real_, length(calendar), length(ids), dimnames = list(NULL, assets))
  seen <- matrix(FALSE, length(calendar), length(ids))
  flag_counts <- list()
  exception_rows <- list()
  event_rows <- list()
  for (k in seq_along(daily_files)) {
    daily <- wrds_read_export(daily_files[k])
    names(daily) <- tolower(names(daily))
    daily$dlycaldt <- as.Date(daily$dlycaldt)
    daily <- daily[daily$permno %in% ids & daily$dlycaldt >= min(calendar) & daily$dlycaldt <= max(calendar), , drop = FALSE]
    if (!nrow(daily)) next
    idx <- cbind(match(daily$dlycaldt, calendar), match(daily$permno, ids))
    if (anyNA(idx) || anyDuplicated(paste(idx[, 1L], idx[, 2L]))) stop("Noncalendar or duplicate daily source rows.")
    if (any(seen[idx])) stop("Overlapping daily export files contain duplicate source observations.")
    seen[idx] <- TRUE
    qc <- wrds_ciz_quality(daily, calendar)
    raw[idx] <- as.numeric(daily$dlyret)
    quality[idx] <- qc$code
    counts <- as.data.frame(table(daily$dlydelflg, daily$dlyretdurflg, daily$dlyretmissflg,
                                  useNA = "ifany"), stringsAsFactors = FALSE)
    names(counts) <- c("dlydelflg", "dlyretdurflg", "dlyretmissflg", "n")
    counts <- counts[counts$n > 0L, ]
    counts$source_file <- basename(daily_files[k])
    flag_counts[[k]] <- counts
    bad <- which(qc$code == 0L)
    if (length(bad)) {
      exceptions <- daily[bad, , drop = FALSE]
      exceptions$previous_calendar_mismatch <- qc$previous_mismatch[bad]
      exception_rows[[k]] <- exceptions
    }
    event_rows[[k]] <- daily[!is.na(daily$dlydelflg) & daily$dlydelflg == "Y", , drop = FALSE]
    rm(daily)
  }
  del <- wrds_export_columns(wrds_read_export(delists_file),
           c("permno", "delistingdt", "deldlydt", "delret", "delretmisstype", "delactiontype",
             "delstatustype", "delpaymenttype", "delreasontype"), "delists")
  del$delistingdt <- as.Date(del$delistingdt)
  del$deldlydt <- as.Date(del$deldlydt)
  del <- del[del$permno %in% ids & !is.na(del$delistingdt) & del$delistingdt >= as.Date(start) &
               del$delistingdt <= as.Date(end), , drop = FALSE]
  del$asset <- if (nrow(del)) paste0("perm_", del$permno) else character()
  idx <- cbind(match(del$deldlydt, calendar), match(del$permno, ids))
  inside <- !is.na(idx[, 1L]) & !is.na(idx[, 2L])
  del$source_daily_return <- rep(NA_real_, nrow(del))
  del$source_quality <- rep(NA_real_, nrow(del))
  del$source_daily_return[inside] <- raw[idx[inside, , drop = FALSE]]
  del$source_quality[inside] <- quality[idx[inside, , drop = FALSE]]
  final_payment <- del$delstatustype == "FPAY"
  valued_closed <- isTRUE(allow_valued_closed) & del$delstatustype == "VCL" & del$delpaymenttype == "PRCF"
  worthless_closed <- del$delstatustype %in% c("NFC", "NDC") & is.finite(del$delret) & abs(del$delret + 1) < 1e-12
  usable_value <- is.finite(del$delret) & del$delret >= -1 &
    wrds_flag_not_missing(del$delretmisstype) & is.finite(del$source_daily_return) &
    abs(del$source_daily_return - del$delret) <= 1e-10 * pmax(1, abs(del$delret)) &
    !is.na(del$source_quality) & del$source_quality == 2L
  verified <- usable_value & (final_payment | valued_closed | worthless_closed)
  verified[is.na(verified)] <- FALSE
  del$terminal_verified <- verified
  del$source_id <- if (nrow(del)) paste("crsp_a_stock.stkdelists", del$permno, del$delistingdt, sep = ":") else character()
  del$liquidation_convention <- ifelse(valued_closed,
    "Liquidate at CRSP recorded final off-exchange valuation; use CIZ source date; not actual settlement",
    ifelse(worthless_closed, "CRSP verified zero terminal value; source-date loss then cash sleeve",
      "Liquidate cash/noncash final consideration at CRSP recorded valuation; use CIZ source date"))
  # No terminal return is added: it is already present in raw CIZ DlyRet.
  terminal <- data.frame(asset = del$asset[inside], payoff_date = del$deldlydt[inside],
                          payoff_return = del$source_daily_return[inside], terminal_verified = verified[inside],
                          source_id = del$source_id[inside],
                          liquidation_convention = del$liquidation_convention[inside])
  # Only final extinguishment of the old security belongs to PERMANENT cessation.
  # Off-exchange transfers (GDR/VCL) or temporary halts are not made permanent here.
  permanently_ended <- del$delactiontype %in% c("MER", "GEX", "GLI") &
    del$delstatustype %in% c("FPAY", "NFC", "NDC")
  permanently_ended[is.na(permanently_ended)] <- FALSE
  inactive <- data.frame(asset = del$asset[permanently_ended],
                          inactive_from = del$delistingdt[permanently_ended] + 1L,
                          known_date = del$delistingdt[permanently_ended],
                          evidence_id = if (any(permanently_ended)) paste0(del$source_id[permanently_ended], ":recorded_exchange_cessation") else character())
  write <- function(x, name) data.table::fwrite(x, file.path(out_dir, name), na = "", quote = "auto")
  write(data.frame(date = calendar, raw, check.names = FALSE), "raw_anymember_returns.csv")
  write(data.frame(date = calendar, quality, check.names = FALSE), "daily_return_validity.csv")
  write(data.frame(asset = paste0("perm_", membership$permno), start = membership$start,
                    ending = membership$ending), "membership.csv")
  write(data.frame(date = calendar), "calendar.csv")
  write(data.frame(date = calendar, rf = rf), "risk_free.csv")
  write(inactive, "known_inactive.csv")
  write(terminal, "terminal_events.csv")
  write(del, "delisting_review.csv")
  write(data.table::rbindlist(flag_counts, fill = TRUE), "source_flag_counts.csv")
  exception_table <- data.table::rbindlist(exception_rows, fill = TRUE)
  if (!ncol(exception_table)) exception_table <- data.frame(permno = integer(), dlycaldt = character(), issue = character())
  write(exception_table, "source_unusable_rows.csv")
  write(data.table::rbindlist(event_rows, fill = TRUE), "source_delisting_daily_rows.csv")
  source_files <- c(daily_files, membership_file, calendar_file, rf_file, delists_file)
  provenance <- data.frame(file = normalizePath(source_files, winslash = "/", mustWork = TRUE),
                            md5 = unname(tools::md5sum(source_files)),
                            bytes = file.info(source_files)$size)
  write(provenance, "raw_source_provenance.csv")
  manifest <- list(schema = "wrds_ciz_daily_v1", return_units = "decimal", rf_units = "decimal",
                    return_convention = "CIZ_source_date", terminal_policy = "verified_final_valuation_then_cash",
                    extraction_utc = extraction_utc, source_tables = source_tables,
                    source_format = "CIZ", source_return = "DlyRet; legacy DLRET not added",
                    ordinary_one_trading_day_flags = c("D1", "D2", "D3", "D4", "DU"),
                    terminal_rule = "FPAY; optional VCL/PRCF; or verified -1 with NFC/NDC; finite matching source return required",
                    permanent_status_rule = "MER/GEX/GLI and closed terminal status only; recorded exchange cessation date, not future payoff value",
                    temporary_halts = "Not mapped to permanent status; unresolved daily returns remain unavailable",
                    actual_settlement_reconstruction = FALSE,
                    authoritative_references = c("https://www.crsp.org/wp-content/uploads/appendix/FlagType_RD.html",
                      "https://www.crsp.org/wp-content/uploads/appendix/FlagType_RM.html",
                      "https://www.crsp.org/wp-content/uploads/DelistCode.html",
                      "https://www.crsp.org/wp-content/uploads/appendix/FlagType_MU.html"))
  jsonlite::write_json(manifest, file.path(out_dir, "source_manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  list(raw_file = file.path(out_dir, "raw_anymember_returns.csv"), contract_dir = out_dir,
       dimensions = dim(raw), finite_returns = sum(is.finite(raw)),
       verified_terminal_events = sum(verified), unresolved_terminal_events = sum(!verified & inside),
       permanent_cease_records = nrow(inactive))
}
