# Narrow, independently versioned empirical supplement. No simulated estimator
# or tuning code is changed. The only supported external cells are the reviewed
# WAMU OTC transition and Safeway's disclosed merger-date CVR fair values.
supplement_read <- function(path) {
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "",
           colClasses = "character")
}
supplement_number <- function(x) suppressWarnings(as.numeric(x))
supplement_assert <- function(ok, message) {
  if (length(ok) != 1L || is.na(ok) || !ok) stop(message, call. = FALSE)
}
supplement_close <- function(x, y, tol = 1e-12) {
  length(x) == length(y) && all(is.finite(x)) && all(is.finite(y)) &&
    all(abs(x - y) <= tol * pmax(1, abs(x), abs(y)))
}
supplement_inputs <- function(folder) {
  source_dir <- file.path(folder, "supplement_sources")
  index_file <- file.path(source_dir, "FILES_SHA256.csv")
  index <- supplement_read(index_file)
  supplement_assert(all(c("path", "bytes", "sha256") %in% names(index)) &&
    nrow(index) > 0L && !anyDuplicated(index$path) &&
    !any(grepl("(^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)|\\\\)", index$path)), "Invalid supplement source index.")
  paths <- file.path(source_dir, index$path)
  supplement_assert(all(file.exists(paths)), "Missing supplement source evidence.")
  for (i in seq_along(paths)) supplement_assert(
    file.info(paths[i])$size == as.numeric(index$bytes[i]) &&
    identical(digest::digest(paths[i], file = TRUE, algo = "sha256"), index$sha256[i]),
    paste("Supplement source identity mismatch:", index$path[i]))
  get <- function(path) {
    supplement_assert(path %in% index$path, paste("Unindexed evidence:", path))
    supplement_read(file.path(source_dir, path))
  }
  list(get = get, paths = c(source_index = index_file, setNames(paths, paste0("supplement_", index$path))))
}

supplement_expected <- function(folder) {
  inputs <- supplement_inputs(folder)
  daily <- inputs$get("wamu_compustat/comp_daily.csv")
  issue <- daily[daily$gvkey == "016243" & daily$iid == "01", , drop = FALSE]
  issue <- issue[order(issue$datadate), , drop = FALSE]
  expected_dates <- c("2008-09-22", "2008-09-23", "2008-09-24", "2008-09-25", "2008-09-26",
                      "2008-09-29", "2008-09-30", "2008-10-01", "2008-10-02", "2008-10-03")
  supplement_assert(identical(issue$datadate, expected_dates) &&
    all(issue$cusip == "939322103") && all(issue$curcdd == "USD") &&
    all(issue$prcstd == "3") && all(supplement_number(issue$cshtrd) > 0),
    "WAMU same-issue dates/currency/price-status/volume evidence failed.")
  lookup <- inputs$get("wamu_lookups/price_status_lookup.csv")
  supplement_assert(identical(lookup$prcstddesc[lookup$prcstdcd == "3"], "High, Low, Close"),
                    "Price status 3 lacks the archived vendor close definition.")
  links <- inputs$get("wamu_compustat/ccm_links.csv")
  link <- links[links$gvkey == "016243" & links$liid == "01" & links$lpermno == "81593", , drop = FALSE]
  supplement_assert(nrow(link) == 1L && link$linktype == "LC" && link$linkprim == "P" &&
    link$linkdt <= "2008-09-22" && link$linkenddt == "2008-09-26", "WAMU dated CCM bridge failed.")
  names <- inputs$get("wamu_followup/legacy_dsenames.csv")
  after <- names[names$namedt == "2008-09-29", , drop = FALSE]
  supplement_assert(nrow(after) == 1L && after$permno == "81593" && after$ncusip == "93932210" &&
    after$shrcd == "11" && after$nameendt >= "2008-09-30", "WAMU post-exchange common issue identity failed.")
  legacy <- inputs$get("wamu_followup/legacy_dsf.csv")
  pre <- match(expected_dates[1:5], legacy$date)
  prices <- supplement_number(issue$prccd)
  adjustment <- supplement_number(issue$ajexdi)
  total_factor <- supplement_number(issue$trfd)
  supplement_assert(!anyNA(pre) && supplement_close(prices[1:5], abs(supplement_number(legacy$prc[pre]))),
                    "Compustat/CRSP overlapping price basis differs.")
  supplement_assert(all(is.finite(prices) & prices > 0) && all(adjustment == 1) &&
    all(total_factor == total_factor[1]) && all(is.finite(total_factor) & total_factor > 0),
    "WAMU price/adjustment/total-return factors need further corporate-action review.")
  index <- (prices / adjustment) * total_factor
  computed <- index[-1L] / index[-length(index)] - 1
  supplement_assert(supplement_close(computed[1:4], supplement_number(legacy$ret[pre[2:5]]), 5.1e-7),
                    "Compustat/CRSP overlapping returns differ beyond six-decimal source precision.")
  wamu_returns <- computed[match(c("2008-09-29", "2008-09-30"), issue$datadate[-1L])]
  supplement_assert(supplement_close(prod(1 + wamu_returns), index[7] / index[5]),
                    "WAMU two-day total-return compounding failed.")

  values <- inputs$get("safeway/merger_date_fair_values.csv")
  supplement_assert(identical(values$component, c("cash", "PDC_CVR", "Casa_Ley_CVR")) &&
    identical(values$valuation_date, rep("2015-01-30", 3)) && all(values$currency == "USD") &&
    supplement_close(supplement_number(values$value_per_share), c(34.92, .0488, 1.0149)),
    "Safeway contemporaneous disclosed fair-value components differ from reviewed evidence.")
  original <- inputs$get("focused_76149/focused_76149.csv")
  payoff <- original[original$permno == "76149" & original$dlycaldt == "2015-01-30", , drop = FALSE]
  supplement_assert(nrow(payoff) == 1 && payoff$dlydelflg == "Y" && payoff$dlyretmissflg == "MV" &&
    payoff$dlyprevdt == "2015-01-29" && supplement_close(supplement_number(payoff$dlyprevprc), 35.1) &&
    supplement_close(supplement_number(payoff$dlynonorddivamt), 34.92) &&
    supplement_close(supplement_number(payoff$dlyorddivamt), 0) &&
    supplement_close(supplement_number(payoff$dlyprc), 0) &&
    supplement_close(supplement_number(payoff$dlyret), 34.92 / 35.1 - 1, 5.1e-7),
    "Safeway source cash/previous price/MV evidence mismatch.")
  final_value <- sum(supplement_number(values$value_per_share))
  safeway_return <- final_value / supplement_number(payoff$dlyprevprc) - 1
  ledger <- data.frame(asset = c("perm_81593", "perm_81593", "perm_76149"),
    date = c("2008-09-29", "2008-09-30", "2015-01-30"),
    action = c("external_observed_total_return", "external_observed_total_return", "disclosed_terminal_fair_value"),
    source_raw_return = c(NA_real_, NA_real_, supplement_number(payoff$dlyret)),
    supplement_raw_return = c(wamu_returns, safeway_return),
    source_quality = 0L, supplement_quality = c(1L, 1L, 2L),
    evidence_date = c("2008-09-29", "2008-09-30", "2015-01-30"),
    information_basis = c(rep("Historical observation date; current 2026-11-24 WRDS vendor vintage, not a 2008 publication snapshot", 2),
      "Issuer merger-date announcement published 2015-01-30 at 08:35 ET; before the valuation close"),
    source_id = c("comp.secd:016243:01:2008-09-29", "comp.secd:016243:01:2008-09-30",
                  "SEC:86144:000119312515027415:EX99.1:2015-01-30"),
    interpretation = c(rep("Observed OTC total return; preserved issue identity and original CRSP missing flags", 2),
      "Nontransferable CVR disclosed tax fair value; valuation benchmark, not tradable cash or actual later payout"),
    stringsAsFactors = FALSE)
  list(ledger = ledger, source_files = inputs$paths,
       wamu_two_day_return = prod(1 + wamu_returns) - 1,
       safeway_final_fair_value = final_value)
}

validate_documented_supplements <- function(folder, raw, quality, dates, assets, events) {
  source_manifest <- jsonlite::fromJSON(file.path(folder, "source_manifest.json"))
  supplement_assert(identical(source_manifest$schema, "wrds_documented_daily_v2") &&
    identical(source_manifest$external_source_index_sha256,
      digest::digest(file.path(folder, "supplement_sources", "FILES_SHA256.csv"), file = TRUE, algo = "sha256")),
    "Supplement source index differs from the contract manifest anchor.")
  expected <- supplement_expected(folder)
  ledger_file <- file.path(folder, "external_supplements.csv")
  ledger <- read.csv(ledger_file, stringsAsFactors = FALSE, na.strings = "")
  target <- expected$ledger
  supplement_assert(identical(names(ledger), names(target)) && nrow(ledger) == 3L,
                    "Unsupported external supplement ledger structure.")
  for (name in setdiff(names(target), c("source_raw_return", "supplement_raw_return"))) {
    supplement_assert(identical(as.character(ledger[[name]]), as.character(target[[name]])),
                      paste("Supplement ledger differs:", name))
  }
  supplement_assert(identical(is.na(ledger$source_raw_return), is.na(target$source_raw_return)) &&
    supplement_close(ledger$source_raw_return[!is.na(target$source_raw_return)],
                     target$source_raw_return[!is.na(target$source_raw_return)]) &&
    supplement_close(ledger$supplement_raw_return, target$supplement_raw_return),
    "Supplement returns do not follow their archived source formula.")
  idx <- cbind(match(as.Date(target$date), dates), match(target$asset, assets))
  supplement_assert(!anyNA(idx) && supplement_close(raw[idx], target$supplement_raw_return) &&
    identical(as.integer(quality[idx]), as.integer(target$supplement_quality)), "Supplement panel/quality mismatch.")
  original <- .wrds_align_panel(portfolio_read_returns(file.path(folder, "raw_ciz_unadjusted_returns.csv")),
                                 dates, assets, "original CIZ")$returns
  supplement_assert(identical(is.na(original[idx]), is.na(target$source_raw_return)) &&
    supplement_close(original[idx][!is.na(target$source_raw_return)],
                     target$source_raw_return[!is.na(target$source_raw_return)]), "Original CIZ cells were not preserved.")
  halt <- read.csv(file.path(folder, "valuation_adjustments.csv"), stringsAsFactors = FALSE)
  supplement_assert(nrow(halt) == 2L && identical(sort(paste(halt$date, halt$asset)),
    c("2020-11-06 perm_76841", "2020-11-09 perm_76841")), "Only the reviewed BIIB halt cells are supported.")
  halt_idx <- cbind(match(as.Date(halt$date), dates), match(halt$asset, assets))
  supplement_assert(!anyNA(halt_idx) && identical(is.na(original[halt_idx]), is.na(halt$source_raw_return)) &&
    supplement_close(original[halt_idx][!is.na(halt$source_raw_return)],
                     halt$source_raw_return[!is.na(halt$source_raw_return)]),
    "Halt source return differs from the preserved original CIZ panel.")
  allowed <- c(paste(target$date, target$asset), paste(halt$date, halt$asset))
  changed <- which(xor(is.na(original), is.na(raw)) |
    (!is.na(original) & !is.na(raw) & abs(original - raw) > 1e-12), arr.ind = TRUE)
  supplement_assert(all(paste(as.character(dates[changed[, 1L]]), assets[changed[, 2L]]) %in% allowed),
                    "Unrecorded changes outside the two reviewed halt cells and three supplement cells.")
  original_quality_file <- file.path(folder, "original_ciz_return_validity.csv")
  original_quality <- .wrds_align_panel(portfolio_read_returns(original_quality_file),
                                         dates, assets, "original CIZ validity")$returns
  quality_changed <- which(xor(is.na(original_quality), is.na(quality)) |
    (!is.na(original_quality) & !is.na(quality) & original_quality != quality), arr.ind = TRUE)
  supplement_assert(all(paste(as.character(dates[quality_changed[, 1L]]), assets[quality_changed[, 2L]]) %in% allowed) &&
    identical(as.integer(original_quality[idx]), as.integer(target$source_quality)) &&
    identical(as.integer(original_quality[halt_idx]), as.integer(halt$source_quality)),
    "Unrecorded original validity changes or incorrect supplement source quality.")
  safeway <- events[events$asset == "perm_76149" & events$payoff_date == as.Date("2015-01-30"), , drop = FALSE]
  supplement_assert(nrow(safeway) == 1L && isTRUE(safeway$terminal_verified) &&
    supplement_close(safeway$payoff_return, target$supplement_raw_return[3]) &&
    safeway$source_id == target$source_id[3] && grepl("nontransferable", safeway$liquidation_convention),
    "Safeway terminal event lacks its explicit nontradable fair-value convention.")
  list(rows = nrow(ledger), files = c(external_supplements = ledger_file,
       original_ciz_returns = file.path(folder, "raw_ciz_unadjusted_returns.csv"),
       original_ciz_validity = original_quality_file, expected$source_files))
}
