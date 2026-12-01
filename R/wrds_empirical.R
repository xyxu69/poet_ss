# Pure R adapters for audited WRDS records. These do not query a database, guess
# missing outcomes, or modify an input file. Source-to-contract mapping is explicit.

.wrds_require_columns <- function(x, columns, label) {
  if (!is.data.frame(x) || length(setdiff(columns, names(x)))) {
    stop(label, " must contain: ", paste(columns, collapse = ", "))
  }
}

.wrds_dates <- function(x, label, allow_na = FALSE) {
  if (!length(x)) return(as.Date(character()))
  out <- as.Date(x)
  if (!allow_na && anyNA(out)) stop(label, " contains invalid/missing dates.")
  out
}

wrds_continuous_membership <- function(assets, membership, start, end) {
  # Intervals are inclusive calendar-date membership intervals. Missing ending
  # means currently open, not that a known historical exit should be ignored.
  .wrds_require_columns(membership, c("asset", "start", "ending"), "membership")
  first <- .wrds_dates(start, "start")
  last <- .wrds_dates(end, "end")
  if (length(first) != 1L || length(last) != 1L || last < first) stop("Invalid membership window.")
  membership$start <- .wrds_dates(membership$start, "membership start")
  membership$ending <- .wrds_dates(membership$ending, "membership ending", TRUE)
  if (any(!is.na(membership$ending) & membership$ending < membership$start)) {
    stop("Membership ending precedes its start.")
  }
  vapply(as.character(assets), function(asset) {
    rows <- membership[as.character(membership$asset) == asset, , drop = FALSE]
    if (!nrow(rows)) return(FALSE)
    lo <- as.numeric(rows$start)
    hi <- as.numeric(rows$ending)
    hi[is.na(hi)] <- Inf
    o <- order(lo, hi)
    covered <- as.numeric(first) - 1
    for (i in o) {
      if (hi[i] < as.numeric(first)) next
      if (lo[i] > covered + 1) break
      covered <- max(covered, hi[i])
      if (covered >= as.numeric(last)) return(TRUE)
    }
    FALSE
  }, logical(1L))
}

wrds_month_universe <- function(train, training_dates, membership, calendar,
                                month, train_months = 120L,
                                known_inactive = NULL) {
  train <- as.matrix(train)
  if (!is.numeric(train) || is.null(colnames(train)) || anyDuplicated(colnames(train))) {
    stop("train must be a numeric matrix with unique asset names.")
  }
  training_dates <- .wrds_dates(training_dates, "training_dates")
  calendar <- .wrds_dates(calendar, "calendar")
  month <- .wrds_dates(month, "month")
  if (length(month) != 1L || format(month, "%d") != "01" ||
      length(train_months) != 1L || !is.finite(train_months) || train_months < 1L ||
      train_months != as.integer(train_months)) stop("Invalid month/window.")
  if (nrow(train) != length(training_dates) || anyDuplicated(training_dates) ||
      anyDuplicated(calendar) || is.unsorted(training_dates, strictly = TRUE) ||
      is.unsorted(calendar, strictly = TRUE)) stop("Date alignment/order failure.")
  start <- seq(month, by = "-1 month", length.out = train_months + 1L)[train_months + 1L]
  expected <- calendar[calendar >= start & calendar < month]
  expected_months <- format(seq(start, by = "month", length.out = train_months), "%Y-%m")
  if (length(setdiff(expected_months, unique(format(expected, "%Y-%m"))))) {
    stop("Independent market calendar lacks at least one full training month.")
  }
  ii <- which(training_dates >= start & training_dates < month)
  if (length(expected) < 2L || !identical(training_dates[ii], expected)) {
    stop("Training dates do not exactly match the independent market calendar.")
  }
  continuous <- wrds_continuous_membership(colnames(train), membership, start, month - 1L)
  observed <- colSums(!is.finite(train[ii, , drop = FALSE])) == 0L
  inactive <- rep(FALSE, ncol(train))
  # This input contains PERMANENT cessation only; never map temporary halts or
  # finite-ended inactive status intervals here. Temporary missing observations
  # remain unresolved in the return flags. 'known_date' is a documented as-of
  # date, not retrospectively inferred from the last nonmissing return. Future
  # terminal event values cannot screen the prior monthly universe.
  if (!is.null(known_inactive)) {
    .wrds_require_columns(known_inactive, c("asset", "inactive_from", "known_date", "evidence_id"), "known_inactive")
    kd <- .wrds_dates(known_inactive$known_date, "known_date")
    active_end <- .wrds_dates(known_inactive$inactive_from, "inactive_from")
    if (anyNA(known_inactive$evidence_id) || any(!nzchar(known_inactive$evidence_id))) {
      stop("Inactive statuses need an evidence_id.")
    }
    ended <- as.character(known_inactive$asset[kd <= max(expected) & active_end <= month])
    inactive <- colnames(train) %in% ended
  }
  chosen <- continuous & observed & !inactive
  list(assets = colnames(train)[chosen], columns = which(chosen), train_rows = ii,
       selection_audit = data.frame(asset = colnames(train), continuous_membership = continuous,
                                    finite_training_returns = observed,
                                    known_inactive_at_rebalance = inactive, selected = chosen,
                                    stringsAsFactors = FALSE),
       training_start = start, decision_close = max(expected))
}

wrds_apply_terminal_cash <- function(raw_returns, dates, rf, terminal_events,
                                      return_type = c("excess", "raw")) {
  # This deliberately requires an already-reviewed event ledger. CIZ DlyDelFlg
  # alone does not establish a final payment. The caller must map source status
  # and valuation records into this contract and preserve that evidence.
  return_type <- match.arg(return_type)
  rr <- as.matrix(raw_returns)
  dates <- .wrds_dates(dates, "evaluation dates")
  if (!is.numeric(rr) || nrow(rr) != length(dates) || !length(dates) ||
      is.null(colnames(rr)) || anyDuplicated(colnames(rr)) || anyDuplicated(dates) ||
      is.unsorted(dates, strictly = TRUE)) stop("Invalid evaluation matrix/date alignment.")
  if (!is.numeric(rf) || length(rf) != length(dates) || any(!is.finite(rf)) || any(rf < -1)) {
    stop("rf must be aligned finite decimal simple daily returns.")
  }
  if (any(is.infinite(rr)) || any(rr[is.finite(rr)] < -1)) {
    stop("Invalid raw simple returns (possibly unconverted CRSP missing codes).")
  }
  .wrds_require_columns(terminal_events,
                        c("asset", "payoff_date", "payoff_return", "terminal_verified",
                          "source_id", "liquidation_convention"), "terminal_events")
  terminal_events$payoff_date <- .wrds_dates(terminal_events$payoff_date, "payoff_date")
  ledger <- list()
  li <- 0L
  for (asset in colnames(rr)) {
    ev <- terminal_events[as.character(terminal_events$asset) == asset &
                           terminal_events$payoff_date <= max(dates), , drop = FALSE]
    if (!nrow(ev)) next
    if (nrow(ev) != 1L) stop("Multiple terminal events for one selected sleeve: ", asset)
    if (!isTRUE(ev$terminal_verified) || !is.finite(ev$payoff_return) ||
        ev$payoff_return < -1 || is.na(ev$source_id) || !nzchar(ev$source_id) ||
        is.na(ev$liquidation_convention) || !nzchar(ev$liquidation_convention)) {
      stop("Unverified/incomplete terminal event for ", asset)
    }
    payoff <- match(ev$payoff_date, dates)
    if (is.na(payoff)) {
      stop("Terminal payoff is outside the selected month's observed evaluation dates for ", asset,
           "; review rebalance eligibility/calendar rather than create a whole-month cash investment.")
    }
    j <- match(asset, colnames(rr))
    if (!is.finite(rr[payoff, j]) ||
        abs(rr[payoff, j] - ev$payoff_return) > 1e-12 * max(1, abs(ev$payoff_return))) {
      stop("Terminal payoff must already appear once, exactly in the raw CIZ return panel: ", asset)
    }
    after <- which(dates > ev$payoff_date)
    if (length(after) && any(is.finite(rr[after, j]))) {
      stop("Post-terminal source returns conflict with cash continuation for ", asset)
    }
    if (length(after)) {
      rr[after, j] <- rf[after]
      li <- li + 1L
      ledger[[li]] <- data.frame(date = as.character(dates[after]), asset = asset,
                                 resolution = "verified_terminal_sleeve_to_cash",
                                 raw_return = rf[after], excess_return = 0,
                                 payoff_date = as.character(ev$payoff_date),
                                 source_id = as.character(ev$source_id),
                                 liquidation_convention = as.character(ev$liquidation_convention),
                                 stringsAsFactors = FALSE)
    }
  }
  missing <- which(!is.finite(rr), arr.ind = TRUE)
  unresolved <- if (nrow(missing)) {
    data.frame(date = as.character(dates[missing[, 1L]]), asset = colnames(rr)[missing[, 2L]],
               issue = "unresolved_out_of_sample_return", stringsAsFactors = FALSE)
  } else data.frame(date = character(), asset = character(), issue = character())
  excess <- sweep(rr, 1L, rf, `-`)
  list(ok = nrow(unresolved) == 0L, raw_returns = rr, excess_returns = excess,
       returns = if (return_type == "excess") excess else rr,
       resolutions = if (length(ledger)) do.call(rbind, ledger) else data.frame(
         date = character(), asset = character(), resolution = character(), raw_return = numeric(),
         excess_return = numeric(), payoff_date = character(), source_id = character(),
         liquidation_convention = character()), unresolved = unresolved)
}

wrds_daily_target_returns <- function(raw_returns, rf, weights) {
  rr <- as.matrix(raw_returns)
  if (!is.numeric(rr) || ncol(rr) != length(weights) || any(!is.finite(rr)) ||
      any(!is.finite(weights)) || abs(sum(weights) - 1) > 1e-10 ||
      length(rf) != nrow(rr) || any(!is.finite(rf))) stop("Invalid complete daily target inputs.")
  raw <- drop(rr %*% weights)
  excess <- drop(sweep(rr, 1L, rf, `-`) %*% weights)
  if (max(abs(raw - excess - rf)) > 1e-12 * max(1, max(abs(raw)))) {
    stop("Self-financing raw/excess identity failed.")
  }
  list(raw = raw, excess = excess, gross_wealth_factor = 1 + raw,
       insolvent = any(1 + raw <= 0))
}

.wrds_align_panel <- function(panel, calendar, assets, label) {
  if (length(setdiff(panel$assets, assets)) || length(setdiff(assets, panel$assets)) ||
      length(setdiff(panel$dates, calendar))) stop(label, " assets/calendar do not match the contract.")
  result <- matrix(NA_real_, length(calendar), length(assets), dimnames = list(NULL, assets))
  result[match(panel$dates, calendar), ] <- panel$returns[, match(assets, panel$assets), drop = FALSE]
  panel$dates <- calendar
  panel$returns <- result
  panel$assets <- assets
  panel
}

wrds_validate_valuation_ledger <- function(ledger, raw, quality, dates, assets) {
  # A documented valuation benchmark may carry the last available mark during a
  # halt, then retain the entire source cumulative return on resumption. These
  # are valuation observations, not an assertion that a halted asset was tradable.
  .wrds_require_columns(ledger, c("group_id", "asset", "date", "action", "source_raw_return",
    "valuation_raw_return", "source_quality", "valuation_quality", "previous_price_date",
    "source_duration_flag", "evidence_id", "evidence_url", "evidence_date", "rule_known_date"),
    "valuation adjustment ledger")
  if (!nrow(ledger)) stop("Adjusted valuation convention requires a nonempty ledger.")
  ledger$date <- .wrds_dates(ledger$date, "valuation ledger dates")
  ledger$previous_price_date <- .wrds_dates(ledger$previous_price_date, "previous price dates")
  evidence_date <- .wrds_dates(ledger$evidence_date, "evidence dates")
  known <- .wrds_dates(ledger$rule_known_date, "valuation rule known dates")
  if (any(evidence_date > ledger$date) || any(known > ledger$date) ||
      anyNA(ledger$asset) || anyDuplicated(paste(ledger$asset, ledger$date)) ||
      anyNA(ledger$group_id) || any(!nzchar(ledger$group_id)) ||
      anyNA(ledger$evidence_id) || any(!nzchar(ledger$evidence_id)) ||
      anyNA(ledger$evidence_url) || any(!grepl("^https://", ledger$evidence_url))) {
    stop("Invalid, duplicate or future-known valuation evidence.")
  }
  idx <- cbind(match(ledger$date, dates), match(ledger$asset, assets))
  if (anyNA(idx) || any(!is.finite(ledger$valuation_raw_return)) ||
      any(ledger$valuation_raw_return < -1) || any(ledger$valuation_quality != 1L) ||
      anyNA(ledger$valuation_quality) || anyNA(ledger$source_quality) ||
      any(ledger$source_quality != 0L) || any(!is.finite(raw[idx])) ||
      any(abs(raw[idx] - ledger$valuation_raw_return) > 1e-12) ||
      anyNA(quality[idx]) || any(quality[idx] != 1L)) stop("Valuation ledger does not match its panel/quality.")
  for (group in unique(ledger$group_id)) {
    block <- ledger[ledger$group_id == group, , drop = FALSE]
    block <- block[order(block$date), , drop = FALSE]
    halted <- block$action == "documented_halt_last_mark"
    resumed <- block$action == "resume_cumulative_source_return"
    if (length(unique(block$asset)) != 1L || length(unique(block$previous_price_date)) != 1L ||
        anyNA(halted) || anyNA(resumed) || any(!(halted | resumed)) || sum(resumed) != 1L ||
        !tail(resumed, 1L) || !any(halted) || any(!is.na(block$source_raw_return[halted])) ||
        any(block$valuation_raw_return[halted] != 0) ||
        !is.finite(block$source_raw_return[resumed]) ||
        !block$source_duration_flag[resumed] %in% paste0("P", 1:9)) {
      stop("Invalid documented halt/resumption group: ", group)
    }
    expected <- dates[dates > block$previous_price_date[1L] & dates <= max(block$date)]
    source_periods <- as.integer(sub("^P", "", block$source_duration_flag[resumed])) + 1L
    if (!identical(block$date, expected) || length(expected) != source_periods ||
        abs(prod(1 + block$valuation_raw_return) - (1 + block$source_raw_return[resumed])) > 1e-12) {
      stop("Valuation adjustment must cover the whole price gap and preserve its compounded source return.")
    }
  }
  invisible(TRUE)
}

audit_wrds_empirical_data <- function(train_file, test_file, out_dir, cfg = list(), months = NULL) {
  pc <- portfolio_defaults(cfg)
  if (!identical(pc$missing_policy, "error") || !pc$return_type %in% c("raw", "excess")) {
    stop("WRDS contract requires missing_policy='error' and return_type raw or excess.")
  }
  folder <- pc$contract_dir
  if (!is.character(folder) || length(folder) != 1L || is.na(folder) || !nzchar(folder)) {
    stop("WRDS contract_dir must name the completed source-contract directory.")
  }
  if (!grepl("^([A-Za-z]:[/\\\\]|/|\\\\\\\\)", folder) && exists(".code2_root", inherits = TRUE)) {
    folder <- file.path(get(".code2_root", inherits = TRUE), folder)
  }
  names_required <- c("source_manifest.json", "membership.csv", "calendar.csv", "risk_free.csv",
                      "known_inactive.csv", "terminal_events.csv", "daily_return_validity.csv")
  files <- setNames(file.path(folder, names_required), sub("[.][^.]*$", "", names_required))
  if (any(!file.exists(files))) stop("WRDS contract incomplete; missing: ", paste(names_required[!file.exists(files)], collapse = ", "))
  manifest <- jsonlite::fromJSON(files[["source_manifest"]])
  required_values <- c(schema = "wrds_ciz_daily_v1", return_units = "decimal", rf_units = "decimal",
                       terminal_policy = "verified_final_valuation_then_cash")
  for (nm in names(required_values)) if (!identical(manifest[[nm]], unname(required_values[[nm]]))) {
    stop("WRDS source manifest must declare ", nm, "='", required_values[[nm]], "'.")
  }
  if (length(manifest$return_convention) != 1L ||
      !manifest$return_convention %in% c("CIZ_source_date", "CIZ_source_date_with_documented_valuation")) {
    stop("Unsupported WRDS return valuation convention.")
  }
  if (is.null(manifest$extraction_utc) || is.null(manifest$source_tables) ||
      !length(manifest$source_tables) || any(!nzchar(manifest$source_tables))) {
    stop("WRDS source manifest needs extraction_utc and source_tables provenance.")
  }
  read_tab <- function(role) read.csv(files[[role]], stringsAsFactors = FALSE, check.names = FALSE,
                                     na.strings = c("", "NA", "NaN"))
  membership <- read_tab("membership")
  inactive <- read_tab("known_inactive")
  events <- read_tab("terminal_events")
  .wrds_require_columns(membership, c("asset", "start", "ending"), "membership")
  .wrds_require_columns(inactive, c("asset", "inactive_from", "known_date", "evidence_id"), "known_inactive")
  .wrds_require_columns(events, c("asset", "payoff_date", "payoff_return", "terminal_verified",
                                 "source_id", "liquidation_convention"), "terminal_events")
  if (!is.logical(events$terminal_verified)) stop("terminal_verified must be literal TRUE/FALSE, not a numeric flag.")
  events$payoff_date <- .wrds_dates(events$payoff_date, "payoff_date")
  cal <- read_tab("calendar")
  .wrds_require_columns(cal, "date", "calendar")
  calendar <- .wrds_dates(cal$date, "calendar")
  if (!length(calendar) || anyDuplicated(calendar) || is.unsorted(calendar, strictly = TRUE)) {
    stop("Independent market calendar must have unique increasing dates.")
  }
  risk_free <- read_tab("risk_free")
  .wrds_require_columns(risk_free, c("date", "rf"), "risk_free")
  rf_dates <- .wrds_dates(risk_free$date, "rf dates")
  if (anyDuplicated(rf_dates) || !is.numeric(risk_free$rf) ||
      !setequal(rf_dates, calendar)) stop("Risk-free dates must exactly cover the independent calendar.")
  rf <- risk_free$rf[match(calendar, rf_dates)]
  if (any(!is.finite(rf)) || any(rf < -1)) stop("Invalid daily decimal risk-free return.")
  train <- portfolio_read_returns(train_file)
  test <- portfolio_read_returns(test_file)
  assets <- train$assets
  train <- .wrds_align_panel(train, calendar, assets, "train")
  test <- .wrds_align_panel(test, calendar, assets, "test")
  quality <- .wrds_align_panel(portfolio_read_returns(files[["daily_return_validity"]]), calendar, assets, "daily_return_validity")$returns
  if (any(!is.na(quality) & !quality %in% c(0, 1, 2))) {
    stop("Return validity codes must be 0=unusable, 1=verified one-day, 2=source delist convention, or NA=no observation.")
  }
  if (any(is.finite(train$returns) & is.na(quality)) || any(is.finite(test$returns) & is.na(quality))) {
    stop("Finite source returns lack reviewed duration/validity flags.")
  }
  for (panel in list(train, test)) if (any(panel$returns[is.finite(panel$returns)] < -1)) {
    stop("Raw source simple return below -1; convert CRSP missing codes before import.")
  }
  valuation_rows <- 0L
  if (identical(manifest$return_convention, "CIZ_source_date_with_documented_valuation")) {
    ledger_file <- file.path(folder, "valuation_adjustments.csv")
    if (!file.exists(ledger_file)) stop("Adjusted valuation source requires valuation_adjustments.csv.")
    valuation_ledger <- read.csv(ledger_file, stringsAsFactors = FALSE, check.names = FALSE,
                                 na.strings = c("", "NA", "NaN"))
    wrds_validate_valuation_ledger(valuation_ledger, train$returns, quality, calendar, assets)
    wrds_validate_valuation_ledger(valuation_ledger, test$returns, quality, calendar, assets)
    valuation_rows <- nrow(valuation_ledger)
    files <- c(files, valuation_adjustments = ledger_file)
  }
  unusable <- !is.na(quality) & quality == 0
  source_unusable_cells <- sum(is.finite(test$returns) & unusable)
  train$returns[unusable] <- NA_real_
  test$returns[unusable] <- NA_real_
  # Inputs are raw (before rf subtraction) source-date returns, with any explicitly
  # declared/documented valuation ledger already applied, even for excess output.
  if (pc$return_type == "excess") train$returns <- sweep(train$returns, 1L, rf, `-`)
  if (is.null(months)) months <- portfolio_months(pc$start, pc$end)
  months <- .wrds_dates(months, "months")
  if (!length(months) || any(format(months, "%d") != "01") || anyDuplicated(months)) stop("Invalid requested months.")
  months <- sort(months)
  first_needed <- seq(min(months), by = "-1 month", length.out = pc$train_months + 1L)[pc$train_months + 1L]
  expected_months <- format(seq(first_needed, max(months), by = "month"), "%Y-%m")
  if (length(setdiff(expected_months, unique(format(calendar, "%Y-%m"))))) {
    stop("Independent market calendar lacks a requested training/evaluation month.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  coverage <- missing <- universes <- universe_rows <- selections <- resolutions <- errors <- vector("list", length(months))
  test_raw <- test$returns
  # Store the actual evaluation return convention in the existing portfolio interface.
  if (pc$return_type == "excess") test$returns <- sweep(test$returns, 1L, rf, `-`)
  for (i in seq_along(months)) {
    month <- months[i]
    next_month <- seq(month, by = "month", length.out = 2L)[2L]
    u <- wrds_month_universe(train$returns, calendar, membership, calendar, month,
                             pc$train_months, inactive)
    vi <- which(calendar >= month & calendar < next_month & calendar >= as.Date(pc$start) & calendar <= as.Date(pc$end))
    selected <- u$assets
    before <- test_raw[vi, u$columns, drop = FALSE]
    terminal_error <- ""
    filled <- NULL
    if (length(vi) && length(selected)) {
      # A payoff row must be the explicitly marked CIZ terminal convention row.
      ev_month <- events[events$asset %in% selected & as.Date(events$payoff_date) >= min(calendar[vi]) &
                           as.Date(events$payoff_date) <= max(calendar[vi]), , drop = FALSE]
      if (nrow(ev_month)) {
        idx <- cbind(match(as.Date(ev_month$payoff_date), calendar), match(ev_month$asset, assets))
        if (anyNA(idx) || any(is.na(quality[idx]) | quality[idx] != 2)) {
          terminal_error <- "Reviewed terminal event is not on a CIZ terminal-convention source row."
        }
      }
      if (!nzchar(terminal_error)) {
        got <- tryCatch(wrds_apply_terminal_cash(before, calendar[vi], rf[vi], events,
                                                 return_type = pc$return_type), error = identity)
        if (inherits(got, "error")) terminal_error <- conditionMessage(got) else filled <- got
      }
    }
    if (!is.null(filled)) {
      test$returns[vi, u$columns] <- filled$returns
      missing[[i]] <- filled$unresolved
      missing[[i]]$month <- rep(as.character(month), nrow(missing[[i]]))
      resolutions[[i]] <- filled$resolutions
      resolutions[[i]]$month <- rep(as.character(month), nrow(resolutions[[i]]))
    } else {
      bad <- which(!is.finite(before), arr.ind = TRUE)
      missing[[i]] <- data.frame(date = as.character(calendar[vi][bad[, 1L]]),
                                  asset = selected[bad[, 2L]], issue = rep("unresolved_out_of_sample_return", nrow(bad)),
                                  month = rep(as.character(month), nrow(bad)))
      resolutions[[i]] <- NULL
    }
    status <- if (length(selected) < 2L) "empty_universe" else if (!length(vi)) "no_evaluation_dates" else
      if (nzchar(terminal_error)) "event_validation_error" else if (nrow(missing[[i]])) "missing_test_returns" else "ok"
    coverage[[i]] <- data.frame(month = as.character(month), train_start = as.character(u$training_start),
                                train_end_exclusive = as.character(month), train_rows = length(u$train_rows),
                                missing_training_months = 0L, missing_training_month_labels = "",
                                selected_assets = length(selected), evaluation_rows = length(vi),
                                missing_evaluation_dates = 0L, original_missing_test_cells = sum(!is.finite(before)),
                                resolved_cash_cells = if (is.null(filled)) 0L else nrow(filled$resolutions),
                                missing_test_cells = nrow(missing[[i]]),
                                assets_with_missing_test = length(unique(missing[[i]]$asset)), status = status)
    universes[[i]] <- list(month = month, train_rows = u$train_rows, test_rows = vi,
                            asset_columns = u$columns, assets = selected)
    universe_rows[[i]] <- data.frame(month = rep(as.character(month), length(selected)), asset = selected)
    selections[[i]] <- cbind(month = as.character(month), u$selection_audit)
    errors[[i]] <- if (nzchar(terminal_error)) data.frame(month = as.character(month), error = terminal_error) else NULL
  }
  names(universes) <- as.character(months)
  coverage <- do.call(rbind, coverage)
  missing <- do.call(rbind, missing)
  universe_rows <- do.call(rbind, universe_rows)
  resolved <- do.call(rbind, resolutions)
  event_errors <- do.call(rbind, errors)
  if (is.null(resolved)) resolved <- data.frame(month = character(), date = character(), asset = character(), resolution = character())
  if (is.null(event_errors)) event_errors <- data.frame(month = character(), error = character())
  provenance <- portfolio_file_provenance(c(train = train_file, test = test_file, files))
  provenance$return_type <- pc$return_type
  portfolio_csv(coverage, file.path(out_dir, "month_coverage.csv"))
  portfolio_csv(missing, file.path(out_dir, "missing_test_returns.csv"))
  portfolio_csv(universe_rows, file.path(out_dir, "selected_universe.csv"))
  portfolio_csv(do.call(rbind, selections), file.path(out_dir, "universe_selection_reasons.csv"))
  portfolio_csv(resolved, file.path(out_dir, "terminal_cash_resolutions.csv"))
  portfolio_csv(event_errors, file.path(out_dir, "event_validation_errors.csv"))
  portfolio_csv(provenance, file.path(out_dir, "data_provenance.csv"))
  summary <- list(ok = all(coverage$status == "ok"), evaluation_months = nrow(coverage),
                   missing_test_cells = nrow(missing), months_with_missing = sum(coverage$missing_test_cells > 0L),
                   original_missing_test_cells = sum(coverage$original_missing_test_cells),
                   resolved_terminal_cash_cells = nrow(resolved), source_unusable_cells = source_unusable_cells,
                   documented_valuation_adjustment_rows = valuation_rows,
                   train_shape = dim(train$returns), test_shape = dim(test$returns),
                   return_type = pc$return_type, source_contract = "wrds_ciz_v1", source_manifest = manifest,
                   universe_rule = "Continuous prior calendar-window membership, finite verified training returns, known-status at rebalance; no future screen.",
                   training_calendar_rule = "Independent CRSP calendar, exact daily alignment.",
                   cash_rule = "After verified CIZ final valuation, same target sleeve holds cash; original terminal return counted once.",
                   no_future_universe_screening = TRUE, missing_policy = "error")
  portfolio_atomic_rds(summary, file.path(out_dir, "audit_summary.rds"))
  list(ok = summary$ok, summary = summary, coverage = coverage, missing = missing,
       universes = universes, provenance = provenance, train = train, test = test)
}
