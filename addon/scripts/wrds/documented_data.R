# Native documented WRDS data contract: source evidence, monthly universe,
# terminal valuations, cash continuation and excess-return conversion.
audit_wrds_documented_data <- function(train_file, test_file, out_dir, cfg = list(), months = NULL) {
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
  required_values <- c(schema = "wrds_documented_daily_v2", return_units = "decimal", rf_units = "decimal",
                       terminal_policy = "verified_final_valuation_then_cash")
  for (nm in names(required_values)) if (!identical(manifest[[nm]], unname(required_values[[nm]]))) {
    stop("WRDS source manifest must declare ", nm, "='", required_values[[nm]], "'.")
  }
  if (length(manifest$return_convention) != 1L ||
      !identical(manifest$return_convention, "CIZ_with_documented_valuation_and_external_sources")) {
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
  if (identical(manifest$return_convention, "CIZ_with_documented_valuation_and_external_sources")) {
    ledger_file <- file.path(folder, "valuation_adjustments.csv")
    if (!file.exists(ledger_file)) stop("Adjusted valuation source requires valuation_adjustments.csv.")
    valuation_ledger <- read.csv(ledger_file, stringsAsFactors = FALSE, check.names = FALSE,
                                 na.strings = c("", "NA", "NaN"))
    wrds_validate_valuation_ledger(valuation_ledger, train$returns, quality, calendar, assets)
    wrds_validate_valuation_ledger(valuation_ledger, test$returns, quality, calendar, assets)
    valuation_rows <- nrow(valuation_ledger)
    files <- c(files, valuation_adjustments = ledger_file)
  }
  supplement_check <- validate_documented_supplements(folder, train$returns, quality, calendar, assets, events)
  if (!identical(train$returns, test$returns)) {
    validate_documented_supplements(folder, test$returns, quality, calendar, assets, events)
  }
  files <- c(files, supplement_check$files)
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
                   external_supplement_rows = supplement_check$rows,
                   train_shape = dim(train$returns), test_shape = dim(test$returns),
                   return_type = pc$return_type, source_contract = "wrds_documented_daily_v2", source_manifest = manifest,
                   universe_rule = "Continuous prior calendar-window membership, finite verified training returns, known-status at rebalance; no future screen.",
                   training_calendar_rule = "Independent CRSP calendar, exact daily alignment.",
                   cash_rule = "After documented final valuation, same target sleeve holds cash; terminal return counted once. Safeway CVR fair value occurs on its final monthly evaluation day and is not tradable cash.",
                   no_future_universe_screening = TRUE, missing_policy = "error")
  portfolio_atomic_rds(summary, file.path(out_dir, "audit_summary.rds"))
  list(ok = summary$ok, summary = summary, coverage = coverage, missing = missing,
       universes = universes, provenance = provenance, train = train, test = test)
}
