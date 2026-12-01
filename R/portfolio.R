# Independent portfolio/data implementation. No previous implementation is used.

portfolio_defaults <- function(cfg = list()) {
  defaults <- list(train_months = 120L, start = "2005-01-01",
                   end = "2023-12-31", factor_settings = c("GR", "1", "2", "3"),
                   missing_policy = "error", weight_policy = "constant",
                   hac_kernel = "Bartlett", hac_bandwidth = NULL,
                   methods = c("SS", "TME", "IPSN", "FLW", "SAMPLE", "RegTME"),
                   return_type = "unspecified", save_fits = FALSE,
                   source_contract = "wide_csv", contract_dir = NULL)
  if (!is.null(cfg$methods)) defaults$methods <- cfg$methods
  if (!is.null(cfg$portfolio)) defaults <- modifyList(defaults, cfg$portfolio)
  defaults
}

portfolio_file_provenance <- function(files, roles = names(files)) {
  if (is.null(roles)) roles <- rep("input", length(files))
  info <- file.info(files)
  if (anyNA(info$size)) stop("A required input file does not exist.")
  data.frame(role = roles,
             path = normalizePath(files, winslash = "/", mustWork = TRUE),
             bytes = unname(info$size), md5 = unname(tools::md5sum(files)),
             modified_utc = format(info$mtime, tz = "UTC", usetz = TRUE),
             stringsAsFactors = FALSE)
}

portfolio_read_returns <- function(path) {
  tab <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                  na.strings = c("", "NA", "NaN"))
  if (ncol(tab) < 2L || nrow(tab) < 2L) stop("Return input needs dates and at least one asset.")
  if (anyDuplicated(names(tab))) stop("Duplicate input column names: ", path)
  date_text <- as.character(tab[[1L]])
  dates <- if (all(grepl("^[0-9]{8}$", date_text))) {
    as.Date(date_text, format = "%Y%m%d")
  } else as.Date(date_text)
  if (anyNA(dates) || anyDuplicated(dates) || is.unsorted(dates, strictly = TRUE)) {
    stop("Input dates must be valid, unique, and strictly increasing: ", path)
  }
  # read.csv represents an entirely empty asset column as logical NA.
  for (j in seq.int(2L, ncol(tab))) {
    if (is.logical(tab[[j]]) && all(is.na(tab[[j]]))) tab[[j]] <- as.numeric(tab[[j]])
  }
  if (!all(vapply(tab[-1L], is.numeric, logical(1L)))) {
    stop("All asset columns must be numeric; invalid strings must be resolved: ", path)
  }
  x <- as.matrix(tab[-1L])
  if (any(is.infinite(x))) stop("Infinite asset return in ", path)
  list(dates = dates, returns = x, assets = colnames(x), file = path)
}

portfolio_months <- function(start, end) {
  first <- as.Date(format(as.Date(start), "%Y-%m-01"))
  last <- as.Date(format(as.Date(end), "%Y-%m-01"))
  if (is.na(first) || is.na(last) || last < first) stop("Invalid evaluation dates.")
  seq(first, last, by = "month")
}

portfolio_csv <- function(x, path) {
  write.csv(x, path, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}

portfolio_atomic_rds <- function(object, path, overwrite = TRUE) {
  if (!overwrite && file.exists(path)) stop("Refusing to overwrite an existing checkpoint: ", path)
  tmp <- tempfile(pattern = paste0(basename(path), ".tmp_"), tmpdir = dirname(path))
  saveRDS(object, tmp)
  if (!overwrite && file.exists(path)) stop("Checkpoint appeared while writing; retained temporary file: ", tmp)
  if (!file.rename(tmp, path)) stop("Atomic RDS rename failed; temporary file retained: ", tmp)
  invisible(path)
}

audit_empirical_data <- function(train_file, test_file, out_dir, cfg = list(),
                                 months = NULL) {
  if (identical(portfolio_defaults(cfg)$source_contract, "wrds_documented_daily_v2")) {
    if (!exists("audit_wrds_documented_data", mode = "function")) {
      stop("Load the documented empirical data module before using this contract.")
    }
    return(audit_wrds_documented_data(train_file, test_file, out_dir, cfg, months))
  }
  if (identical(portfolio_defaults(cfg)$source_contract, "wrds_ciz_v1")) {
    if (!exists("audit_wrds_empirical_data", mode = "function")) {
      stop("Load wrds_empirical.R before using the WRDS data contract.")
    }
    return(audit_wrds_empirical_data(train_file, test_file, out_dir, cfg, months))
  }
  if (!identical(portfolio_defaults(cfg)$source_contract, "wide_csv")) {
    stop("Unknown portfolio source_contract.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pc <- portfolio_defaults(cfg)
  train <- portfolio_read_returns(train_file)
  test <- portfolio_read_returns(test_file)
  missing_columns <- setdiff(train$assets, test$assets)
  if (length(missing_columns)) stop("Test file lacks training assets: ", paste(missing_columns, collapse = ", "))
  test$returns <- test$returns[, match(train$assets, test$assets), drop = FALSE]
  test$assets <- train$assets
  if (is.null(months)) months <- portfolio_months(pc$start, pc$end)
  months <- as.Date(months)
  if (anyNA(months) || any(format(months, "%d") != "01") || anyDuplicated(months)) {
    stop("months must contain unique first-of-month dates.")
  }
  months <- sort(months)
  coverage <- vector("list", length(months))
  missing <- vector("list", length(months))
  universes <- vector("list", length(months))
  universe_rows <- vector("list", length(months))
  for (i in seq_along(months)) {
    month <- months[i]
    train_start <- seq(month, by = "-1 month", length.out = pc$train_months + 1L)[pc$train_months + 1L]
    next_month <- seq(month, by = "month", length.out = 2L)[2L]
    ti <- which(train$dates >= train_start & train$dates < month)
    vi <- which(test$dates >= month & test$dates < next_month &
                  test$dates >= as.Date(pc$start) & test$dates <= as.Date(pc$end))
    known_test_dates <- train$dates[train$dates >= month & train$dates < next_month &
                                    train$dates >= as.Date(pc$start) & train$dates <= as.Date(pc$end)]
    missing_test_dates <- setdiff(known_test_dates, test$dates[vi])
    # Endpoint checks alone cannot detect an entirely absent interior month.
    # This verifies monthly coverage, not every expected exchange trading day:
    # the input contract supplies no authoritative trading calendar.
    expected_training_months <- format(seq(train_start, by = "month",
                                          length.out = pc$train_months), "%Y-%m")
    observed_training_months <- unique(format(train$dates[ti], "%Y-%m"))
    missing_training_months <- setdiff(expected_training_months, observed_training_months)
    complete_window <- length(ti) > 1L &&
      !length(missing_training_months) &&
      format(min(train$dates[ti]), "%Y-%m") == format(train_start, "%Y-%m") &&
      format(max(train$dates[ti]), "%Y-%m") == format(month - 1L, "%Y-%m")
    # Only training observations determine this universe. Test completeness never does.
    good <- if (length(ti)) colSums(!is.finite(train$returns[ti, , drop = FALSE])) == 0L else rep(FALSE, length(train$assets))
    assets <- train$assets[good]
    rr <- test$returns[vi, good, drop = FALSE]
    bad <- which(!is.finite(rr), arr.ind = TRUE)
    missing[[i]] <- if (nrow(bad)) {
      data.frame(month = as.character(month), date = as.character(test$dates[vi][bad[, 1L]]),
                 asset = assets[bad[, 2L]], issue = "missing_out_of_sample_return",
                 stringsAsFactors = FALSE)
    } else data.frame(month = character(), date = character(), asset = character(), issue = character())
    status <- if (!complete_window) "incomplete_training_window" else if (length(assets) < 2L) {
      "empty_universe"
    } else if (!length(vi)) "no_evaluation_dates" else if (length(missing_test_dates)) {
      "missing_evaluation_dates"
    } else if (nrow(bad)) "missing_test_returns" else "ok"
    coverage[[i]] <- data.frame(month = as.character(month), train_start = as.character(train_start),
                               train_end_exclusive = as.character(month), train_rows = length(ti),
                               missing_training_months = length(missing_training_months),
                               missing_training_month_labels = paste(missing_training_months, collapse = ";"),
                               selected_assets = length(assets), evaluation_rows = length(vi),
                               missing_evaluation_dates = length(missing_test_dates),
                               missing_test_cells = nrow(bad),
                               assets_with_missing_test = if (nrow(bad)) length(unique(bad[, 2L])) else 0L,
                               status = status, stringsAsFactors = FALSE)
    universes[[i]] <- list(month = month, train_rows = ti, test_rows = vi,
                           asset_columns = which(good), assets = assets)
    universe_rows[[i]] <- data.frame(month = rep(as.character(month), length(assets)),
                                    asset = assets, stringsAsFactors = FALSE)
  }
  coverage <- do.call(rbind, coverage)
  missing <- do.call(rbind, missing)
  universe_rows <- do.call(rbind, universe_rows)
  names(universes) <- as.character(months)
  provenance <- portfolio_file_provenance(c(train = train_file, test = test_file))
  provenance$return_type <- pc$return_type
  portfolio_csv(coverage, file.path(out_dir, "month_coverage.csv"))
  portfolio_csv(missing, file.path(out_dir, "missing_test_returns.csv"))
  portfolio_csv(universe_rows, file.path(out_dir, "selected_universe.csv"))
  portfolio_csv(provenance, file.path(out_dir, "data_provenance.csv"))
  summary <- list(ok = all(coverage$status == "ok"),
                  evaluation_months = nrow(coverage), missing_test_cells = nrow(missing),
                  months_with_missing = sum(coverage$missing_test_cells > 0L),
                  train_shape = dim(train$returns), test_shape = dim(test$returns),
                  train_date_range = range(train$dates), test_date_range = range(test$dates),
                  return_type = pc$return_type,
                  universe_rule = "Finite training returns on every observed day in the preceding calendar window; membership semantics require source confirmation.",
                  training_calendar_rule = "At least two training rows, required endpoint months, and observations in every requested training month.",
                  daily_calendar_limit = "No authoritative exchange calendar is supplied; shared missing trading days within observed months cannot be certified absent.",
                  no_future_universe_screening = TRUE, missing_policy = pc$missing_policy)
  portfolio_atomic_rds(summary, file.path(out_dir, "audit_summary.rds"))
  list(ok = summary$ok, summary = summary, coverage = coverage, missing = missing,
       universes = universes, provenance = provenance, train = train, test = test)
}

# Ledoit-Wolf log-variance-ratio delta method, with an explicitly chosen Bartlett HAC.
# Inference requires the relevant moment, weak-dependence, and stability assumptions.
portfolio_hac_test <- function(reference, competitor, bandwidth = NULL, kernel = "Bartlett") {
  if (length(reference) != length(competitor) || length(reference) < 3L ||
      any(!is.finite(reference)) || any(!is.finite(competitor))) {
    stop("HAC input must contain aligned finite return pairs.")
  }
  if (!identical(tolower(kernel), "bartlett")) {
    stop("Implemented HAC kernel is Bartlett; do not label it as the original QS/Andrews implementation.")
  }
  n <- length(reference)
  a <- reference - mean(reference)
  b <- competitor - mean(competitor)
  va <- mean(a^2)
  vb <- mean(b^2)
  if (va <= 0 || vb <= 0) stop("HAC variance comparison requires positive return variances.")
  delta <- log(va) - log(vb)
  influence <- a^2 / va - b^2 / vb
  automatic <- is.null(bandwidth)
  lag <- if (automatic) floor(4 * (n / 100)^(2 / 9)) else as.integer(bandwidth)
  if (length(lag) != 1L || is.na(lag) || lag < 0L) stop("Invalid HAC bandwidth.")
  lag <- min(lag, n - 1L)
  lrv <- sum(influence^2) / n
  if (lag > 0L) for (k in seq_len(lag)) {
    gamma <- sum(influence[(k + 1L):n] * influence[seq_len(n - k)]) / n
    lrv <- lrv + 2 * (1 - k / (lag + 1)) * gamma
  }
  if (lrv < -1e-10) stop("Negative HAC long-run variance; numerical/data issue.")
  se <- sqrt(max(lrv, 0) / n)
  z <- if (se > sqrt(.Machine$double.eps)) delta / se else NA_real_
  # H0: reference risk >= competitor risk, H1: reference risk < competitor risk.
  p <- if (is.finite(z)) pnorm(z) else NA_real_
  stars <- if (is.na(p)) "" else if (p < .001) "***" else if (p < .01) "**" else if (p < .05) "*" else ""
  data.frame(n = n, log_variance_ratio = delta, standard_error = se,
             statistic = z, p_one_sided = p, stars = stars,
             hac_kernel = "Bartlett", hac_lag = lag,
             bandwidth_rule = if (automatic) "floor(4*(n/100)^(2/9))" else "user supplied",
             stringsAsFactors = FALSE)
}

portfolio_period_results <- function(dates, returns, setting, pc) {
  if (any(!is.finite(returns))) stop("Missing returns may not enter portfolio summaries.")
  years <- sort(unique(format(dates, "%Y")))
  groups <- c(as.list(years), list("2005-2023"))
  risk <- list()
  tests <- list()
  ri <- 0L
  hi <- 0L
  for (period in groups) {
    is_full <- identical(period, "2005-2023")
    ii <- if (is_full) seq_along(dates) else which(format(dates, "%Y") == period)
    if (length(ii) < 3L) next
    annualizer <- if (is_full) 252 else length(ii)
    label <- if (is_full) paste0(format(min(dates), "%Y-%m-%d"), "_", format(max(dates), "%Y-%m-%d")) else period
    for (method in colnames(returns)) {
      ri <- ri + 1L
      risk[[ri]] <- data.frame(factor_setting = setting, period = label, pooled = is_full,
                               method = method, n_days = length(ii), annualizer = annualizer,
                               annualized_risk = sd(returns[ii, method]) * sqrt(annualizer),
                               stringsAsFactors = FALSE)
      if (method != "TME") {
        hi <- hi + 1L
        h <- portfolio_hac_test(returns[ii, "TME"], returns[ii, method],
                                bandwidth = pc$hac_bandwidth, kernel = pc$hac_kernel)
        tests[[hi]] <- cbind(data.frame(factor_setting = setting, period = label,
                                        pooled = is_full, reference = "TME", competitor = method,
                                        stringsAsFactors = FALSE), h)
      }
    }
  }
  list(risk = do.call(rbind, risk), tests = do.call(rbind, tests))
}

run_portfolio_suite <- function(cfg, train_file, test_file, out_dir,
                                 months = NULL, settings = NULL) {
  pc <- portfolio_defaults(cfg)
  if (!pc$missing_policy %in% c("error", "zero_excess_sensitivity")) {
    stop("Allowed missing policies: error, zero_excess_sensitivity.")
  }
  legacy_assumption <- pc$missing_policy == "zero_excess_sensitivity"
  if (pc$source_contract %in% c("wrds_ciz_v1", "wrds_documented_daily_v2") && legacy_assumption) {
    stop("The audited WRDS contract prohibits zero_excess_sensitivity.")
  }
  if (legacy_assumption) {
    names_indicate_excess <- all(grepl("excess", basename(c(train_file, test_file)), ignore.case = TRUE))
    if (!identical(pc$return_type, "excess") && !names_indicate_excess) {
      stop("zero_excess_sensitivity requires explicit return_type='excess' or two excess-named inputs; it is prohibited for raw returns.")
    }
    pc$return_type <- "excess"
    cfg$portfolio <- modifyList(if (is.null(cfg$portfolio)) list() else cfg$portfolio,
                                list(return_type = "excess"))
  }
  if (pc$weight_policy != "constant") stop("Only constant daily target weights are implemented; the manuscript does not specify within-month drift.")
  if (!"TME" %in% pc$methods) stop("Portfolio risk tests require TME in methods.")
  if ("FLW" %in% pc$methods) {
    # Preserve the compact m-independent FLW basis across this month's TME
    # inner folds. The same byte/cap limits still apply; this changes eviction
    # order only, and the caller's cache options are restored on every exit.
    old_cache_options <- options(poet.cache.priority_kinds =
      unique(c("flw_factor_base", "flw_psd", getOption("poet.cache.priority_kinds", character()))))
    on.exit(options(old_cache_options), add = TRUE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  audit <- audit_empirical_data(train_file, test_file, file.path(out_dir, "coverage_audit"), cfg, months)
  # Audit every requested month before fitting anything. Partial clean periods cannot
  # silently become a supposedly full-period risk comparison.
  acceptable <- if (legacy_assumption) all(audit$coverage$status %in% c("ok", "missing_test_returns")) else audit$ok
  if (!acceptable) {
    stop("Empirical preflight failed. No portfolio fits or risk summaries were computed. Resolve issues recorded in ",
         file.path(out_dir, "coverage_audit", "month_coverage.csv"), " and missing_test_returns.csv.")
  }
  if (legacy_assumption) {
    portfolio_csv(audit$missing, file.path(out_dir, "zero_excess_assumption_cells.csv"))
    writeLines(c("LEGACY SENSITIVITY ASSUMPTION: missing out-of-sample excess returns are set to zero.",
                 "This does not establish or reconstruct actual delisting proceeds, merger consideration, or stock returns.",
                 paste("Affected return cells:", nrow(audit$missing))),
               file.path(out_dir, "ZERO_EXCESS_SENSITIVITY_NOTICE.txt"), useBytes = TRUE)
    message("Running explicitly labelled zero-excess sensitivity; assumed cells: ", nrow(audit$missing))
  }
  if (!exists("fit_tuned", mode = "function")) stop("Source the independent estimator/tuning modules before running portfolios.")
  if (is.null(settings)) settings <- pc$factor_settings
  settings <- as.character(settings)
  if (!length(settings) || any(!settings %in% c("GR", as.character(1:10))) || anyDuplicated(settings)) stop("Factor settings must be unique values GR or integers 1 through 10.")
  months <- as.Date(names(audit$universes))
  all_test_rows <- sort(unique(unlist(lapply(audit$universes, `[[`, "test_rows"))))
  dates <- audit$test$dates[all_test_rows]
  seed0 <- if (!is.null(cfg$seed)) as.integer(cfg$seed) else if (!is.null(cfg$simulation$master_seed)) {
    as.integer(cfg$simulation$master_seed)
  } else 20261123L
  all_risk <- list()
  all_tests <- list()
  all_weights <- list()
  all_choices <- list()
  wi <- 0L
  ci <- 0L
  fits_dir <- file.path(out_dir, "monthly_fit_audit")
  dir.create(fits_dir, showWarnings = FALSE)
  if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest for verifiable portfolio checkpoints.")
  implementation_hash <- cfg$implementation_hash
  if (is.null(implementation_hash)) {
    implementation_hash <- if (exists("implementation_fingerprint", mode = "function")) {
      implementation_fingerprint()
    } else digest::digest(list(body(fit_tuned), body(run_portfolio_suite)), algo = "sha256")
  }
  input_md5 <- setNames(audit$provenance$md5, audit$provenance$role)
  common_spec <- list(schema = "portfolio_checkpoint_v1", cfg = cfg,
                      implementation_hash = implementation_hash, input_md5 = input_md5,
                      requested_months = as.character(months), requested_settings = settings)
  run_key <- digest::digest(common_spec, algo = "sha256")
  manifest_file <- file.path(out_dir, "portfolio_checkpoint_manifest.rds")
  if (file.exists(manifest_file)) {
    old_manifest <- tryCatch(readRDS(manifest_file), error = function(e) stop("Unreadable portfolio manifest; choose a new output folder: ", conditionMessage(e)))
    if (!identical(old_manifest$key, run_key)) {
      stop("Existing portfolio output has a different configuration, implementation, input hash, month set, or factor set. Choose a new output folder; nothing was silently reused.")
    }
  } else portfolio_atomic_rds(list(key = run_key, specification = common_spec), manifest_file, overwrite = FALSE)
  daily_by_setting <- lapply(settings, function(setting)
    matrix(NA_real_, length(dates), length(pc$methods) + 1L,
           dimnames = list(NULL, c(pc$methods, "EW"))))
  # Finish all factor settings while this month's deterministic training-only
  # inputs are still in the bounded process cache. The seed, checkpoint keys,
  # and canonical setting/month/method output order do not depend on this order.
  for (j in seq_along(months)) {
    u <- audit$universes[[j]]
    x <- audit$train$returns[u$train_rows, u$asset_columns, drop = FALSE]
    future <- audit$test$returns[u$test_rows, u$asset_columns, drop = FALSE]
    if (legacy_assumption) future[is.na(future)] <- 0
    out_rows <- match(audit$test$dates[u$test_rows], dates)
    # Every method/factor setting in this month receives the same fold seed.
    month_seed <- as.integer(seed0 + as.integer(format(months[j], "%Y%m")))
    for (si in seq_along(settings)) {
      setting <- settings[si]
      m <- if (setting == "GR") "GR" else as.integer(setting)
      daily <- daily_by_setting[[si]]
      daily[out_rows, "EW"] <- rowMeans(future)
      for (method in pc$methods) {
        message("Portfolio ", format(months[j], "%Y-%m"), "; factors=", setting, "; method=", method)
        name <- paste(format(months[j], "%Y%m"), setting, method, sep = "_")
        checkpoint_file <- file.path(fits_dir, paste0(name, ".rds"))
        checkpoint_spec <- list(common = common_spec, month = as.character(months[j]),
                                assets = u$assets, training_dates = as.character(audit$train$dates[u$train_rows]),
                                seed = month_seed, method = method, factor_setting = setting,
                                time_order = TRUE)
        checkpoint_key <- digest::digest(checkpoint_spec, algo = "sha256")
        resumed <- file.exists(checkpoint_file)
        if (resumed) {
          details <- tryCatch(readRDS(checkpoint_file), error = function(e) stop("Unreadable monthly checkpoint; choose a new output folder: ", checkpoint_file))
          if (!identical(details$checkpoint_key, checkpoint_key) ||
              !identical(details$checkpoint_specification, checkpoint_spec)) {
            stop("Monthly checkpoint does not match configuration/input/implementation/assets/seed: ", checkpoint_file,
                 ". Choose a new output folder.")
          }
          if (!identical(names(details$weights), u$assets)) stop("Cached weights have the wrong ordered asset names.")
          weights <- as.numeric(details$weights)
          message("  Reused verified monthly checkpoint.")
        } else {
          fit <- fit_tuned(x, method = method, task = "portfolio", m = m,
                           cfg = cfg, seed = month_seed, time_order = TRUE)
          precision <- fit$precision
          if (is.null(precision) || !all(dim(precision) == c(ncol(x), ncol(x))) ||
              any(!is.finite(precision))) stop("Invalid fitted precision matrix for ", method)
          if (max(abs(precision - t(precision))) > 1e-7 * max(1, max(abs(precision)))) {
            stop("Non-symmetric fitted precision matrix for ", method)
          }
          chol((precision + t(precision)) / 2)
          v <- rowSums(precision)
          denominator <- sum(v)
          if (!is.finite(denominator) || denominator <= 0) stop("Invalid MVP denominator.")
          weights <- v / denominator
          if (any(!is.finite(weights)) || abs(sum(weights) - 1) > 1e-9) stop("MVP weights violate finiteness or budget constraints.")
          selected_m <- if (!is.null(fit$m)) fit$m else if (!is.null(fit$diagnostics$m)) fit$diagnostics$m else NA_integer_
          details <- list(month = months[j], factor_setting = setting, method = method,
                          selected_m = selected_m, C = fit$C, cv = fit$cv,
                          diagnostics = fit$diagnostics, weights = setNames(weights, u$assets),
                          seed = month_seed, return_type = pc$return_type,
                          checkpoint_key = checkpoint_key, checkpoint_specification = checkpoint_spec)
          if (isTRUE(pc$save_fits)) details$fit <- fit
          portfolio_atomic_rds(details, checkpoint_file, overwrite = FALSE)
        }
        if (length(weights) != length(u$assets) || any(!is.finite(weights)) || abs(sum(weights) - 1) > 1e-9) {
          stop("New/cached MVP weights violate finiteness, dimension, or budget constraints.")
        }
        daily[out_rows, method] <- drop(future %*% weights)
        wi <- ((si - 1L) * length(months) + j - 1L) * length(pc$methods) +
          match(method, pc$methods)
        all_weights[[wi]] <- data.frame(month = as.character(months[j]), factor_setting = setting,
                                        method = method, asset = u$assets, weight = weights,
                                        stringsAsFactors = FALSE)
        selected_m <- details$selected_m
        ci <- wi
        all_choices[[ci]] <- data.frame(month = as.character(months[j]), factor_setting = setting,
                                        method = method, selected_m = as.integer(selected_m),
                                        C = if (is.null(details$C)) NA_real_ else as.numeric(details$C),
                                        mu_multiplier = if (is.null(details$cv$selected_mu_multiplier)) NA_real_ else details$cv$selected_mu_multiplier,
                                        smoothing_multiplier = if (!is.null(details$cv$smoothing_multiplier)) details$cv$smoothing_multiplier else if (!is.null(details$diagnostics$psd_projection$certificate$smoothing_rule$multiplier)) details$diagnostics$psd_projection$certificate$smoothing_rule$multiplier else NA_real_,
                                        mu_selection_rule = if (is.null(details$cv$mu_selection)) NA_character_ else as.character(details$cv$mu_selection),
                                        smoothing_mu = if (is.null(details$diagnostics$psd_projection$certificate$smoothing_mu)) NA_real_ else details$diagnostics$psd_projection$certificate$smoothing_mu,
                                        mu_boundary = if (is.null(details$cv$mu_boundary)) NA else details$cv$mu_boundary,
                                        n_train = nrow(x), n_assets = ncol(x),
                                        gross_exposure = sum(abs(weights)), fold_seed = month_seed,
                                        resumed_checkpoint = resumed,
                                        stringsAsFactors = FALSE)
      }
      daily_by_setting[[si]] <- daily
    }
  }
  for (si in seq_along(settings)) {
    setting <- settings[si]
    daily <- daily_by_setting[[si]]
    if (any(!is.finite(daily))) stop("Incomplete portfolio daily returns; summaries suppressed.")
    # Smoke/subset runs are explicitly identified by dates and completeness below.
    portfolio_csv(data.frame(date = as.character(dates), daily, check.names = FALSE),
                  file.path(out_dir, paste0("daily_returns_", setting, ".csv")))
    sr <- portfolio_period_results(dates, daily, setting, pc)
    all_risk[[si]] <- sr$risk
    all_tests[[si]] <- sr$tests
  }
  risk <- do.call(rbind, all_risk)
  tests <- do.call(rbind, all_tests)
  weights <- do.call(rbind, all_weights)
  choices <- do.call(rbind, all_choices)
  risk$return_type <- tests$return_type <- choices$return_type <- pc$return_type
  risk$return_assumption <- tests$return_assumption <- choices$return_assumption <- pc$missing_policy
  portfolio_csv(risk, file.path(out_dir, "annualized_risk.csv"))
  portfolio_csv(tests, file.path(out_dir, "hac_tests.csv"))
  portfolio_csv(weights, file.path(out_dir, "monthly_weights.csv"))
  portfolio_csv(choices, file.path(out_dir, "monthly_tuning_and_factors.csv"))
  metadata <- list(cfg = cfg, dates = range(dates), months = as.character(months),
                   complete_manuscript_period = identical(as.character(months), as.character(portfolio_months(pc$start, pc$end))),
                   return_type = pc$return_type, missing_policy = pc$missing_policy,
                   zero_excess_assumed_cells = if (legacy_assumption) nrow(audit$missing) else 0L,
                   legacy_sensitivity_only = legacy_assumption,
                   source_contract = pc$source_contract,
                   data_contract_summary = audit$summary,
                   implementation_hash = implementation_hash,
                   checkpoint_run_key = run_key,
                   weight_policy = "Fixed target weights used in each daily dot product; no price-drift model.",
                   costs = "No transaction costs or turnover constraints.",
                   inference = "One-sided log-variance-ratio delta method; Bartlett HAC, not QS/Andrews or a bootstrap.",
                   data_provenance = audit$provenance, session_info = sessionInfo())
  portfolio_atomic_rds(metadata, file.path(out_dir, "portfolio_metadata.rds"))
  invisible(list(risk = risk, tests = tests, weights = weights, choices = choices,
                 metadata = metadata))
}
