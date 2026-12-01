# Native empirical task entry. All estimators and inference functions are the
# same common R modules used by the other tasks; only the data contract differs.
for (.empirical_module in c("documented_supplements.R", "documented_data.R")) {
  source(file.path(.code2_root, "addon", "scripts", "wrds", .empirical_module),
         local = FALSE, encoding = "UTF-8")
}
rm(.empirical_module)

empirical_project_path <- function(path, must_work = TRUE) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path))
    stop("Expected one nonempty empirical path.")
  if (!grepl("^([A-Za-z]:[/\\\\]|/|\\\\\\\\)", path)) path <- file.path(.code2_root, path)
  normalizePath(path, winslash = "/", mustWork = must_work)
}

empirical_implementation_identity <- function(contract) {
  addon_files <- file.path(.code2_root, "addon", "scripts", "wrds",
                          c("documented_supplements.R", "documented_data.R"))
  evidence <- supplement_inputs(contract)$paths
  files <- c(setNames(addon_files, paste0("addon/", basename(addon_files))),
    setNames(file.path(contract, c("source_manifest.json", "external_supplements.csv",
                                  "valuation_adjustments.csv")),
             c("source_manifest", "external_supplements", "halt_valuation")), evidence)
  identity <- list(common_source = implementation_fingerprint(),
    data_module_and_evidence_sha256 = as.list(vapply(files,
      function(p) digest::digest(p, file = TRUE, algo = "sha256"), "")))
  list(details = identity, implementation_hash = digest::digest(identity, algo = "sha256"))
}

empirical_summarize_returns <- function(cfg, out_dir, input_dir = NULL) {
  if (is.null(input_dir)) input_dir <- cfg$portfolio$reference_results
  input_dir <- empirical_project_path(input_dir)
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE)))
    stop("Summary output is nonempty; choose a new output directory.")
  pc <- portfolio_defaults(cfg)
  contract <- empirical_project_path(pc$contract_dir)
  dates <- as.Date(read.csv(file.path(contract, "calendar.csv"), stringsAsFactors = FALSE)$date)
  dates <- dates[dates >= as.Date(pc$start) & dates <= as.Date(pc$end)]
  if (!length(dates) || anyNA(dates) || anyDuplicated(dates) || is.unsorted(dates))
    stop("Invalid empirical summary calendar.")
  settings <- as.character(pc$factor_settings)
  daily <- setNames(lapply(settings, function(setting) {
    x <- read.csv(file.path(input_dir, paste0("daily_returns_", setting, ".csv")),
                  stringsAsFactors = FALSE, check.names = FALSE)
    if (!identical(as.Date(x$date), dates) || !identical(names(x)[-1L], c(pc$methods, "EW")) ||
        !all(is.finite(as.matrix(x[-1L])))) stop("Incomplete empirical daily returns: ", setting)
    x
  }), settings)
  summaries <- lapply(settings, function(setting)
    portfolio_period_results(dates, as.matrix(daily[[setting]][-1L]), setting, pc))
  risk <- do.call(rbind, lapply(summaries, `[[`, "risk"))
  tests <- do.call(rbind, lapply(summaries, `[[`, "tests"))
  risk$return_type <- tests$return_type <- pc$return_type
  risk$return_assumption <- tests$return_assumption <- pc$missing_policy
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  portfolio_csv(risk, file.path(out_dir, "annualized_risk.csv"))
  portfolio_csv(tests, file.path(out_dir, "hac_tests.csv"))
  write_result_tables(out_dir)
  record <- list(status = "complete", task = "empirical_summary", estimator_calls = 0L,
    input_dir = input_dir, trading_days = length(dates), factor_settings = settings,
    risk_rows = nrow(risk), hac_rows = nrow(tests),
    rule = "Complete ordered daily series; original risk and Bartlett HAC functions; no fitted checkpoints were revalidated.")
  jsonlite::write_json(record, file.path(out_dir, "empirical_summary_manifest.json"),
                       auto_unbox = TRUE, pretty = TRUE)
  invisible(list(risk = risk, tests = tests, manifest = record))
}

run_empirical <- function(cfg, out_dir, mode = "portfolio", months = NULL, settings = NULL) {
  if (!mode %in% c("portfolio", "audit-data", "summary"))
    stop("Empirical mode must be portfolio, audit-data, or summary.")
  if (!identical(portfolio_defaults(cfg)$source_contract, "wrds_documented_daily_v2"))
    stop("The empirical task requires the documented v2 data contract.")
  if (mode == "summary") {
    if (!is.null(months) || !is.null(settings))
      stop("Summary mode uses the complete configured factor settings and date range.")
    return(empirical_summarize_returns(cfg, out_dir))
  }
  contract <- empirical_project_path(cfg$portfolio$contract_dir)
  cfg$portfolio$contract_dir <- contract
  if (!is.null(months)) {
    if (is.character(months) && length(months) == 1L && grepl(",", months, fixed = TRUE))
      months <- strsplit(months, ",", fixed = TRUE)[[1L]]
    months <- as.Date(months)
    if (anyNA(months)) stop("Invalid empirical month.")
  }
  if (!is.null(settings)) {
    if (length(settings) == 1L) settings <- strsplit(as.character(settings), ",", fixed = TRUE)[[1L]]
    settings <- as.character(settings)
  }
  cfg$documented_request <- list(mode = mode,
    months = if (is.null(months)) "ALL_CONFIG_MONTHS" else paste(as.character(months), collapse = ","),
    settings = if (is.null(settings)) "CONFIG_FACTOR_SETTINGS" else paste(settings, collapse = ","))
  identity <- empirical_implementation_identity(contract)
  cfg$implementation_hash <- identity$implementation_hash
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) {
    previous_cfg <- file.path(out_dir, "frozen_config.rds")
    previous_identity <- file.path(out_dir, "empirical_implementation_identity.json")
    if (!file.exists(previous_cfg) || !file.exists(previous_identity) ||
        !identical(readRDS(previous_cfg), cfg) ||
        !identical(jsonlite::fromJSON(previous_identity)$implementation_hash, cfg$implementation_hash))
      stop("Existing empirical output has different configuration or implementation; choose a new directory.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(identity, file.path(out_dir, "empirical_implementation_identity.json"),
                       auto_unbox = TRUE, pretty = TRUE)
  record_run_environment(cfg, out_dir)
  input <- file.path(contract, "documented_anymember_returns.csv")
  if (mode == "audit-data") {
    result <- audit_empirical_data(input, input, out_dir, cfg, months)
    jsonlite::write_json(result$summary, file.path(out_dir, "audit_summary.json"),
                         auto_unbox = TRUE, pretty = TRUE)
    if (!isTRUE(result$ok)) stop("Empirical data audit failed; no matrix estimator was run.")
    return(invisible(result$summary))
  }
  run_portfolio_suite(cfg, input, input, out_dir, months, settings)
  write_result_tables(out_dir)
  invisible(out_dir)
}
