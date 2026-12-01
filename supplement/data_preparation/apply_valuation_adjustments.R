# Explicit, sourced mark-to-market adjustments for a frictionless MVP benchmark.
# Original CIZ exports/contract remain unchanged. This is not a trading simulator.
apply_documented_valuation <- function(source_contract, rules_file, out_dir) {
  stopifnot(requireNamespace("data.table", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))
  if (!exists("wrds_validate_valuation_ledger", mode = "function")) {
    stop("Source the reviewed R/wrds_empirical.R validator before this adapter.")
  }
  read <- function(file) as.data.frame(data.table::fread(file, na.strings = "", check.names = FALSE))
  rules <- read(rules_file)
  required <- c("group_id", "asset", "previous_price_date", "halt_start", "halt_end", "resume_date",
    "evidence_id", "evidence_url", "evidence_date", "rule_known_date")
  if (length(setdiff(required, names(rules))) || !nrow(rules)) stop("Missing documented valuation rules.")
  if (anyDuplicated(rules$group_id)) stop("Duplicate rule groups.")
  if (dir.exists(out_dir) && length(list.files(out_dir))) stop("Output must be a new empty directory.")
  manifest <- jsonlite::fromJSON(file.path(source_contract, "source_manifest.json"))
  if (!identical(manifest$return_convention, "CIZ_source_date")) stop("Source must be unadjusted CIZ contract.")
  source_raw <- read(file.path(source_contract, "raw_anymember_returns.csv"))
  q <- read(file.path(source_contract, "daily_return_validity.csv"))
  if (!identical(names(source_raw), names(q)) || !identical(source_raw$date, q$date)) stop("Source panel alignment.")
  dates <- as.Date(source_raw$date)
  assets <- names(source_raw)[-1L]
  raw <- as.matrix(source_raw[-1L])
  quality <- as.matrix(q[-1L])
  exceptions <- read(file.path(source_contract, "source_unusable_rows.csv"))
  exceptions$dlycaldt <- as.Date(exceptions$dlycaldt)
  exceptions$asset <- paste0("perm_", exceptions$permno)
  ledger <- vector("list", nrow(rules))
  for (i in seq_len(nrow(rules))) {
    rule <- rules[i, , drop = FALSE]
    prev <- as.Date(rule$previous_price_date)
    first <- as.Date(rule$halt_start)
    last <- as.Date(rule$halt_end)
    resume <- as.Date(rule$resume_date)
    if (anyNA(c(prev, first, last, resume)) || !(prev < first && first <= last && last < resume)) {
      stop("Invalid halt interval.")
    }
    rows <- which(dates > prev & dates <= resume)
    halted <- dates[rows] >= first & dates[rows] <= last
    resumed <- dates[rows] == resume
    column <- match(rule$asset, assets)
    if (is.na(column) || !length(rows) || !any(halted) || sum(resumed) != 1L ||
        any(!(halted | resumed)) || anyNA(quality[rows, column]) || any(quality[rows, column] != 0L)) {
      stop("Rule must cover exactly an unavailable documented source price gap.")
    }
    source_returns <- raw[rows, column]
    if (any(!is.na(source_returns[halted])) || !is.finite(source_returns[resumed])) {
      stop("Halt marks require missing original returns; resumption needs finite original cumulative return.")
    }
    evidence <- exceptions[exceptions$asset == rule$asset & exceptions$dlycaldt %in% dates[rows], , drop = FALSE]
    evidence <- evidence[match(dates[rows], evidence$dlycaldt), , drop = FALSE]
    if (nrow(evidence) != length(rows) || anyNA(evidence$dlycaldt) ||
        any(evidence$dlydelflg != "N") ||
        as.Date(evidence$dlyprevdt[resumed]) != prev ||
        !evidence$dlyretdurflg[resumed] %in% paste0("P", 1:9)) {
      stop("Original duration/delist/previous-price records do not substantiate the rule.")
    }
    adjusted <- source_returns
    adjusted[halted] <- 0
    raw[rows, column] <- adjusted
    quality[rows, column] <- 1L
    ledger[[i]] <- data.frame(group_id = rule$group_id, asset = rule$asset, date = dates[rows],
      action = ifelse(halted, "documented_halt_last_mark", "resume_cumulative_source_return"),
      source_raw_return = source_returns, valuation_raw_return = adjusted,
      source_quality = 0L, valuation_quality = 1L, previous_price_date = prev,
      source_duration_flag = evidence$dlyretdurflg, evidence_id = rule$evidence_id,
      evidence_url = rule$evidence_url, evidence_date = rule$evidence_date,
      rule_known_date = rule$rule_known_date, stringsAsFactors = FALSE)
  }
  ledger <- do.call(rbind, ledger)
  wrds_validate_valuation_ledger(ledger, raw, quality, dates, assets)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  src <- list.files(source_contract, full.names = TRUE)
  if (any(file.info(src)$isdir) || !all(file.copy(src, out_dir, overwrite = FALSE))) stop("Source copy failed.")
  # Preserve this exact original panel separately, label only adjusted output as valuation.
  if (!file.rename(file.path(out_dir, "raw_anymember_returns.csv"),
                   file.path(out_dir, "raw_ciz_unadjusted_returns.csv"))) stop("Original source preservation failed.")
  write <- function(x, name) data.table::fwrite(x, file.path(out_dir, name), na = "", quote = "auto")
  write(data.frame(date = dates, raw, check.names = FALSE), "valuation_anymember_returns.csv")
  write(data.frame(date = dates, quality, check.names = FALSE), "daily_return_validity.csv")
  write(ledger, "valuation_adjustments.csv")
  write(rules, "valuation_rules.csv")
  manifest$return_convention <- "CIZ_source_date_with_documented_valuation"
  manifest$source_return <- "Preserved CIZ DlyRet plus explicit sourced valuation_adjustments.csv; not an untouched CIZ export"
  manifest$valuation_policy <- "Documented halt: last available mark; full source cumulative return at resumption; no implication of halt-day tradability"
  manifest$valuation_adjustment_rows <- nrow(ledger)
  manifest$valuation_source_raw_md5 <- unname(tools::md5sum(file.path(source_contract, "raw_anymember_returns.csv")))
  manifest$temporary_halts <- "Only specifically documented halt groups are marked; all other unknown missing prices remain unavailable"
  jsonlite::write_json(manifest, file.path(out_dir, "source_manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  list(raw_file = file.path(out_dir, "valuation_anymember_returns.csv"), contract_dir = out_dir,
       adjustment_rows = nrow(ledger), adjusted_groups = length(unique(ledger$group_id)))
}
