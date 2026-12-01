# Materialize a new, explicit mixed-source contract from the BIIB-valued contract.
# Usage: source this file, then build_documented_contract(valuation_dir, source_dir, new_dir).
build_documented_contract <- function(valuation_dir, source_dir, out_dir, strict_dir) {
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) {
    stop("Choose a new/empty documented-contract directory.")
  }
  base <- jsonlite::fromJSON(file.path(valuation_dir, "source_manifest.json"))
  supplement_assert(identical(base$return_convention, "CIZ_source_date_with_documented_valuation"),
                    "Input must be the reviewed BIIB valuation contract.")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  base_files <- list.files(valuation_dir, full.names = TRUE)
  supplement_assert(all(file.copy(base_files, out_dir, overwrite = FALSE)), "Cannot copy complete baseline contract.")
  supplement_assert(identical(unname(tools::md5sum(file.path(strict_dir, "raw_anymember_returns.csv"))),
    unname(tools::md5sum(file.path(valuation_dir, "raw_ciz_unadjusted_returns.csv")))),
    "Strict source and preserved valuation source do not match.")
  supplement_assert(file.copy(file.path(strict_dir, "daily_return_validity.csv"),
    file.path(out_dir, "original_ciz_return_validity.csv")), "Cannot preserve original CIZ validity.")
  evidence_dir <- file.path(out_dir, "supplement_sources")
  dir.create(evidence_dir)
  bundles <- c("wamu_followup", "wamu_compustat", "wamu_lookups", "event_identity_lookups", "focused_76149")
  for (bundle in bundles) {
    from <- file.path(source_dir, bundle)
    receipt <- jsonlite::fromJSON(file.path(from, "transfer_verification.json"))
    supplement_assert(identical(receipt$status, "PASS"), paste("Unverified source bundle:", bundle))
    # The receipt is checked against the actual unmodified CSV before copying.
    for (i in seq_len(nrow(receipt$files))) {
      path <- file.path(from, receipt$files$file[i])
      supplement_assert(file.exists(path) && file.info(path)$size == receipt$files$bytes[i] &&
        digest::digest(path, file = TRUE, algo = "sha256") == receipt$files$sha256[i],
        paste("Source bundle hash mismatch:", path))
    }
    dir.create(file.path(evidence_dir, bundle))
    keep <- list.files(from, pattern = "[.](csv|json|tsv)$", full.names = TRUE)
    supplement_assert(all(file.copy(keep, file.path(evidence_dir, bundle))), "Cannot archive evidence bundle.")
  }
  dir.create(file.path(evidence_dir, "safeway"))
  disclosed <- data.frame(component = c("cash", "PDC_CVR", "Casa_Ley_CVR"),
    value_per_share = c(34.92, .0488, 1.0149), currency = "USD", valuation_date = "2015-01-30",
    announcement_time = "2015-01-30 08:35 America/New_York",
    interpretation = c("Cash consideration", "Nontransferable CVR tax fair value", "Nontransferable CVR tax fair value"),
    evidence_url = "https://www.sec.gov/Archives/edgar/data/86144/000119312515027415/d861016dex991.htm",
    dated_release_url = "https://www.prnewswire.com/news-releases/albertsons-and-safeway-complete-merger-transaction-300028412.html")
  data.table::fwrite(disclosed, file.path(evidence_dir, "safeway", "merger_date_fair_values.csv"))
  paths <- list.files(evidence_dir, recursive = TRUE, full.names = TRUE)
  prefix <- paste0(normalizePath(evidence_dir, winslash = "/"), "/")
  relative <- substring(normalizePath(paths, winslash = "/"), nchar(prefix) + 1L)
  manifest <- data.frame(path = relative, bytes = file.info(paths)$size,
    sha256 = vapply(paths, function(p) digest::digest(p, file = TRUE, algo = "sha256"), ""))
  data.table::fwrite(manifest, file.path(evidence_dir, "FILES_SHA256.csv"))
  expected <- supplement_expected(out_dir)
  ledger <- expected$ledger
  raw <- data.table::fread(file.path(out_dir, "valuation_anymember_returns.csv"), na.strings = "", check.names = FALSE)
  quality <- data.table::fread(file.path(out_dir, "daily_return_validity.csv"), na.strings = "", check.names = FALSE)
  for (i in seq_len(nrow(ledger))) {
    at <- match(as.Date(ledger$date[i]), as.Date(raw$date))
    supplement_assert(!is.na(at) && ledger$asset[i] %in% names(raw), "Supplement date/asset absent.")
    old <- raw[[ledger$asset[i]]][at]
    supplement_assert(quality[[ledger$asset[i]]][at] == ledger$source_quality[i] &&
      ((is.na(old) && is.na(ledger$source_raw_return[i])) ||
       supplement_close(old, ledger$source_raw_return[i])), "Refuse unreviewed source overwrite.")
    data.table::set(raw, at, ledger$asset[i], ledger$supplement_raw_return[i])
    data.table::set(quality, at, ledger$asset[i], ledger$supplement_quality[i])
  }
  raw_file <- file.path(out_dir, "documented_anymember_returns.csv")
  data.table::fwrite(raw, raw_file, na = "")
  data.table::fwrite(quality, file.path(out_dir, "daily_return_validity.csv"), na = "")
  data.table::fwrite(ledger, file.path(out_dir, "external_supplements.csv"), na = "")
  events <- read.csv(file.path(out_dir, "terminal_events.csv"), na.strings = "", stringsAsFactors = FALSE)
  at <- which(events$asset == "perm_76149" & events$payoff_date == "2015-01-30")
  supplement_assert(length(at) == 1L && !events$terminal_verified[at], "Safeway original unresolved event absent.")
  events$payoff_return[at] <- ledger$supplement_raw_return[3]
  events$terminal_verified[at] <- TRUE
  events$source_id[at] <- ledger$source_id[3]
  events$liquidation_convention[at] <- paste("Disclosed merger-date tax fair-value benchmark including nontransferable",
    "CVRs; not executable cash liquidation or actual later payout; final evaluation day of January 2015")
  data.table::fwrite(events, file.path(out_dir, "terminal_events.csv"), na = "")
  base$schema <- "wrds_documented_daily_v2"
  base$return_convention <- "CIZ_with_documented_valuation_and_external_sources"
  base$source_format <- "Preserved CIZ plus explicit BIIB mark, observed Compustat OTC returns and disclosed Safeway CVR fair value"
  base$source_return <- "documented_anymember_returns.csv; original CIZ retained; all changed cells require validated ledgers"
  base$source_tables <- c(base$source_tables, "comp.secd", "comp.security", "crsp_a_ccm.ccmxpf_linktable",
    "comp.r_prc_stat", "SEC Safeway merger completion EX99.1 dated 2015-01-30")
  base$external_supplement_rows <- nrow(ledger)
  base$safeway_valuation <- "Issuer-disclosed third-party tax FMV of nontransferable CVRs; no implied tradability or later-payment backfill"
  base$external_source_index_sha256 <- digest::digest(file.path(evidence_dir, "FILES_SHA256.csv"), file = TRUE, algo = "sha256")
  jsonlite::write_json(base, file.path(out_dir, "source_manifest.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
  list(contract_dir = out_dir, raw_file = raw_file, supplement_rows = nrow(ledger),
    wamu_two_day_return = expected$wamu_two_day_return, safeway_final_fair_value = expected$safeway_final_fair_value)
}
