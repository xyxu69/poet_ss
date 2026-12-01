# Shared numerical implementation for every manuscript experiment.
.code2_root <- local({
  ofiles <- lapply(sys.frames(), function(e) e$ofile)
  ofiles <- Filter(Negate(is.null), ofiles)
  candidate <- if (length(ofiles)) tail(ofiles, 1)[[1]] else "load.R"
  dirname(normalizePath(candidate, winslash = "/", mustWork = TRUE))
})
for (.code2_file in c("config.R", "numerics.R", "zhao_psd.R", "robust_inputs.R", "memoization.R", "estimators.R",
                      "tuning.R", "covariance_pilot.R", "separate_covariance.R", "metrics.R", "simulation.R", "portfolio.R", "wrds_empirical.R", "reporting.R", "empirical_entry.R")) {
  source(file.path(.code2_root, "R", .code2_file), local = FALSE, encoding = "UTF-8")
}
rm(.code2_file)

implementation_fingerprint <- function() {
  files <- c(list.files(file.path(.code2_root, "R"), full.names = TRUE, pattern = "[.]R$"),
             file.path(.code2_root, "load.R"))
  # Include the source contents, not timestamps or absolute machine paths.
  # File order must be identical in Windows/RStudio and Linux batch locales.
  paste(unname(tools::md5sum(sort(files, method = "radix"))), collapse = ":")
}

record_run_environment <- function(cfg, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(cfg, file.path(out_dir, "frozen_config.rds"))
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  jsonlite::write_json(cfg, file.path(out_dir, "frozen_config.json"),
                       auto_unbox = TRUE, pretty = TRUE, digits = 16, null = "null")
}
