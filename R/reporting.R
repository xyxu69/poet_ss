# Tables are derived exclusively from saved result files. Display rounding never
# overwrites the companion full-precision numeric CSV used for verification.
.report_safe <- function(x) {
  x <- gsub("[^A-Za-z0-9_-]", "_", paste(x, collapse = "_"))
  if (nchar(x) > 180L) x <- substr(x, 1L, 180L)
  x
}

.report_numeric <- function(x) {
  vapply(x, function(z) if (is.na(z)) "NA" else sprintf("%.17g", z), character(1))
}

.report_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  out <- x
  for (nm in names(out)) if (is.numeric(out[[nm]])) out[[nm]] <- .report_numeric(out[[nm]])
  utils::write.csv(out, path, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
  invisible(path)
}

.report_read <- function(path) {
  opening <- readLines(path, n = 6L, warn = FALSE, encoding = "UTF-8")
  if (!length(opening) || all(grepl('^[[:space:]",]*$', opening))) return(data.frame())
  utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                  na.strings = c("NA", ""), fileEncoding = "UTF-8")
}

.report_tex_escape <- function(x) {
  replacements <- setNames(c("\\textbackslash{}", "\\&", "\\%", "\\$", "\\#", "\\_",
                             "\\{", "\\}", "\\textasciitilde{}", "\\textasciicircum{}"),
                           c("\\", "&", "%", "$", "#", "_", "{", "}", "~", "^"))
  vapply(as.character(x), function(s) {
    if (is.na(s)) return("NA")
    chars <- strsplit(s, "", fixed = TRUE)[[1L]]
    paste0(vapply(chars, function(ch) if (ch %in% names(replacements)) replacements[[ch]] else ch,
                  character(1)), collapse = "")
  }, character(1), USE.NAMES = FALSE)
}

.report_tex_table <- function(table, path, caption, key_columns = 1L, note = NULL) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  alignment <- paste0(c(rep("l", min(key_columns, ncol(table))),
                        rep("r", max(0L, ncol(table) - key_columns))), collapse = "")
  lines <- c("\\begin{table}[htbp]", "\\centering",
             paste0("\\caption{", .report_tex_escape(caption), "}"),
             paste0("\\begin{tabular}{", alignment, "}"), "\\hline",
             paste0(paste(.report_tex_escape(names(table)), collapse = " & "), " \\\\"), "\\hline")
  if (nrow(table)) for (i in seq_len(nrow(table))) {
    lines <- c(lines, paste0(paste(.report_tex_escape(unlist(table[i, , drop = FALSE], use.names = FALSE)),
                                   collapse = " & "), " \\\\"))
  }
  lines <- c(lines, "\\hline", "\\end{tabular}")
  if (!is.null(note)) lines <- c(lines, paste0("\\par\\smallskip{\\footnotesize ", .report_tex_escape(note), "}"))
  lines <- c(lines, "\\end{table}")
  writeLines(enc2utf8(lines), path, useBytes = TRUE)
  invisible(path)
}

.report_pivot <- function(data, row_keys, column_key, value_key) {
  columns <- unique(as.character(data[[column_key]]))
  key <- do.call(paste, c(data[row_keys], sep = "\034"))
  row_ids <- unique(key)
  out <- data[match(row_ids, key), row_keys, drop = FALSE]
  for (column in columns) {
    idx <- which(as.character(data[[column_key]]) == column)
    if (anyDuplicated(key[idx])) stop("Duplicate result cell: ", column, "; row key is incomplete")
    values <- data[[value_key]][idx]
    out[[column]] <- values[match(row_ids, key[idx])]
  }
  rownames(out) <- NULL
  out
}

.report_exact <- function(expected, actual, label) {
  if (length(expected) != length(actual)) stop("Numeric table verification length mismatch: ", label)
  same_na <- identical(is.na(expected), is.na(actual))
  if (!same_na || !identical(as.double(expected[!is.na(expected)]), as.double(actual[!is.na(actual)])))
    stop("Numeric table differs from saved results: ", label)
  TRUE
}

.report_group_indices <- function(data, columns) {
  if (!length(columns)) return(list(seq_len(nrow(data))))
  key <- do.call(paste, c(data[columns], sep = "\034"))
  split(seq_len(nrow(data)), key)
}

.report_matrix_tables <- function(source, out_dir, digits) {
  x <- .report_read(source)
  if (!nrow(x)) return(data.frame())
  required <- c("experiment", "task", "target", "metric", "scenario", "method", "mean", "sd", "replications")
  if (!all(required %in% names(x))) stop("Matrix summary lacks required fields: ", source)
  if (any(!is.finite(x$mean)) || any(x$replications < 1) || any(x$sd < 0, na.rm = TRUE))
    stop("Invalid matrix summary values: ", source)
  if (any(x$replications <= 1L & !is.na(x$sd))) stop("Single-replication sample SD must be NA: ", source)
  groups <- intersect(c("experiment", "task", "target", "n", "d", "m"), names(x))
  manifest <- list()
  for (ii in .report_group_indices(x, groups)) {
    g <- x[ii, , drop = FALSE]
    label <- paste(vapply(groups, function(nm) paste0(nm, "=", g[[nm]][1L]), character(1)), collapse = "; ")
    stem <- .report_safe(vapply(groups, function(nm) paste0(nm, "_", g[[nm]][1L]), character(1)))
    row_keys <- intersect(c("scenario", "method", "parameter_setting"), names(g))
    g$display <- paste0(formatC(g$mean, format = "f", digits = digits), " (",
                         ifelse(is.na(g$sd), "NA", formatC(g$sd, format = "f", digits = digits)), ")")
    display <- .report_pivot(g, row_keys, "metric", "display")
    numeric_parts <- list()
    for (statistic in intersect(c("mean", "sd", "mcse", "replications", "observations"), names(g))) {
      p <- .report_pivot(g, row_keys, "metric", statistic)
      names(p)[!names(p) %in% row_keys] <- paste0(names(p)[!names(p) %in% row_keys], "__", statistic)
      numeric_parts[[statistic]] <- p
    }
    numeric <- numeric_parts[[1L]]
    if (length(numeric_parts) > 1L) for (p in numeric_parts[-1L])
      numeric <- cbind(numeric, p[setdiff(names(p), row_keys)])
    display_file <- file.path(out_dir, paste0(stem, ".csv"))
    numeric_file <- file.path(out_dir, paste0(stem, "_numeric.csv"))
    latex_file <- file.path(out_dir, paste0(stem, ".tex"))
    .report_csv(display, display_file)
    .report_csv(numeric, numeric_file)
    .report_tex_table(display, latex_file, label, length(row_keys),
                       "Cells are mean (sample SD). NA denotes an undefined sample SD for one replication. Full precision is retained in the numeric CSV.")
    reloaded <- .report_read(numeric_file)
    source_key <- do.call(paste, c(g[row_keys], sep = "\034"))
    output_key <- do.call(paste, c(reloaded[row_keys], sep = "\034"))
    for (statistic in names(numeric_parts)) {
      expected <- g[[statistic]]
      actual <- vapply(seq_len(nrow(g)), function(j) {
        reloaded[[paste0(g$metric[j], "__", statistic)]][match(source_key[j], output_key)]
      }, numeric(1))
      .report_exact(expected, actual, paste(label, statistic))
    }
    manifest[[length(manifest) + 1L]] <- data.frame(kind = "matrix", source = normalizePath(source),
      group = label, display_csv = display_file, numeric_csv = numeric_file, latex = latex_file,
      source_rows = nrow(g), numeric_verified = TRUE, stringsAsFactors = FALSE)
  }
  do.call(rbind, manifest)
}

.report_factor_tables <- function(source, out_dir, digits) {
  x <- .report_read(source)
  if (!nrow(x)) return(data.frame())
  required <- c("scenario", "n", "d", "selector", "true_m", "estimated_m", "frequency", "count", "replications")
  if (!all(required %in% names(x))) stop("Factor frequency file lacks required fields: ", source)
  if (any(!is.finite(x$frequency)) || any(x$frequency < 0 | x$frequency > 1) ||
      any(x$replications < 1) || any(abs(x$frequency - x$count / x$replications) > 1e-12))
    stop("Invalid factor frequencies: ", source)
  manifest <- list()
  for (selector in unique(x$selector)) {
    g <- x[x$selector == selector, , drop = FALSE]
    g$choice <- paste0("m=", g$estimated_m)
    g$display <- formatC(g$frequency, digits = digits, format = "f")
    row_keys <- c("scenario", "n", "d", "true_m", "replications")
    display <- .report_pivot(g, row_keys, "choice", "display")
    numeric <- .report_pivot(g, row_keys, "choice", "frequency")
    stem <- paste0("factor_frequencies_", .report_safe(selector))
    display_file <- file.path(out_dir, paste0(stem, ".csv"))
    numeric_file <- file.path(out_dir, paste0(stem, "_numeric.csv"))
    latex_file <- file.path(out_dir, paste0(stem, ".tex"))
    .report_csv(display, display_file)
    .report_csv(numeric, numeric_file)
    .report_tex_table(display, latex_file, paste(selector, "factor-number selection frequencies"), length(row_keys))
    actual <- .report_read(numeric_file)
    source_key <- do.call(paste, c(g[row_keys], sep = "\034"))
    output_key <- do.call(paste, c(actual[row_keys], sep = "\034"))
    values <- vapply(seq_len(nrow(g)), function(j) actual[[g$choice[j]]][match(source_key[j], output_key)], numeric(1))
    .report_exact(g$frequency, values, paste("factor", selector))
    manifest[[length(manifest) + 1L]] <- data.frame(kind = "factors", source = normalizePath(source),
      group = selector, display_csv = display_file, numeric_csv = numeric_file, latex = latex_file,
      source_rows = nrow(g), numeric_verified = TRUE, stringsAsFactors = FALSE)
  }
  do.call(rbind, manifest)
}

.report_portfolio_tables <- function(source, out_dir, digits) {
  x <- .report_read(source)
  if (!nrow(x)) return(data.frame())
  required <- c("factor_setting", "period", "method", "annualized_risk")
  if (!all(required %in% names(x))) stop("Portfolio risk file lacks required fields: ", source)
  if (any(!is.finite(x$annualized_risk)) || any(x$annualized_risk < 0)) stop("Invalid annualized risks")
  test_source <- file.path(dirname(source), "hac_tests.csv")
  x$stars <- ""
  if (file.exists(test_source)) {
    h <- .report_read(test_source)
    if (nrow(h)) {
      hk <- paste(h$factor_setting, h$period, h$competitor, sep = "\034")
      if (anyDuplicated(hk)) stop("Duplicate portfolio significance tests: ", test_source)
      k <- paste(x$factor_setting, x$period, x$method, sep = "\034")
      ids <- match(k, hk)
      matched <- !is.na(ids)
      if ("stars" %in% names(h)) x$stars[matched] <- ifelse(is.na(h$stars[ids[matched]]), "", h$stars[ids[matched]])
      else if ("p_one_sided" %in% names(h)) {
        p <- h$p_one_sided[ids[matched]]
        x$stars[matched] <- ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", ""))))
      }
    }
    .report_csv(h, file.path(out_dir, "portfolio_hac_tests_full_precision.csv"))
  }
  x$display <- paste0(formatC(x$annualized_risk, digits = digits, format = "f"), x$stars)
  manifest <- list()
  for (setting in unique(x$factor_setting)) {
    g <- x[x$factor_setting == setting, , drop = FALSE]
    display <- .report_pivot(g, "method", "period", "display")
    numeric <- .report_pivot(g, "method", "period", "annualized_risk")
    stem <- paste0("portfolio_risk_factors_", .report_safe(setting))
    display_file <- file.path(out_dir, paste0(stem, ".csv"))
    numeric_file <- file.path(out_dir, paste0(stem, "_numeric.csv"))
    latex_file <- file.path(out_dir, paste0(stem, ".tex"))
    .report_csv(display, display_file)
    .report_csv(numeric, numeric_file)
    .report_tex_table(display, latex_file, paste("Annualized portfolio risk; factor setting", setting), 1L,
      "Significance marks are copied from the matching saved one-sided HAC tests; risks are in decimal units.")
    actual <- .report_read(numeric_file)
    values <- vapply(seq_len(nrow(g)), function(j) actual[[as.character(g$period[j])]][match(g$method[j], actual$method)], numeric(1))
    .report_exact(g$annualized_risk, values, paste("portfolio", setting))
    manifest[[length(manifest) + 1L]] <- data.frame(kind = "portfolio", source = normalizePath(source),
      group = setting, display_csv = display_file, numeric_csv = numeric_file, latex = latex_file,
      source_rows = nrow(g), numeric_verified = TRUE, stringsAsFactors = FALSE)
  }
  # The pooled table directly compares GR with each fixed-factor setting.
  pooled <- if ("pooled" %in% names(x)) x[as.logical(x$pooled), , drop = FALSE] else x[FALSE, , drop = FALSE]
  if (nrow(pooled)) {
    periods <- unique(pooled$period)
    for (period in periods) {
      g <- pooled[pooled$period == period, , drop = FALSE]
      display <- .report_pivot(g, "method", "factor_setting", "display")
      numeric <- .report_pivot(g, "method", "factor_setting", "annualized_risk")
      stem <- paste0("portfolio_factor_sensitivity_", .report_safe(period))
      display_file <- file.path(out_dir, paste0(stem, ".csv"))
      numeric_file <- file.path(out_dir, paste0(stem, "_numeric.csv"))
      latex_file <- file.path(out_dir, paste0(stem, ".tex"))
      .report_csv(display, display_file)
      .report_csv(numeric, numeric_file)
      .report_tex_table(display, latex_file, paste("Pooled portfolio factor sensitivity", period), 1L)
      actual <- .report_read(numeric_file)
      values <- vapply(seq_len(nrow(g)), function(j) actual[[as.character(g$factor_setting[j])]][match(g$method[j], actual$method)], numeric(1))
      .report_exact(g$annualized_risk, values, paste("portfolio pooled", period))
      manifest[[length(manifest) + 1L]] <- data.frame(kind = "portfolio_factor_sensitivity", source = normalizePath(source),
        group = period, display_csv = display_file, numeric_csv = numeric_file, latex = latex_file,
        source_rows = nrow(g), numeric_verified = TRUE, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, manifest)
}

write_result_tables <- function(results_dir, out_dir = file.path(results_dir, "tables"), digits = 4L) {
  if (!dir.exists(results_dir)) stop("Results directory does not exist: ", results_dir)
  digits <- as.integer(digits)
  if (is.na(digits) || digits < 0L || digits > 12L) stop("digits must be between 0 and 12")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  results_dir <- normalizePath(results_dir)
  out_dir <- normalizePath(out_dir)
  target_names <- c("metrics_summary.csv", "factor_frequencies.csv", "annualized_risk.csv")
  files <- list.files(results_dir, recursive = TRUE, full.names = TRUE)
  files <- files[basename(files) %in% target_names]
  # Ignore any previous export tree inside the supplied results directory.
  out_prefix <- paste0(gsub("\\\\", "/", out_dir), "/")
  files <- files[!startsWith(gsub("\\\\", "/", files), out_prefix)]
  if (!length(files)) stop("No saved matrix, factor or portfolio summaries found: ", results_dir)
  # Old failed runs may already contain subset summaries. Never export them
  # as final tables. Imported/synthetic summaries without a manifest remain
  # supported, but any accompanying simulation manifest must certify complete.
  for (source_dir in unique(dirname(files))) {
    manifest_path <- file.path(source_dir, "manifest.rds")
    if (file.exists(manifest_path)) {
      source_manifest <- readRDS(manifest_path)
      if (!identical(source_manifest$status, "complete"))
        stop("Cannot export summaries from a run whose manifest is not complete: ",
             manifest_path)
    }
  }
  manifest <- list()
  source_dirs <- unique(dirname(files))
  for (source in sort(files)) {
    # Distinct runs are exported separately, never pooled or overwritten.
    target_dir <- if (length(source_dirs) == 1L) out_dir else
      file.path(out_dir, .report_safe(substring(dirname(source), nchar(results_dir) + 2L)))
    dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
    z <- switch(basename(source),
      metrics_summary.csv = .report_matrix_tables(source, target_dir, digits),
      factor_frequencies.csv = .report_factor_tables(source, target_dir, digits),
      annualized_risk.csv = .report_portfolio_tables(source, target_dir, digits))
    if (!is.null(z) && nrow(z)) manifest[[length(manifest) + 1L]] <- z
  }
  if (!length(manifest)) stop("Summary files contained no result rows")
  manifest <- do.call(rbind, manifest)
  rownames(manifest) <- NULL
  .report_csv(manifest, file.path(out_dir, "table_manifest.csv"))
  note <- c("Tables are generated from saved result summaries, with no manuscript numbers hard-coded.",
            "Display CSVs and LaTeX use rounded mean (sample SD); a one-replication SD is NA.",
            "Every numeric companion CSV preserves 17 significant digits and is reloaded for exact verification.",
            "Separate runs are never combined. Read table_manifest.csv for each source and output path.",
            "LaTeX uses standard table/tabular/hline environments and requires no extra table package.")
  writeLines(note, file.path(out_dir, "README.txt"))
  invisible(manifest)
}
