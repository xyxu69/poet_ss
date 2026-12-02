#!/usr/bin/env Rscript
# Independent public smoke check: no historical source, archived fits, or licensed data.
args <- commandArgs(TRUE)
if (any(!startsWith(args, "--report=") & !args %in% "--help"))
  stop("Options: --report=PATH, --help")
if ("--help" %in% args) {
  cat("Rscript --vanilla supplement/smoke.R [--report=PATH]\n",
      "One normal sample per task, n=60,d=24,m=3; six precision methods plus S1/S2,\n",
      "and four covariance methods. Formal grids and CV folds are retained.\n",
      "This is a functional smoke check, not a full paper-result reproduction.\n")
  quit(status = 0L)
}
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = TRUE)))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
for (package in c("glasso", "glassoFast", "jsonlite", "digest", "pcaPP"))
  if (!requireNamespace(package, quietly = TRUE)) stop("Missing ", package, "; see supplement/install_dependencies.R")
source(file.path(root, "common.R"), encoding = "UTF-8")
frozen_files <- file.path(root, c("common.R", "scatter.R", "covariance.R", "precision.R", "factor.R", "empirical.R"))
before <- tools::md5sum(frozen_files)
scratch <- tempfile("poet_public_smoke_")
dir.create(scratch)

check_task <- function(task, methods, experiments, expected_metrics, expected_parameters) {
  cfg <- paper_config(task)
  stopifnot(identical(cfg$methods, methods), cfg$cv$folds == 5L, cfg$cv$repeats == 2L,
    length(cfg$cv$C_grid) == 15L, cfg$cv$pilot_folds == 5L,
    cfg$cv$pilot_repeats == 1L, length(cfg$cv$pilot_C_grid) == 10L)
  if (task == "precision") stopifnot(cfg$cv$local_refine_points == 0L,
    cfg$flw$precision_delta_multiplier == 1)
  if (task == "covariance") stopifnot(cfg$cv$local_refine_points == 2L,
    cfg$covariance$tme_pilot_objective == "covariance_frobenius",
    cfg$covariance$shape_seed_rule == "common_covariance_outer_folds",
    cfg$covariance$radial_family == "absolute_h10")
  # Only sample dimensions change; task profile files remain untouched.
  cfg$simulation$n <- 60L
  cfg$simulation$d <- 24L
  cfg$implementation_hash <- implementation_fingerprint()
  original_fit <- fit_tuned
  calls <- list()
  assign("fit_tuned", function(X, method, task = "scatter", m = 3L,
                               cfg = default_config(), seed = 1L, time_order = FALSE, ...) {
    hash <- digest::digest(X, algo = "sha256")
    answer <- original_fit(X, method, task, m, cfg, seed, time_order, ...)
    stopifnot(identical(hash, digest::digest(X, algo = "sha256")))
    outer_hash <- NA_character_
    if (task == "covariance") {
      supplied <- list(...)$splits
      actual <- if (!is.null(answer$cv$shape)) answer$cv$shape$splits else answer$cv$splits
      stopifnot(!is.null(supplied), identical(actual, supplied))
      if (!is.null(answer$cv$shape)) stopifnot(identical(answer$cv$scale$splits, supplied),
        answer$cv$shape_seed == seed, answer$cv$scale_seed == seed)
      outer_hash <- digest::digest(actual, algo = "sha256")
    }
    calls[[length(calls) + 1L]] <<- data.frame(task = task, method = method, input_sha256 = hash,
      outer_cv_hash = outer_hash, C = answer$C, stringsAsFactors = FALSE)
    matrix <- if (task == "precision") answer$precision else if (task == "covariance") answer$covariance else NULL
    if (!is.null(matrix)) stopifnot(is.matrix(matrix), all(is.finite(matrix)),
      max(abs(matrix - t(matrix))) < 1e-8 * max(1, max(abs(matrix))),
      min(eigen(matrix, symmetric = TRUE, only.values = TRUE)$values) > 0)
    answer
  }, envir = .GlobalEnv)
  on.exit(assign("fit_tuned", original_fit, envir = .GlobalEnv), add = TRUE)
  started <- proc.time()[["elapsed"]]
  result <- run_simulation_suite(cfg, file.path(scratch, task), experiments = experiments,
                                rep_ids = 7L, scenarios = "normal")
  elapsed <- proc.time()[["elapsed"]] - started
  calls <- do.call(rbind, calls)
  main_calls <- calls[calls$task == task, , drop = FALSE]
  stopifnot(nrow(main_calls) == length(methods), setequal(main_calls$method, methods),
    length(unique(main_calls$input_sha256)) == 1L, all(is.finite(main_calls$C)), all(main_calls$C > 0))
  read_result <- function(name) read.csv(file.path(result$result_directory, name), stringsAsFactors = FALSE)
  metrics <- read_result("metrics_long.csv")
  selected <- read_result("selected_parameters.csv")
  cv <- read_result("cv_fold_scores.csv")
  manifest <- readRDS(file.path(result$result_directory, "manifest.rds"))
  stopifnot(identical(manifest$status, "complete"), nrow(metrics) == expected_metrics,
    nrow(selected) == expected_parameters, all(is.finite(metrics$value)))
  identities <- .slurm_validate_shared_data(selected)
  if (task == "covariance") stopifnot(length(unique(main_calls$outer_cv_hash)) == 1L,
    !anyNA(main_calls$outer_cv_hash), !anyNA(selected$outer_cv_hash),
    length(unique(selected$outer_cv_hash)) == 1L,
    identical(unique(selected$outer_cv_hash), unique(main_calls$outer_cv_hash)))
  reuse <- if (task == "precision") .slurm_validate_ss_reuse(selected, cv) else NULL
  if (task == "precision") {
    stopifnot(sum(main_calls$method == "SS") == 1L, reuse$pairs_checked == 1L,
              reuse$cv_pairs_checked == 1L)
    # Exercise rejection, not only acceptance, of accidentally mixed samples.
    bad <- selected
    row <- which(bad$task == "precision" & bad$method == "TME")[1L]
    bad$input_matrix_sha256[row] <- paste0("different-", bad$input_matrix_sha256[row])
    rejected <- tryCatch({ .slurm_validate_shared_data(bad); FALSE }, error = function(e) TRUE)
    stopifnot(rejected)
  }
  list(methods = methods, n = 60L, d = 24L, m = 3L, scenario = "normal", replication = 7L,
    elapsed_seconds = elapsed, metric_rows = nrow(metrics), parameter_rows = nrow(selected),
    cv_rows = nrow(cv), all_main_methods_share_actual_X = TRUE,
    main_input_sha256 = unique(main_calls$input_sha256), input_unchanged_after_fitting = TRUE,
    common_actual_outer_partitions = if (task == "covariance") TRUE else NULL,
    common_outer_cv_sha256 = if (task == "covariance") unique(main_calls$outer_cv_hash) else NULL,
    precision_S2_reuse = reuse, shared_data_groups = nrow(identities),
    selected_parameters = selected[c("task", "method", "selected_C", "selected_radial_multiplier")])
}
report <- list(status = "PASS", formal_cv_rules_retained = TRUE,
  precision = check_task("precision", c("SS", "TME", "IPSN", "FLW", "SAMPLE", "RegTME"),
                         c("precision", "hybrid"), 47L, 8L),
  covariance = check_task("covariance", c("TME", "IPSN", "FLW", "SAMPLE"), "covariance", 12L, 4L),
  scope = "Small independent functional check only; no historical package or empirical data, no formal paper-result rerun.")
stopifnot(identical(before, tools::md5sum(frozen_files)))
report$core_and_profile_files_unchanged <- TRUE
report$session <- capture.output(sessionInfo())
report_arg <- args[startsWith(args, "--report=")]
if (length(report_arg) > 1L) stop("Supply --report only once")
if (length(report_arg)) {
  report_file <- sub("^--report=", "", report_arg)
  dir.create(dirname(report_file), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(report, report_file, pretty = TRUE, auto_unbox = TRUE, digits = 17, null = "null")
}
cat("PASS: independent precision + covariance smoke checks; no empirical data were read.\n",
    "Precision seconds:", report$precision$elapsed_seconds,
    "; covariance seconds:", report$covariance$elapsed_seconds, "\n")
