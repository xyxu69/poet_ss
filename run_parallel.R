#!/usr/bin/env Rscript
# Parallel replication runner called by run.R, locally or inside a Slurm job.
# Each worker generates one sample and fits every configured method to it.

.slurm_option <- function(args, name, default = NULL) {
  hits <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hits) > 1L) stop("Duplicate --", name, " option")
  if (length(hits)) sub(paste0("^--", name, "="), "", hits) else default
}

.slurm_csv_values <- function(value) {
  if (is.null(value) || !nzchar(value)) return(character())
  unique(trimws(strsplit(value, ",", fixed = TRUE)[[1L]]))
}

.slurm_write_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(".partial-", tmpdir = dirname(path))
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  saveRDS(x, temporary, version = 3L)
  if (!file.exists(path)) {
    if (!file.rename(temporary, path)) stop("Cannot commit ", path)
  } else {
    if (!file.copy(temporary, path, overwrite = TRUE)) stop("Cannot replace ", path)
    unlink(temporary)
  }
  invisible(path)
}

.slurm_read_csv <- function(path) {
  if (!file.exists(path)) stop("Missing shard result: ", path)
  opening <- readLines(path, n = 6L, warn = FALSE)
  if (!length(opening) || all(grepl('^[[:space:]",]*$', opening))) return(data.frame())
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                  na.strings = c("", "NA"))
}

.slurm_write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  # Preserve the numeric values parsed from shard CSV files exactly.
  y <- x
  for (nm in names(y)) if (is.numeric(y[[nm]]))
    y[[nm]] <- vapply(y[[nm]], function(z) if (is.na(z)) "NA" else sprintf("%.17g", z), character(1))
  utils::write.csv(y, path, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
  invisible(path)
}

.slurm_positive_integer <- function(x, name) {
  y <- suppressWarnings(as.integer(x))
  if (length(y) != 1L || is.na(y) || y < 1L || as.double(x) != y)
    stop(name, " must be one positive integer")
  y
}

slurm_driver_plan <- function(cfg, experiments, scenarios, rep_ids = NULL) {
  allowed <- c("scatter", "covariance", "precision", "hybrid", "factors", "fixed",
               "shape_scale", "penalty_sensitivity")
  if (!length(experiments) || any(!experiments %in% allowed)) stop("Unknown or empty --experiments")
  if (!length(scenarios) || any(!scenarios %in% c("normal", "t4", "t2.2", "mixture")))
    stop("Unknown or empty --scenarios")
  matrix_reps <- .slurm_positive_integer(cfg$simulation$reps, "simulation.reps")
  factor_reps <- .slurm_positive_integer(cfg$simulation$factor_reps, "simulation.factor_reps")
  penalty_reps <- if (is.null(cfg$simulation$penalty_reps)) 12L else
    .slurm_positive_integer(cfg$simulation$penalty_reps, "simulation.penalty_reps")
  if (!is.null(rep_ids) && (!length(rep_ids) || anyNA(rep_ids) || any(rep_ids < 1L) || anyDuplicated(rep_ids)))
    stop("--rep-ids must contain unique positive integers")
  caps <- c(scatter = matrix_reps, covariance = matrix_reps, precision = matrix_reps,
            hybrid = matrix_reps, fixed = matrix_reps, shape_scale = matrix_reps,
            factors = factor_reps, penalty_sensitivity = min(matrix_reps, penalty_reps))
  shape_scenarios <- cfg$simulation$shape_scale_scenarios
  if (is.null(shape_scenarios)) shape_scenarios <- c("normal", "t2.2")
  # Keep the manuscript diagnostic restricted to these two scenarios even if
  # a supplied configuration accidentally requests more.
  shape_scenarios <- intersect(shape_scenarios, c("normal", "t2.2"))
  rows <- list()
  for (scenario in scenarios) {
    possible <- experiments
    if (!scenario %in% shape_scenarios) possible <- setdiff(possible, "shape_scale")
    if (!length(possible)) next
    ids <- if (is.null(rep_ids)) seq_len(max(caps[possible])) else sort(rep_ids)
    for (rep_id in ids) {
      tasks <- possible[rep_id <= caps[possible]]
      if (!length(tasks)) next
      rows[[length(rows) + 1L]] <- data.frame(scenario = scenario, replication = rep_id,
        experiments = paste(tasks, collapse = ","), stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(data.frame(task_id = character(), scenario = character(),
                                      replication = integer(), experiments = character()))
  plan <- do.call(rbind, rows)
  plan$task_id <- sprintf("%s_rep_%04d", gsub("[.]", "p", plan$scenario), plan$replication)
  plan <- plan[c("task_id", "scenario", "replication", "experiments")]
  rownames(plan) <- NULL
  plan
}

.slurm_expected_counts <- function(plan, cfg) {
  methods <- cfg$methods
  if (is.null(methods)) methods <- c("SS", "TME", "IPSN", "FLW", "SAMPLE", "RegTME")
  scatter_methods <- intersect(c("TME", "IPSN", "FLW", "SAMPLE", "RegTME"), methods)
  covariance_methods <- intersect(c("TME", "IPSN", "FLW", "SAMPLE"), methods)
  precision_methods <- intersect(c("SS", "TME", "IPSN", "FLW", "SAMPLE", "RegTME"), methods)
  fixed_methods <- intersect(names(cfg$simulation$fixed_C), methods)
  if (is.null(cfg$simulation$fixed_C)) fixed_methods <- covariance_methods
  scale_methods <- intersect(c("TME", "IPSN"), methods)
  n_penalty <- length(unique(cfg$simulation$penalty_C))
  if (!n_penalty) n_penalty <- 7L
  det_reps <- if (is.null(cfg$simulation$det_diagnostic_reps)) 2L else cfg$simulation$det_diagnostic_reps
  n_dims <- length(cfg$simulation$factor_dims)
  if (!n_dims) n_dims <- 4L
  metric_counts <- c(scatter = length(scatter_methods) * 5L,
    covariance = length(covariance_methods) * 3L, precision = length(precision_methods) * 6L,
    hybrid = 11L, fixed = length(fixed_methods) * 3L, shape_scale = length(scale_methods) * 21L,
    factors = 0L, penalty_sensitivity = length(precision_methods) * n_penalty * 6L)
  parameter_counts <- c(scatter = length(scatter_methods), covariance = length(covariance_methods),
    precision = length(precision_methods), hybrid = 2L, fixed = length(fixed_methods),
    shape_scale = 0L, factors = 0L, penalty_sensitivity = length(precision_methods) * n_penalty)
  counts <- c(metrics = 0L, parameters = 0L, factors = 0L, determinants = 0L)
  for (i in seq_len(nrow(plan))) {
    expts <- .slurm_csv_values(plan$experiments[i])
    counts["metrics"] <- counts["metrics"] + sum(metric_counts[expts])
    counts["parameters"] <- counts["parameters"] + sum(parameter_counts[expts])
    if ("factors" %in% expts) counts["factors"] <- counts["factors"] + 2L * n_dims
    if ("penalty_sensitivity" %in% expts && plan$replication[i] <= det_reps)
      counts["determinants"] <- counts["determinants"] + 2L * length(precision_methods) * n_penalty
  }
  counts
}

.slurm_shard <- function(task, cfg, out, signature) {
  status_file <- file.path(out, "task_status", paste0(task$task_id, ".rds"))
  shard <- file.path(out, "scenarios", task$scenario, "shards", sprintf("rep_%04d", task$replication))
  if (file.exists(status_file)) {
    previous <- readRDS(status_file)
    if (identical(previous$status, "complete") && identical(previous$run_signature, signature) &&
        file.exists(file.path(previous$result_directory, "manifest.rds"))) {
      manifest <- readRDS(file.path(previous$result_directory, "manifest.rds"))
      if (identical(manifest$status, "complete")) {
        previous$reused <- TRUE
        return(previous)
      }
    }
  }
  dir.create(shard, recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(shard, "worker.log")
  log_connection <- file(log_file, open = "at")
  sink(log_connection, type = "output")
  sink(log_connection, type = "message")
  on.exit({sink(type = "message"); sink(type = "output"); close(log_connection)}, add = TRUE)
  state <- list(status = "running", task_id = task$task_id, scenario = task$scenario,
    replication = task$replication, experiments = task$experiments,
    started_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
    run_signature = signature, pid = Sys.getpid(), hostname = Sys.info()[["nodename"]],
    worker_log = log_file, reused = FALSE)
  .slurm_write_rds(state, status_file)
  cat("Starting", task$task_id, "with", task$experiments, "\n")
  result <- tryCatch({
    answer <- run_simulation_suite(cfg, shard,
      experiments = .slurm_csv_values(task$experiments), rep_ids = task$replication,
      scenarios = task$scenario)
    state$status <- "complete"
    state$result_directory <- answer$result_directory
    state$finished_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
    state
  }, error = function(e) {
    state$status <- "failed"
    state$error <- conditionMessage(e)
    if (inherits(e, "poet_simulation_failure")) {
      state$result_directory <- e$result_directory
      state$partial_results <- TRUE
      state$config_fingerprint <- e$config_fingerprint
    }
    state$finished_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
    cat("FAILED", task$task_id, conditionMessage(e), "\n")
    state
  })
  .slurm_write_rds(result, status_file)
  result
}

.slurm_check_keys <- function(data, columns, label) {
  if (!nrow(data)) return(invisible(TRUE))
  if (!all(columns %in% names(data))) stop("Incomplete ", label, " schema")
  key <- do.call(paste, c(data[columns], sep = "\034"))
  if (anyDuplicated(key)) stop("Duplicate ", label, " across replication shards")
  invisible(TRUE)
}

.slurm_validate_ss_reuse <- function(parameters, cv) {
  if (!nrow(parameters)) return(list(pairs_checked = 0L))
  main <- parameters[parameters$experiment == "precision" & parameters$task == "precision" & parameters$method == "SS", , drop = FALSE]
  own <- parameters[parameters$experiment == "hybrid" & parameters$task == "hybrid_precision" & parameters$method == "SS", , drop = FALSE]
  if (!nrow(main) || !nrow(own)) return(list(pairs_checked = 0L,
    note = "Both precision and hybrid are required in the same invocation for cross-checking."))
  keys <- c("scenario", "replication", "n", "d")
  identities <- c("selected_C", "seed", "data_fingerprint", "sample_hash", "input_matrix_sha256")
  if (!all(c(keys, identities) %in% names(parameters))) stop("Missing SS precision/S2 identity columns")
  if (!nrow(cv)) stop("Missing SS precision/S2 CV details")
  cv_required <- c(keys, "method", "experiment", "task", "C", "radial_mult", "repeat_id", "fold",
                   "n_train", "n_validation", "score", "error")
  if (!all(cv_required %in% names(cv))) stop("Incomplete SS precision/S2 CV schema")
  main_key <- do.call(paste, c(main[keys], sep = "|"))
  own_key <- do.call(paste, c(own[keys], sep = "|"))
  ids <- match(own_key, main_key)
  if (anyNA(ids)) stop("An S2 result lacks its matching main SS precision fit")
  for (column in identities)
    if (!identical(own[[column]], main[[column]][ids]))
      stop("S2 re-tuned or changed the main SS precision fit: ", column)
  compared <- 0L
  if (nrow(cv)) for (i in seq_len(nrow(own))) {
    eligible <- cv$method == "SS" & cv$scenario == own$scenario[i] &
      cv$replication == own$replication[i] & cv$n == own$n[i] & cv$d == own$d[i]
    a <- cv[eligible & cv$experiment == "precision" & cv$task == "precision", , drop = FALSE]
    b <- cv[eligible & cv$experiment == "hybrid" & cv$task == "hybrid_precision", , drop = FALSE]
    compare <- intersect(c("C", "radial_mult", "repeat_id", "fold", "n_train", "n_validation", "score", "kkt", "error"), names(cv))
    if (!nrow(a) || !nrow(b)) stop("Missing SS precision/S2 CV details")
    a <- a[do.call(order, a[intersect(c("C", "radial_mult", "repeat_id", "fold"), names(a))]), compare, drop = FALSE]
    b <- b[do.call(order, b[intersect(c("C", "radial_mult", "repeat_id", "fold"), names(b))]), compare, drop = FALSE]
    rownames(a) <- rownames(b) <- NULL
    if (!identical(a, b)) stop("S2 CV details differ from the main SS precision fit")
    compared <- compared + 1L
  }
  list(pairs_checked = nrow(own), cv_pairs_checked = compared,
       note = "Same observation-content hash, population-target hash, fitting task, seed, selected C, and fold scores; evaluation target alone differs.")
}

.slurm_validate_shared_data <- function(parameters) {
  if (!nrow(parameters)) return(data.frame())
  required <- c("experiment", "task", "scenario", "replication", "n", "d", "method",
                "input_matrix_sha256", "sample_hash")
  if (!all(required %in% names(parameters))) stop("Missing actual sample-content identities")
  groups <- split(seq_len(nrow(parameters)), do.call(paste,
    c(parameters[c("experiment", "task", "scenario", "replication", "n", "d")], sep = "|")))
  do.call(rbind, lapply(groups, function(ix) {
    z <- parameters[ix, , drop = FALSE]
    if (anyNA(z$input_matrix_sha256) || anyNA(z$sample_hash) ||
        length(unique(z$input_matrix_sha256)) != 1L || length(unique(z$sample_hash)) != 1L)
      stop("Methods in one repetition did not use identical observations/targets")
    data.frame(experiment=z$experiment[1L], task=z$task[1L], scenario=z$scenario[1L],
      replication=z$replication[1L], n=z$n[1L], d=z$d[1L],
      methods=paste(sort(unique(z$method)),collapse=","),
      input_matrix_sha256=z$input_matrix_sha256[1L], sample_hash=z$sample_hash[1L],
      all_methods_share_data=TRUE, stringsAsFactors=FALSE)
  }))
}

.slurm_aggregate <- function(status, plan, cfg, out, signature, tables = TRUE) {
  complete <- Filter(function(x) identical(x$status, "complete"), status)
  all_complete <- length(complete) == nrow(plan)
  destination <- file.path(out, "results", if (all_complete) "combined" else "partial")
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  # Failed suites can contain completed main-method rows. Include those raw
  # rows in an explicitly partial export rather than hiding them; do not turn
  # a partial shard into a completed task or relax any expected row count.
  available <- Filter(function(x) identical(x$status, "complete") ||
    (identical(x$status, "failed") && isTRUE(x$partial_results) &&
     is.character(x$result_directory) && length(x$result_directory) == 1L), status)
  expected_fingerprint <- .sim_hash(list(config = cfg, source_hashes = .sim_source_hashes(cfg),
                                        rng_kind = RNGkind()))
  for (entry in available) {
    if (!identical(entry$run_signature, signature)) stop("Mismatched shard run signature")
    path <- file.path(entry$result_directory, "manifest.rds")
    if (!file.exists(path)) stop("Missing available shard manifest: ", path)
    manifest <- readRDS(path)
    if (!identical(manifest$config_fingerprint, expected_fingerprint))
      stop("Shard output belongs to a different configuration or source revision: ", path)
    expected_status <- if (identical(entry$status, "complete")) "complete" else "failed"
    if (!identical(manifest$status, expected_status)) stop("Shard/manifest status mismatch: ", path)
  }
  directories <- vapply(available, `[[`, character(1), "result_directory")
  filenames <- c(metrics = "metrics_long.csv", cv = "cv_fold_scores.csv",
                  parameters = "selected_parameters.csv", factors = "factor_selections.csv",
                  determinants = "determinant_diagnostics.csv")
  parts <- lapply(filenames, function(filename) {
    combined <- .sim_rbind(lapply(directories, function(folder) .slurm_read_csv(file.path(folder, filename))))
    .slurm_write_csv(combined, file.path(destination, filename))
    combined
  })
  expected <- .slurm_expected_counts(plan, cfg)
  actual <- vapply(parts[c("metrics", "parameters", "factors", "determinants")], nrow, integer(1))
  if (all_complete && !identical(as.double(actual), as.double(expected)))
    stop("Complete task statuses have incomplete output counts. Expected ", paste(expected, collapse = ","),
         "; observed ", paste(actual, collapse = ","))
  .slurm_check_keys(parts$metrics, c("experiment", "task", "scenario", "method", "replication", "n", "d", "m", "target", "metric", "parameter_setting"), "losses")
  .slurm_check_keys(parts$factors, c("scenario", "selector", "replication", "n", "d"), "factor estimates")
  .slurm_check_keys(parts$determinants, c("scenario", "method", "replication", "fold", "C", "n", "d"), "determinant diagnostics")
  shared_data <- .slurm_validate_shared_data(parts$parameters)
  .slurm_write_csv(shared_data, file.path(destination, "shared_data_identity.csv"))
  reuse <- .slurm_validate_ss_reuse(parts$parameters, parts$cv)
  manifest <- list(status = if (all_complete) "complete" else "incomplete", run_signature = signature,
    config = cfg, expected_counts = expected, observed_counts = actual,
    planned_tasks = nrow(plan), completed_tasks = length(complete),
    failed_tasks = sum(vapply(status, function(x) identical(x$status, "failed"), logical(1))),
    failed_shards_with_partial_raw_outputs = sum(vapply(available,
      function(x) identical(x$status, "failed"), logical(1))),
    precision_S2_reuse = reuse, shared_data_groups_checked = nrow(shared_data), shard_results = directories,
    finished_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
    note = paste("Independent replication subdirectories; completed raw rows from failed shards are labelled partial.",
                 "Failed or unfinished replications are never silently averaged away; complete mean tables require every planned task."))
  if (all_complete) {
    .slurm_write_csv(summarize_simulation_metrics(parts$metrics), file.path(destination, "metrics_summary.csv"))
    .slurm_write_csv(.sim_factor_frequencies(parts$factors), file.path(destination, "factor_frequencies.csv"))
    if (tables && (nrow(parts$metrics) || nrow(parts$factors))) write_result_tables(destination)
  }
  .slurm_write_rds(manifest, file.path(destination, "slurm_manifest.rds"))
  jsonlite::write_json(manifest, file.path(destination, "slurm_manifest.json"),
    auto_unbox = TRUE, pretty = TRUE, digits = 17, null = "null", na = "null")
  if (!all_complete) stop("Formal run is incomplete. Only explicitly labelled partial raw outputs were merged; no complete-run mean table was produced. See task_status and parallel_status.rds.")
  destination
}

slurm_driver_main <- function(args = commandArgs(TRUE)) {
  if (!length(args) || "--help" %in% args) {
    cat(paste(c("Internal parallel driver; the public experiment entry is run.R.",
      "Rscript run.R --task=precision --run --scenarios=normal --workers=8 --out=outputs/precision_normal",
      "Options: --experiments=CSV --scenarios=CSV --workers=N --config=FILE --out=DIR",
      "Optional: --root=PROJECT_DIR --rep-ids=1,2,3 --dry-run --aggregate-only --no-tables --help",
      "Formal caps come from config: matrix/hybrid/fixed=100, factors=1000, penalty=12.",
      "shape_scale is scheduled only for normal/t2.2. Each replication has a separate subtree.",
      "Submit precision,hybrid together, once per scenario, to verify S2 uses exactly the main SS precision selection.",
      "Use --dry-run to write and inspect the task plan without fitting. Use --aggregate-only after jobs complete.",
      "Failures keep checkpoints and stop complete-run summaries; rerunning the same command resumes complete tasks."), collapse = "\n"), "\n")
    return(invisible(NULL))
  }
  value_options <- c("root", "experiments", "scenarios", "workers", "config", "out", "rep-ids")
  flags <- c("--help", "--dry-run", "--aggregate-only", "--no-tables")
  known <- args %in% flags | vapply(args, function(a) any(startsWith(a, paste0("--", value_options, "="))), logical(1))
  if (any(!known)) stop("Unknown arguments: ", paste(args[!known], collapse = " "))
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script_path <- if (length(script_arg)) normalizePath(sub("^--file=", "", script_arg[1L]), mustWork = TRUE) else NULL
  root <- .slurm_option(args, "root", Sys.getenv("POET_ROOT", unset = ""))
  if (!nzchar(root)) {
    candidates <- unique(c(if (!is.null(script_path)) dirname(script_path), getwd()))
    exists <- vapply(candidates, function(p) file.exists(file.path(p, "load.R")), logical(1))
    if (!any(exists)) stop("Cannot find load.R; supply --root=/path/project")
    root <- candidates[which(exists)[1L]]
  }
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "load.R"))) stop("--root does not contain load.R")
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", RCPP_PARALLEL_NUM_THREADS = "1")
  source(file.path(root, "load.R"), encoding = "UTF-8")
  cfg_path <- .slurm_option(args, "config")
  if (is.null(cfg_path)) stop("Choose a task profile through run.R, or supply --config explicitly")
  if (!file.exists(cfg_path)) cfg_path <- file.path(root, cfg_path)
  cfg_path <- normalizePath(cfg_path, winslash = "/", mustWork = TRUE)
  cfg <- read_config(cfg_path)
  cfg$implementation_hash <- implementation_fingerprint()
  rng_kind <- RNGkind()
  experiments <- .slurm_csv_values(.slurm_option(args, "experiments", "scatter,covariance,precision,hybrid,factors,fixed,shape_scale,penalty_sensitivity"))
  scenarios <- .slurm_csv_values(.slurm_option(args, "scenarios", "normal,t4,t2.2,mixture"))
  rep_text <- .slurm_option(args, "rep-ids")
  rep_ids <- if (is.null(rep_text)) NULL else suppressWarnings(as.integer(.slurm_csv_values(rep_text)))
  plan <- slurm_driver_plan(cfg, experiments, scenarios, rep_ids)
  allocated <- Sys.getenv("SLURM_CPUS_PER_TASK", unset = "")
  workers <- .slurm_positive_integer(.slurm_option(args, "workers", if (nzchar(allocated)) allocated else "1"), "--workers")
  if (nzchar(allocated) && workers > .slurm_positive_integer(allocated, "SLURM_CPUS_PER_TASK"))
    stop("--workers exceeds the CPUs allocated by Slurm")
  out <- .slurm_option(args, "out", file.path(root, "outputs", "slurm_scenarios"))
  if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", out)) out <- file.path(root, out)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  out <- normalizePath(out, winslash = "/", mustWork = TRUE)
  driver_files <- file.path(root, c("run.R", "run_parallel.R"))
  driver_hash <- paste(unname(tools::md5sum(driver_files)), collapse = ":")
  signature <- .sim_hash(list(config = cfg, experiments = sort(experiments), scenarios = sort(scenarios),
                              rep_ids = rep_ids, driver_hash = driver_hash, rng_kind = rng_kind))
  frozen_path <- file.path(out, "driver_frozen.rds")
  if (file.exists(frozen_path)) {
    previous <- readRDS(frozen_path)
    if (!identical(previous$run_signature, signature))
      stop("Output directory belongs to a different configuration, source revision or task request. Choose a new --out.")
  }
  frozen <- list(run_signature = signature, config = cfg, config_file = cfg_path,
                 driver_hash = driver_hash, rng_kind = rng_kind,
                 experiments = experiments, scenarios = scenarios,
                 rep_ids = rep_ids, planned_tasks = nrow(plan), expected_counts = .slurm_expected_counts(plan, cfg))
  .slurm_write_rds(frozen, frozen_path)
  record_run_environment(cfg, out)
  .slurm_write_csv(plan, file.path(out, "task_plan.csv"))
  cat("Planned", nrow(plan), "independent replication tasks; requested workers", workers, "\n")
  cat("Expected output rows:", paste(names(frozen$expected_counts), frozen$expected_counts, collapse = "; "), "\n")
  if ("--dry-run" %in% args || !nrow(plan)) {
    cat(if (!nrow(plan)) "No eligible scenario/experiment tasks.\n" else "Dry run: no models were fitted.\n")
    return(invisible(plan))
  }
  if ("--aggregate-only" %in% args) {
    status <- lapply(plan$task_id, function(id) {
      p <- file.path(out, "task_status", paste0(id, ".rds"))
      if (!file.exists(p)) return(list(status = "unfinished", task_id = id))
      x <- readRDS(p)
      if (!identical(x$run_signature, signature)) stop("Mismatched task status: ", p)
      x
    })
  } else {
    workers <- min(workers, nrow(plan))
    cluster <- parallel::makePSOCKcluster(workers, outfile = file.path(out, "cluster.log"))
    status <- tryCatch({
      libraries <- .libPaths()
      functions <- c(".slurm_option", ".slurm_csv_values", ".slurm_write_rds", ".slurm_shard")
      parallel::clusterExport(cluster, c("root", "cfg", "out", "signature", "libraries", "rng_kind"), envir = environment())
      parallel::clusterExport(cluster, functions, envir = environment(slurm_driver_main))
      parallel::clusterEvalQ(cluster, {
        do.call(RNGkind, as.list(rng_kind))
        .libPaths(libraries)
        Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
                   BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
        if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1L)
        source(file.path(root, "load.R"), encoding = "UTF-8")
        NULL
      })
      tasks <- lapply(seq_len(nrow(plan)), function(i) as.list(plan[i, , drop = FALSE]))
      # A replication can take much longer than its neighbours. Dispatch one
      # replication per message so an early slow block cannot strand a worker.
      # Every stochastic operation is seeded from the task, not its worker.
      parallel::parLapplyLB(cluster, tasks, function(task) .slurm_shard(task, cfg, out, signature),
                           chunk.size = 1L)
    }, finally = parallel::stopCluster(cluster))
  }
  .slurm_write_rds(status, file.path(out, "parallel_status.rds"))
  status_table <- .sim_rbind(lapply(status, function(s) data.frame(
    task_id = s$task_id, scenario = if (is.null(s$scenario)) NA_character_ else s$scenario,
    replication = if (is.null(s$replication)) NA_integer_ else s$replication,
    status = s$status, reused = isTRUE(s$reused),
    result_directory = if (is.null(s$result_directory)) NA_character_ else s$result_directory,
    error = if (is.null(s$error)) "" else s$error, stringsAsFactors = FALSE)))
  .slurm_write_csv(status_table, file.path(out, "parallel_status.csv"))
  combined <- .slurm_aggregate(status, plan, cfg, out, signature, tables = !"--no-tables" %in% args)
  cat("Complete, validated aggregate:", combined, "\n")
  invisible(combined)
}

if (sys.nframe() == 0L) slurm_driver_main()
