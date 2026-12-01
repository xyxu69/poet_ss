# Independent simulation orchestration. No generating truth is passed to fit_model
# or fit_tuned. All raw samples, seeds, targets, CV scores and failures are auditable.
.simulation_module_root <- local({
  paths <- lapply(sys.frames(), function(fr) fr$ofile)
  paths <- unlist(paths, use.names = FALSE)
  paths <- paths[grepl("simulation[.]R$", paths)]
  if (length(paths)) dirname(dirname(normalizePath(tail(paths, 1L), mustWork = FALSE))) else getwd()
})

.sim_get <- function(cfg, keys, default = NULL) {
  ans <- cfg
  for (k in keys) {
    if (!is.list(ans) || is.null(ans[[k]])) return(default)
    ans <- ans[[k]]
  }
  ans
}

.sim_with_seed <- function(seed, code) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(code)
}

simulation_seed <- function(master_seed, ...) {
  # Deterministic namespace-separated seeds independent of task execution order.
  # Leave ample headroom for deterministic offsets inside nested CV routines.
  modulus <- 1000000006
  h <- as.double(master_seed) %% modulus
  key <- paste(..., collapse = "/")
  for (z in utf8ToInt(key)) h <- (h * 48271 + z + 1) %% modulus
  as.integer(h + 1)
}

.sim_hash <- function(object) {
  path <- tempfile("poet-simulation-hash-")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path, version = 3L, compress = FALSE)
  unname(tools::md5sum(path))
}

.sim_sample_hash <- function(dataset) {
  population <- dataset$truth
  # Hybrid quadrature may be added later without changing the underlying draw.
  population$hybrid <- NULL
  .sim_hash(list(X = dataset$X, truth = population))
}

.sim_source_hashes <- function(cfg) {
  root <- .sim_get(cfg, c("implementation_root"), .simulation_module_root)
  files <- list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE)
  if (!length(files)) return(setNames(character(), character()))
  hashes <- tools::md5sum(sort(files))
  names(hashes) <- basename(names(hashes))
  hashes
}

.sim_safe <- function(x) gsub("[^a-zA-Z0-9_-]", "p", as.character(x))

.sim_write_rds <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temp <- tempfile(".partial-", tmpdir = dirname(path))
  on.exit(if (file.exists(temp)) unlink(temp), add = TRUE)
  saveRDS(object, temp, version = 3L, compress = "gzip")
  if (!file.exists(path)) {
    if (!file.rename(temp, path)) stop("Cannot commit checkpoint: ", path)
  } else {
    # Windows does not atomically rename over an existing destination.
    if (!file.copy(temp, path, overwrite = TRUE)) stop("Cannot update checkpoint: ", path)
    unlink(temp)
  }
  invisible(path)
}

.sim_write_csv <- function(rows, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(rows, path, row.names = FALSE, na = "")
  invisible(path)
}

.sim_rbind <- function(parts) {
  parts <- Filter(function(x) !is.null(x) && nrow(x) > 0L, parts)
  if (!length(parts)) return(data.frame())
  columns <- unique(unlist(lapply(parts, names), use.names = FALSE))
  parts <- lapply(parts, function(x) {
    for (nm in setdiff(columns, names(x))) x[[nm]] <- NA
    x[columns]
  })
  ans <- do.call(rbind, parts)
  rownames(ans) <- NULL
  ans
}

.sim_toeplitz <- function(d, rho) rho^abs(outer(seq_len(d), seq_len(d), "-"))

.sim_ar_inverse <- function(d, rho) {
  if (d < 2L) stop("AR covariance dimension must be at least two")
  a <- rep((1 + rho^2) / (1 - rho^2), d)
  a[c(1L, d)] <- 1 / (1 - rho^2)
  out <- diag(a)
  out[cbind(seq_len(d - 1L), 2:d)] <- -rho / (1 - rho^2)
  out[cbind(2:d, seq_len(d - 1L))] <- -rho / (1 - rho^2)
  out
}

.sim_residual_draw <- function(Z, design, rho) {
  # Exact AR recursion for a Toeplitz covariance; exact bidiagonal Cholesky
  # for the inverse Toeplitz covariance in the precision experiment.
  d <- ncol(Z)
  U <- Z
  if (design == "scatter") {
    for (j in 2:d) U[, j] <- rho * U[, j - 1L] + sqrt(1 - rho^2) * Z[, j]
  } else {
    a <- rep((1 + rho^2) / (1 - rho^2), d)
    a[c(1L, d)] <- 1 / (1 - rho^2)
    b <- -rho / (1 - rho^2)
    rdiag <- numeric(d)
    roff <- numeric(d - 1L)
    rdiag[1L] <- sqrt(a[1L])
    for (j in 2:d) {
      roff[j - 1L] <- b / rdiag[j - 1L]
      rdiag[j] <- sqrt(a[j] - roff[j - 1L]^2)
    }
    U[, 1L] <- Z[, 1L] * rdiag[1L]
    for (j in 2:d) U[, j] <- Z[, j - 1L] * roff[j - 1L] + Z[, j] * rdiag[j]
  }
  U
}

generate_simulation_data <- function(cfg, rep_id = 1L, scenario = "normal",
                                     design = "scatter", namespace = "main",
                                     full_targets = TRUE) {
  n <- as.integer(.sim_get(cfg, c("simulation", "n"), 250L))
  d <- as.integer(.sim_get(cfg, c("simulation", "d"), 500L))
  m <- as.integer(.sim_get(cfg, c("simulation", "m"), 3L))
  master <- .sim_get(cfg, c("simulation", "master_seed"), 20261123L)
  if (n < 8L || d < 3L || m < 1L || m >= min(n - 2L, d)) stop("Invalid simulation dimensions")
  if (m > 3L) stop("The manuscript DGP specifies at most three factor loading variances")
  if (!design %in% c("scatter", "precision")) stop("Unknown design: ", design)
  if (!scenario %in% c("normal", "t4", "t2.2", "mixture")) stop("Unknown scenario: ", scenario)
  seeds <- c(loadings = simulation_seed(master, namespace, design, n, d, m, rep_id, "loadings"),
             gaussian = simulation_seed(master, namespace, design, n, d, m, rep_id, "gaussian"),
             radial = simulation_seed(master, namespace, design, n, d, m, rep_id, scenario, "radial"))
  Braw <- .sim_with_seed(seeds[["loadings"]],
                        sweep(matrix(rnorm(d * m), d, m), 2, c(1, 0.75, 0.5)[seq_len(m)], "*"))
  rho <- if (design == "scatter") 0.9 else 0.4
  if (design == "scatter") {
    Su_raw <- .sim_toeplitz(d, rho)
    Vu_raw <- .sim_ar_inverse(d, rho)
  } else {
    Vu_raw <- .sim_toeplitz(d, rho)
    Su_raw <- .sim_ar_inverse(d, rho)
  }
  c0 <- d / (sum(Braw^2) + sum(diag(Su_raw)))
  B <- sqrt(c0) * Braw
  Su <- c0 * Su_raw
  gaussian <- .sim_with_seed(seeds[["gaussian"]], {
    F <- matrix(rnorm(n * m), n, m)
    U <- sqrt(c0) * .sim_residual_draw(matrix(rnorm(n * d), n, d), design, rho)
    list(F = F, U = U)
  })
  radial <- .sim_with_seed(seeds[["radial"]], {
    if (scenario == "normal") rep(1, n)
    else if (scenario == "t4") sqrt(2 / rchisq(n, df = 4))
    else if (scenario == "t2.2") sqrt(0.2 / rchisq(n, df = 2.2))
    else sqrt(ifelse(runif(n) < 0.8, 1, 10) / 2.8)
  })
  F <- gaussian$F * radial
  U <- gaussian$U * radial
  X <- F %*% t(B) + U
  truth <- list(m = m, n = n, d = d, scale = 1, c = c0, loadings = B,
                residual_model = list(type = if (design == "scatter") "AR_covariance" else "AR_precision",
                                      rho = rho, scale = c0),
                compact = !full_targets)
  if (full_targets) {
    S0 <- tcrossprod(B) + Su
    Vu <- Vu_raw / c0
    VB <- Vu %*% B
    V0 <- Vu - VB %*% solve(diag(m) + crossprod(B, VB), t(VB))
    eig <- eigen((S0 + t(S0)) / 2, symmetric = TRUE)
    truth$shape <- S0
    truth$precision <- (V0 + t(V0)) / 2
    truth$residual <- Su
    truth$residual_precision <- Vu
    truth$values <- eig$values
    truth$vectors <- eig$vectors[, seq_len(m), drop = FALSE]
    truth$compact <- FALSE
    if (abs(sum(diag(S0)) - d) > 1e-9 * d || min(eig$values) <= 0)
      stop("Generated truth is not positive definite with trace d")
  }
  out <- list(schema_version = "independent-dgp-1.0", X = X, truth = truth,
              metadata = list(namespace = namespace, design = design, scenario = scenario,
                              replication = as.integer(rep_id), n = n, d = d, m = m,
                              master_seed = master, seeds = seeds, radial = radial,
                              shared_random_numbers_across_scenarios = TRUE,
                              t_parameterization = "covariance", full_targets = full_targets))
  if (isTRUE(.sim_get(cfg, c("simulation", "save_latent"), FALSE))) {
    out$factors <- F
    out$idiosyncratic <- U
  }
  out$metadata$sample_hash <- .sim_sample_hash(out)
  out
}

expand_compact_truth <- function(truth) {
  if (!isTRUE(truth$compact)) return(truth)
  d <- truth$d
  rho <- truth$residual_model$rho
  c0 <- truth$c
  is_cov <- truth$residual_model$type == "AR_covariance"
  Su <- c0 * if (is_cov) .sim_toeplitz(d, rho) else .sim_ar_inverse(d, rho)
  Vu <- (if (is_cov) .sim_ar_inverse(d, rho) else .sim_toeplitz(d, rho)) / c0
  B <- truth$loadings
  S <- tcrossprod(B) + Su
  A <- Vu %*% B
  V <- Vu - A %*% solve(diag(truth$m) + crossprod(B, A), t(A))
  e <- eigen((S + t(S)) / 2, symmetric = TRUE)
  truth$shape <- S
  truth$precision <- (V + t(V)) / 2
  truth$residual <- Su
  truth$residual_precision <- Vu
  truth$values <- e$values
  truth$vectors <- e$vectors[, seq_len(truth$m), drop = FALSE]
  truth$compact <- FALSE
  truth
}

population_hybrid_targets <- function(truth, rel_tol = 1e-8, subdivisions = 1500L) {
  truth <- expand_compact_truth(truth)
  lambdas <- as.numeric(truth$values)
  d <- truth$d
  m <- truth$m
  if (length(lambdas) != d || any(!is.finite(lambdas)) || any(lambdas <= 0))
    stop("Full positive population spectrum is required for hybrid integration")
  integrand <- function(u, kind, index = 1L) {
    out <- numeric(length(u))
    ii <- which(is.finite(u) & u >= 0 & u < 1)
    if (!length(ii)) return(out)
    v <- u[ii]
    tt <- v / (d * (1 - v))
    a <- 1 + 2 * outer(tt, lambdas)
    log_base <- -0.5 * rowSums(log(a)) - log(d) - 2 * log1p(-v)
    if (kind == "c") multiplier <- rep(d, length(ii))
    else if (kind == "theta") multiplier <- d * lambdas[index] / a[, index]
    else multiplier <- d * rowSums(sweep(1 / a, 2, lambdas, "*"))
    out[ii] <- exp(log_base) * multiplier
    out
  }
  integrate_checked <- function(kind, index = 1L) {
    z <- stats::integrate(function(u) integrand(u, kind, index), 0, 1,
                          rel.tol = rel_tol, abs.tol = rel_tol * 0.01,
                          subdivisions = as.integer(subdivisions), stop.on.error = FALSE)
    if (z$message != "OK" || !is.finite(z$value) || z$value <= 0)
      stop("Population hybrid integration failed: ", z$message)
    z
  }
  c_int <- integrate_checked("c")
  top <- lapply(seq_len(m), function(j) integrate_checked("theta", j))
  theta <- vapply(top, function(x) x$value, numeric(1))
  trace_int <- integrate_checked("trace")
  trace_error <- abs(trace_int$value - d)
  if (trace_error > max(100 * rel_tol * d, 10 * trace_int$abs.error))
    stop("Population sign trace identity failed numerical audit")
  G <- truth$vectors[, seq_len(m), drop = FALSE]
  H <- tcrossprod(sweep(G, 2, sqrt(theta), "*")) + c_int$value * truth$residual
  H <- (H + t(H)) / 2
  HP <- chol2inv(chol(H))
  list(c_d = c_int$value, sign_values = theta, shape = H, precision = HP,
       audit = list(method = "Laplace-transform integration on u=t*d/(1+t*d)",
                    relative_tolerance = rel_tol, c_d_absolute_error = c_int$abs.error,
                    sign_eigenvalue_absolute_errors = vapply(top, function(x) x$abs.error, numeric(1)),
                    integrated_trace = trace_int$value, trace_absolute_error = trace_error,
                    trace_integrator_error = trace_int$abs.error,
                    positive_definite = TRUE))
}

.sim_data <- function(cfg, out_dir, rep_id, scenario, design, namespace,
                      full_targets = TRUE, hybrid = FALSE) {
  sim <- .sim_get(cfg, c("simulation"), list())
  # RNGkind changes rnorm/rchisq streams even for identical integer seeds.
  # This is a cache schema change only; the data-generation formula is unchanged.
  generator_signature <- list(schema = "independent-dgp-cache-1.1-rng",
                               rng_kind = RNGkind(),
                              generator_hash = .sim_hash(list(body(generate_simulation_data), body(.sim_residual_draw),
                                                             body(.sim_toeplitz), body(.sim_ar_inverse))),
                              simulation = sim[c("n", "d", "m", "master_seed", "save_latent")],
                              namespace = namespace, design = design, scenario = scenario,
                              replication = rep_id, full_targets = full_targets)
  fp <- .sim_hash(generator_signature)
  path <- file.path(out_dir, "data", namespace, design,
                    sprintf("n%d_d%d", .sim_get(cfg, c("simulation", "n"), 250),
                            .sim_get(cfg, c("simulation", "d"), 500)),
                    sprintf("rep%04d_%s_%s.rds", rep_id, .sim_safe(scenario), substr(fp, 1, 12)))
  needs_write <- !file.exists(path)
  if (file.exists(path)) {
    out <- readRDS(path)
    if (!identical(out$metadata$data_fingerprint, fp)) stop("Raw data cache fingerprint mismatch: ", path)
    if (!identical(out$metadata$sample_hash, .sim_sample_hash(out)))
      stop("Raw sample or population truth failed its integrity hash: ", path)
  } else {
    out <- generate_simulation_data(cfg, rep_id, scenario, design, namespace, full_targets)
    out$metadata$data_fingerprint <- fp
    out$metadata$generator_signature <- generator_signature
  }
  target_tol <- .sim_get(cfg, c("simulation", "population_integration_tol"), 1e-8)
  if (hybrid && (is.null(out$truth$hybrid) ||
                 !identical(out$truth$hybrid$audit$relative_tolerance, target_tol))) {
    out$truth$hybrid <- population_hybrid_targets(out$truth,
            rel_tol = target_tol)
    needs_write <- TRUE
  }
  # This hashes the actual observations, rather than only their generation recipe.
  # Every method receives the same dataset object and records this content identity.
  matrix_hash <- digest::digest(out$X, algo = "sha256")
  if (!is.null(out$metadata$input_matrix_sha256) &&
      !identical(out$metadata$input_matrix_sha256, matrix_hash))
    stop("Raw observation content hash mismatch: ", path)
  if (is.null(out$metadata$input_matrix_sha256)) needs_write <- TRUE
  out$metadata$input_matrix_sha256 <- matrix_hash
  if (needs_write && isTRUE(.sim_get(cfg, c("simulation", "save_data"), TRUE))) .sim_write_rds(out, path)
  out$metadata$data_file <- if (isTRUE(.sim_get(cfg, c("simulation", "save_data"), TRUE))) normalizePath(path, mustWork = FALSE) else NA_character_
  out
}

.sim_metadata_columns <- function(rows, experiment, task, scenario, method, dataset,
                                   C = NA_real_, parameter_setting = "data_driven") {
  if (is.null(rows) || nrow(rows) == 0L) return(data.frame())
  z <- dataset$metadata
  nrows <- nrow(rows)
  meta <- data.frame(experiment = rep(experiment, nrows), task = task,
                     scenario = scenario, method = method, replication = z$replication,
                     n = z$n, d = z$d, m = z$m,
                     selected_C = if (length(C) == 1L && is.numeric(C)) C else NA_real_,
                     parameter_setting = parameter_setting,
                     data_fingerprint = z$data_fingerprint,
                     sample_hash = z$sample_hash,
                     input_matrix_sha256 = z$input_matrix_sha256,
                     stringsAsFactors = FALSE)
  cbind(meta, rows)
}

.sim_cv_frame <- function(cv) {
  if (is.null(cv)) return(data.frame())
  if (is.data.frame(cv)) return(cv)
  if (is.matrix(cv)) return(as.data.frame(cv))
  if (!is.null(cv$shape) && !is.null(cv$scale)) {
    shape <- .sim_cv_frame(cv$shape)
    scale <- .sim_cv_frame(cv$scale)
    if (!nrow(shape) || !nrow(scale)) stop("Separate covariance CV records are incomplete")
    shape$selection_stage <- "shape"
    scale$selection_stage <- "scale"
    shape$validation_loss <- cv$shape$loss
    scale$validation_loss <- cv$scale$loss
    # C has no role in the scalar score. Keep both original score tables rather
    # than forcing the independent selections into a fictitious joint grid.
    scale$C <- NA_real_
    return(.sim_rbind(list(shape, scale)))
  }
  for (nm in c("details", "fold_scores", "results", "table", "history", "scores"))
    if (is.data.frame(cv[[nm]])) return(cv[[nm]])
  data.frame()
}

.sim_fit <- function(dataset, method, task, cfg, out_dir, fingerprint,
                      experiment, fixed_C = NULL, time_order = FALSE,
                      fitted_checkpoint = NULL) {
  z <- dataset$metadata
  input_hash <- digest::digest(dataset$X, algo = "sha256")
  if (!identical(input_hash, z$input_matrix_sha256)) stop("A method received altered observations")
  parameter_setting <- if (is.null(fixed_C)) "data_driven" else sprintf("C=%.12g", fixed_C)
  key <- paste(experiment, task, method, z$scenario, z$replication, parameter_setting,
               z$data_fingerprint, fingerprint, sep = "|")
  cache_id <- substr(.sim_hash(key), 1, 16)
  path <- file.path(out_dir, "checkpoints", experiment,
                    sprintf("n%d_d%d", z$n, z$d),
                    sprintf("%s_%s_rep%04d_%s_%s.rds", task, method, z$replication,
                            .sim_safe(z$scenario), cache_id))
  if (file.exists(path)) {
    checkpoint <- readRDS(path)
    if (!identical(checkpoint$key, key)) stop("Result checkpoint key mismatch: ", path)
    if (identical(checkpoint$status, "complete")) {
      if (!identical(checkpoint$input_matrix_sha256, input_hash) ||
          !identical(checkpoint$sample_hash, z$sample_hash))
        stop("Completed fit belongs to different observations or population targets")
      return(checkpoint)
    }
    if (!isTRUE(.sim_get(cfg, c("simulation", "retry_failed"), FALSE)))
      stop("An earlier fit failed; inspect checkpoint and set retry_failed=TRUE to retry: ", path,
           "\n", checkpoint$error)
  }
  # Supplement S2 changes only the evaluation target of the main SS precision
  # estimator. Reuse the exact fitting task and fold seed; do not retune by target.
  fitting_task <- if (task == "hybrid_precision") "precision" else task
  fitting_experiment <- if (task == "hybrid_precision") "precision" else experiment
  seed <- simulation_seed(.sim_get(cfg, c("simulation", "master_seed"), 20261123L),
                          "fit", fitting_experiment, fitting_task, z$n, z$d, z$replication, z$scenario)
  start <- proc.time()[["elapsed"]]
  message(sprintf("[%s] %s / %s / %s / rep %d", experiment, z$scenario, method, parameter_setting, z$replication))
  checkpoint <- tryCatch({
    args <- list(X = dataset$X, method = method, task = fitting_task, m = z$m,
                 cfg = cfg, seed = seed, time_order = time_order)
    if (is.null(fixed_C) && experiment == "covariance" && fitting_task == "covariance" &&
        .separate_covariance_enabled(cfg, method))
      args$shape_seed <- simulation_seed(.sim_get(cfg, c("simulation", "master_seed"), 20261123L),
        "fit", "scatter", "scatter", z$n, z$d, z$replication, z$scenario)
    if (!is.null(fitted_checkpoint)) {
      if (task != "hybrid_precision" || method != "SS" || !is.null(fixed_C) ||
          !identical(fitted_checkpoint$status, "complete") ||
          !identical(fitted_checkpoint$input_matrix_sha256, input_hash) ||
          !identical(fitted_checkpoint$sample_hash, z$sample_hash) ||
          !identical(fitted_checkpoint$seed, seed) || is.null(fitted_checkpoint$fit))
        stop("S2 reuse requires the matching completed main SS precision fit")
      fit <- fitted_checkpoint$fit
    } else if (is.null(fixed_C)) fit <- do.call(fit_tuned, args)
    else {
      args$C <- fixed_C
      args$time_order <- NULL
      args$cfg$.time_order <- time_order
      if (method == "TME" && experiment == "fixed") args$pilot_C <- fixed_C
      if (experiment == "fixed" && fitting_task == "covariance") {
        # The fixed-threshold appendix reports matrix losses only. These losses
        # do not invert the estimate, and remain defined for an indefinite
        # estimate; retain that estimate and its PD diagnostics without repair.
        # Data-driven main fits continue to enforce their usual PD contract.
        args$need_precision <- FALSE
        args$require_pd <- FALSE
      }
      fit <- do.call(fit_model, args)
    }
    if (!identical(digest::digest(dataset$X, algo = "sha256"), input_hash))
      stop("Estimator modified the shared observations")
    selected <- if (is.null(fixed_C)) fit$C else fixed_C
    rows <- evaluate_simulation_fit(fit, dataset$truth, task)
    rows <- .sim_metadata_columns(rows, experiment, task, z$scenario, method, dataset,
                                   selected, parameter_setting)
    diagnostic_rows <- if (task == "covariance") shape_scale_diagnostics(fit, dataset$truth) else data.frame()
    list(status = "complete", key = key, config_fingerprint = fingerprint,
         checkpoint_file = path,
         seed = seed, data_file = z$data_file, data_fingerprint = z$data_fingerprint,
         sample_hash = z$sample_hash, input_matrix_sha256 = input_hash,
         reused_fit_key = if (is.null(fitted_checkpoint)) NULL else fitted_checkpoint$key,
         selected_C = selected, metrics = rows,
         evaluation_contract = if (experiment == "fixed" && fitting_task == "covariance")
           "matrix_losses_only_no_estimate_inverse_or_pd_repair" else "default",
         shape_scale_metrics = diagnostic_rows, cv = fit$cv,
         diagnostics = fit$diagnostics,
         elapsed_seconds = proc.time()[["elapsed"]] - start,
         fit = if (isTRUE(.sim_get(cfg, c("simulation", "save_estimates"), FALSE))) fit else NULL)
  }, error = function(e) {
    fail <- list(status = "failed", key = key, config_fingerprint = fingerprint,
                 seed = seed, data_file = z$data_file, data_fingerprint = z$data_fingerprint,
                 error = conditionMessage(e), call = paste(deparse(conditionCall(e)), collapse = " "),
                 elapsed_seconds = proc.time()[["elapsed"]] - start)
    if (inherits(e, "poet_cv_failure")) {
      # Keep the candidate/fold evidence even when a training-only pilot failed
      # independently of C. Persist data fields only, never a condition's call
      # or evaluation environment, and preserve the ordinary failure policy.
      fail$cv_failure_diagnostics <- list(details = e$details, summary = e$summary,
        splits = e$splits, C_grid = e$C_grid, expansions = e$expansions,
        pilot_failures = e$pilot_failures, mu_grid = e$mu_grid,
        blocked_mu = e$blocked_mu, full_pilot_error = e$full_pilot_error,
        full_refit_attempts = e$full_refit_attempts)
    }
    if (inherits(e, "poet_scale_cv_failure"))
      fail$scale_cv_failure_diagnostics <- list(details = e$details, summary = e$summary,
        splits = e$splits, fold_reference = e$fold_reference, grid = e$grid,
        loss = e$loss, protocol = e$protocol, seed = e$seed)
    .sim_write_rds(fail, path)
    stop("Simulation fit failed and was recorded at ", path, "\n", conditionMessage(e), call. = FALSE)
  })
  .sim_write_rds(checkpoint, path)
  checkpoint
}

.sim_factor_rep <- function(dataset, cfg, out_dir, fingerprint) {
  z <- dataset$metadata
  path <- file.path(out_dir, "checkpoints", "factors", sprintf("n%d_d%d", z$n, z$d),
                    sprintf("rep%04d_%s_%s.rds", z$replication, .sim_safe(z$scenario),
                            substr(.sim_hash(list(z$data_fingerprint, fingerprint)), 1, 16)))
  if (file.exists(path)) {
    result <- readRDS(path)
    if (identical(result$status, "complete") && identical(result$config_fingerprint, fingerprint)) return(result)
    if (!isTRUE(.sim_get(cfg, c("simulation", "retry_failed"), FALSE)))
      stop("Incomplete factor checkpoint: ", path)
  }
  result <- tryCatch({
    center <- spatial_median(dataset$X)
    signs <- spatial_sign(dataset$X, center)
    S <- crossprod(signs) / nrow(signs)
    # ER, GR and the audit record use the same full spectrum. Reusing it avoids
    # three identical eigensolves while preserving the selector definitions.
    spectrum <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
    maximum <- as.integer(.sim_get(cfg, c("simulation", "factor_max"), 5L))
    rows <- do.call(rbind, lapply(c("ER", "GR"), function(selector) {
      chosen <- factor_number(S, n = nrow(dataset$X), selector = selector,
                              max_factors = maximum, eigenvalues = spectrum)
      data.frame(experiment = "factors", scenario = z$scenario, selector = selector,
                 replication = z$replication, n = z$n, d = z$d, true_m = z$m,
                 max_factors = maximum, estimated_m = as.integer(chosen),
                 correct = as.integer(chosen == z$m), data_fingerprint = z$data_fingerprint,
                 stringsAsFactors = FALSE)
    }))
    list(status = "complete", config_fingerprint = fingerprint, rows = rows,
         center = center, pilot_eigenvalues = spectrum,
         data_file = z$data_file)
  }, error = function(e) {
    fail <- list(status = "failed", config_fingerprint = fingerprint,
                 error = conditionMessage(e), data_file = z$data_file)
    .sim_write_rds(fail, path)
    stop("Factor simulation failed and was recorded at ", path, "\n", conditionMessage(e), call. = FALSE)
  })
  .sim_write_rds(result, path)
  result
}

.sim_det_diagnostic <- function(dataset, cfg, out_dir, fingerprint, methods, C_grid) {
  # This diagnostic alone deliberately computes log(det(.)); fitted models and
  # the real CV routine always use a Cholesky log determinant.
  z <- dataset$metadata
  path <- file.path(out_dir, "checkpoints", "det_diagnostic",
                    sprintf("rep%04d_%s_%s.rds", z$replication, .sim_safe(z$scenario),
                            substr(.sim_hash(list(z$data_fingerprint, fingerprint, methods, C_grid)), 1, 16)))
  if (file.exists(path)) {
    cached <- readRDS(path)
    if (identical(cached$status, "complete")) return(cached$rows)
    if (!isTRUE(.sim_get(cfg, c("simulation", "retry_failed"), FALSE))) stop("Failed determinant checkpoint: ", path)
  }
  rows <- list()
  result <- tryCatch({
    fold_seed <- simulation_seed(.sim_get(cfg, c("simulation", "master_seed"), 20261123L), "det_folds", z$scenario, z$replication)
    folds <- .sim_with_seed(fold_seed, sample(rep(1:2, length.out = nrow(dataset$X))))
    for (fold in 1:2) {
      train <- dataset$X[folds != fold, , drop = FALSE]
      valid <- dataset$X[folds == fold, , drop = FALSE]
      for (method in methods) {
        # One training-only validation center is shared by all C candidates.
        valid_center <- spatial_median(train)
        V <- sweep(valid, 2, valid_center)
        if (method == "RegTME") {
          np <- floor(nrow(valid) / 2)
          V <- valid[2 * seq_len(np) - 1L, , drop = FALSE] - valid[2 * seq_len(np), , drop = FALSE]
        }
        V <- V / sqrt(rowSums(V^2))
        for (C in C_grid) {
          seed <- simulation_seed(fold_seed, fold, "fit")
          fit <- fit_model(train, method = method, task = "precision", m = z$m, cfg = cfg,
                           seed = seed, C = C)
          P <- fit$precision
          stable <- 2 * sum(log(diag(chol((P + t(P)) / 2))))
          direct <- suppressWarnings(log(det(P)))
          q <- rowSums((V %*% P) * V)
          if (any(!is.finite(q)) || any(q <= 0)) stop("Invalid quadratic form in determinant diagnostic")
          common <- mean(log(q))
          rows[[length(rows) + 1L]] <- data.frame(experiment = "det_diagnostic", scenario = z$scenario,
            method = method, replication = z$replication, fold = fold, C = C, n = z$n, d = z$d,
            stable_logdet = stable, direct_logdet = direct,
            stable_score = common - stable / z$d, direct_score = common - direct / z$d,
            direct_finite = is.finite(direct), stringsAsFactors = FALSE)
        }
      }
    }
    list(status = "complete", config_fingerprint = fingerprint, rows = .sim_rbind(rows))
  }, error = function(e) {
    fail <- list(status = "failed", config_fingerprint = fingerprint,
                 error = conditionMessage(e), data_file = z$data_file)
    .sim_write_rds(fail, path)
    stop("Determinant diagnostic failed and was recorded at ", path, "\n", conditionMessage(e), call. = FALSE)
  })
  .sim_write_rds(result, path)
  result$rows
}

.sim_factor_frequencies <- function(rows) {
  if (!nrow(rows)) return(data.frame())
  key <- paste(rows$scenario, rows$d, rows$selector, sep = "|")
  out <- lapply(split(seq_len(nrow(rows)), key), function(ii) {
    x <- rows[ii, , drop = FALSE]
    candidates <- seq_len(max(x$max_factors))
    count <- tabulate(x$estimated_m, nbins = length(candidates))
    data.frame(scenario = x$scenario[1], n = x$n[1], d = x$d[1], selector = x$selector[1],
               true_m = x$true_m[1], estimated_m = candidates, count = count,
               replications = nrow(x), frequency = count / nrow(x), stringsAsFactors = FALSE)
  })
  .sim_rbind(out)
}

run_simulation_suite <- function(cfg, out_dir,
  experiments = c("scatter", "covariance", "precision", "factors", "hybrid", "fixed", "shape_scale", "penalty_sensitivity"),
  rep_ids = NULL, scenarios = c("normal", "t4", "t2.2", "mixture")) {
  allowed <- c("scatter", "covariance", "precision", "factors", "hybrid", "fixed", "shape_scale", "penalty_sensitivity")
  if (any(!experiments %in% allowed)) stop("Unknown experiments: ", paste(setdiff(experiments, allowed), collapse = ", "))
  if (any(!scenarios %in% c("normal", "t4", "t2.2", "mixture"))) stop("Unknown simulation scenario")
  if (anyDuplicated(scenarios)) stop("scenarios must contain unique values")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- normalizePath(out_dir, mustWork = TRUE)
  source_hashes <- .sim_source_hashes(cfg)
  fingerprint <- .sim_hash(list(config = cfg, source_hashes = source_hashes,
                               rng_kind = RNGkind()))
  master <- .sim_get(cfg, c("simulation", "master_seed"), 20261123L)
  reps <- if (is.null(rep_ids)) seq_len(as.integer(.sim_get(cfg, c("simulation", "reps"), 100L))) else as.integer(rep_ids)
  if (!length(reps) || anyNA(reps) || any(reps < 1L) || anyDuplicated(reps)) stop("rep_ids must contain unique positive integers")
  manifest <- list(status = "running", started_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
                   config = cfg, config_fingerprint = fingerprint, source_hashes = source_hashes,
                   experiments = experiments, requested_replications = rep_ids, scenarios = scenarios,
                   rng = RNGkind(), session = utils::sessionInfo(),
                   note = "Truth is evaluated after fitting; no truth or scenario labels enter parameter selection.")
  manifest_path <- file.path(out_dir, paste0("manifest_", substr(fingerprint, 1, 12), ".rds"))
  .sim_write_rds(manifest, manifest_path)
  metric_parts <- list()
  cv_parts <- list()
  selected_parts <- list()
  factor_parts <- list()
  determinant_parts <- list()
  ss_precision_fits <- list()
  add_fit <- function(checkpoint, experiment, task, method, dataset) {
    metric_parts[[length(metric_parts) + 1L]] <<- checkpoint$metrics
    z <- dataset$metadata
    C <- checkpoint$selected_C
    selected_parts[[length(selected_parts) + 1L]] <<- data.frame(experiment = experiment,
      task = task, scenario = z$scenario, method = method, replication = z$replication,
      n = z$n, d = z$d, selected_C = if (is.numeric(C) && length(C) == 1L) C else NA_real_,
      selected_radial_multiplier = if (is.null(checkpoint$cv$selected_radial_mult)) NA_real_ else checkpoint$cv$selected_radial_mult,
      selected_shape_seed = if (is.null(checkpoint$cv$shape_seed)) NA_real_ else checkpoint$cv$shape_seed,
      selected_scale_seed = if (is.null(checkpoint$cv$scale_seed)) NA_real_ else checkpoint$cv$scale_seed,
      selected_mu_multiplier = if (is.null(checkpoint$cv$selected_mu_multiplier)) NA_real_ else checkpoint$cv$selected_mu_multiplier,
      smoothing_multiplier = if (is.null(checkpoint$diagnostics$psd_projection$certificate$smoothing_rule$multiplier)) NA_real_ else checkpoint$diagnostics$psd_projection$certificate$smoothing_rule$multiplier,
      mu_selection_rule = if (is.null(checkpoint$cv$mu_selection)) NA_character_ else checkpoint$cv$mu_selection,
      smoothing_mu = if (is.null(checkpoint$diagnostics$psd_projection$certificate$smoothing_mu)) NA_real_ else checkpoint$diagnostics$psd_projection$certificate$smoothing_mu,
      cv_boundary = if (is.null(checkpoint$cv$boundary)) NA else checkpoint$cv$boundary,
      radial_boundary = if (is.null(checkpoint$cv$radial_boundary)) NA else checkpoint$cv$radial_boundary,
      mu_boundary = if (is.null(checkpoint$cv$mu_boundary)) NA else checkpoint$cv$mu_boundary,
      elapsed_seconds = checkpoint$elapsed_seconds, seed = checkpoint$seed,
      data_fingerprint = z$data_fingerprint,
      sample_hash = z$sample_hash, input_matrix_sha256 = z$input_matrix_sha256,
      stringsAsFactors = FALSE)
    cv <- .sim_cv_frame(checkpoint$cv)
    if (nrow(cv)) {
      cv$experiment <- experiment
      cv$task <- task
      cv$method <- method
      cv$scenario <- z$scenario
      cv$replication <- z$replication
      cv$n <- z$n
      cv$d <- z$d
      cv_parts[[length(cv_parts) + 1L]] <<- cv
    }
  }
  # Save a manifest immediately on any failure; completed method checkpoints
  # remain reusable. A failed fit is never silently removed from the denominator.
  run_error <- NULL
  tryCatch({
    for (experiment in intersect(c("scatter", "covariance", "precision"), experiments)) {
      methods <- if (experiment == "scatter") c("TME", "IPSN", "FLW", "SAMPLE", "RegTME")
                 else if (experiment == "covariance") c("TME", "IPSN", "FLW", "SAMPLE")
                 else c("SS", "TME", "IPSN", "FLW", "SAMPLE", "RegTME")
      methods <- intersect(methods, .sim_get(cfg, c("methods"), methods))
      for (scenario in scenarios) for (rep_id in reps) {
        data <- .sim_data(cfg, out_dir, rep_id, scenario,
                           if (experiment == "precision") "precision" else "scatter", "main")
        for (method in methods) {
          ans <- .sim_fit(data, method, experiment, cfg, out_dir, fingerprint, experiment)
          if (experiment == "precision" && method == "SS") {
            if (is.null(ans$fit)) stop("Save estimates to reuse the main SS precision fit for S2")
            ss_precision_fits[[paste(scenario, rep_id, sep = ":")]] <- ans$checkpoint_file
          }
          add_fit(ans, experiment, experiment, method, data)
        }
      }
    }
    if ("hybrid" %in% experiments) for (scenario in scenarios) for (rep_id in reps) {
      for (design in c("scatter", "precision")) {
        data <- .sim_data(cfg, out_dir, rep_id, scenario, design, "main", hybrid = TRUE)
        task <- if (design == "scatter") "hybrid_scatter" else "hybrid_precision"
        shared_path <- if (design == "precision") ss_precision_fits[[paste(scenario, rep_id, sep = ":")]] else NULL
        shared <- if (is.null(shared_path)) NULL else readRDS(shared_path)
        ans <- .sim_fit(data, "SS", task, cfg, out_dir, fingerprint, "hybrid",
                        fitted_checkpoint = shared)
        add_fit(ans, "hybrid", task, "SS", data)
      }
    }
    if ("fixed" %in% experiments) {
      fixed <- .sim_get(cfg, c("simulation", "fixed_C"), list(TME = 0.8, IPSN = 1, FLW = 1, SAMPLE = 1))
      for (scenario in scenarios) for (rep_id in reps) {
        data <- .sim_data(cfg, out_dir, rep_id, scenario, "scatter", "fixed_independent")
        for (method in intersect(names(fixed), .sim_get(cfg, c("methods"), names(fixed)))) {
          ans <- .sim_fit(data, method, "covariance", cfg, out_dir, fingerprint, "fixed", fixed_C = as.numeric(fixed[[method]]))
          add_fit(ans, "fixed", "covariance", method, data)
        }
      }
    }
    if ("shape_scale" %in% experiments) {
      shape_scenarios <- intersect(scenarios, .sim_get(cfg, c("simulation", "shape_scale_scenarios"), c("normal", "t2.2")))
      for (scenario in shape_scenarios) for (rep_id in reps) {
        data <- .sim_data(cfg, out_dir, rep_id, scenario, "scatter", "main")
        for (method in intersect(c("TME", "IPSN"), .sim_get(cfg, c("methods"), c("TME", "IPSN")))) {
          ans <- .sim_fit(data, method, "covariance", cfg, out_dir, fingerprint, "covariance")
          rows <- .sim_metadata_columns(ans$shape_scale_metrics, "shape_scale", "covariance", scenario, method, data, ans$selected_C)
          metric_parts[[length(metric_parts) + 1L]] <- rows
        }
      }
    }
    if ("penalty_sensitivity" %in% experiments) {
      sensitivity_reps <- reps[reps <= as.integer(.sim_get(cfg, c("simulation", "penalty_reps"), 12L))]
      C_grid <- as.numeric(.sim_get(cfg, c("simulation", "penalty_C"), c(0.0625, 0.125, 0.25, 0.5, 1, 2, 4)))
      if (!length(C_grid) || any(!is.finite(C_grid)) || any(C_grid <= 0)) stop("Invalid penalty sensitivity grid")
      methods <- intersect(c("SS", "TME", "IPSN", "FLW", "SAMPLE", "RegTME"), .sim_get(cfg, c("methods"), c("SS", "TME", "IPSN", "FLW", "SAMPLE", "RegTME")))
      for (scenario in scenarios) for (rep_id in sensitivity_reps) {
        data <- .sim_data(cfg, out_dir, rep_id, scenario, "precision", "penalty_independent")
        for (method in methods) for (C in C_grid) {
          ans <- .sim_fit(data, method, "precision", cfg, out_dir, fingerprint, "penalty_sensitivity", fixed_C = C)
          add_fit(ans, "penalty_sensitivity", "precision", method, data)
        }
        if (rep_id <= as.integer(.sim_get(cfg, c("simulation", "det_diagnostic_reps"), 2L))) {
          determinant_parts[[length(determinant_parts) + 1L]] <- .sim_det_diagnostic(data, cfg, out_dir, fingerprint, methods, C_grid)
        }
      }
    }
    if ("factors" %in% experiments) {
      dims <- as.integer(.sim_get(cfg, c("simulation", "factor_dims"), c(200, 300, 400, 500)))
      factor_reps <- if (is.null(rep_ids)) seq_len(as.integer(.sim_get(cfg, c("simulation", "factor_reps"), 1000L))) else reps
      for (d in dims) {
        local_cfg <- cfg
        local_cfg$simulation$d <- d
        for (scenario in scenarios) for (rep_id in factor_reps) {
          if (rep_id == 1L || rep_id %% 25L == 0L) message(sprintf("[factors] %s / d=%d / rep %d", scenario, d, rep_id))
          data <- .sim_data(local_cfg, out_dir, rep_id, scenario, "scatter", "factor_count", full_targets = FALSE)
          factor_parts[[length(factor_parts) + 1L]] <- .sim_factor_rep(data, local_cfg, out_dir, fingerprint)$rows
        }
      }
    }
  }, error = function(e) run_error <<- conditionMessage(e))
  rows <- .sim_rbind(metric_parts)
  summaries <- summarize_simulation_metrics(rows)
  factors <- .sim_rbind(factor_parts)
  cvs <- .sim_rbind(cv_parts)
  selections <- .sim_rbind(selected_parts)
  determinants <- .sim_rbind(determinant_parts)
  # Each invocation has its own result directory. Checkpoints and raw data are
  # shared safely, but a smoke run cannot overwrite a full run's summary tables.
  run_id <- substr(.sim_hash(list(fingerprint, experiments, reps, scenarios)), 1, 16)
  results_dir <- file.path(out_dir, "results", run_id)
  # Revoke any previous completion before mutating result files. If a write or
  # stale-summary removal fails, an old complete manifest must not authorize
  # exporting partially replaced results. Completion is committed only below.
  manifest$status <- if (is.null(run_error)) "running" else "failed"
  manifest$error <- run_error
  manifest$result_directory <- results_dir
  manifest$metric_rows <- nrow(rows)
  manifest$factor_rows <- nrow(factors)
  manifest$selected_parameter_rows <- nrow(selections)
  manifest$determinant_rows <- nrow(determinants)
  .sim_write_rds(manifest, file.path(results_dir, "manifest.rds"))
  .sim_write_csv(rows, file.path(results_dir, "metrics_long.csv"))
  # A failed invocation retains raw rows for inspection, never a final mean
  # table with fewer replications than requested.
  summary_paths <- file.path(results_dir, c("metrics_summary.csv", "factor_frequencies.csv"))
  if (is.null(run_error)) {
    .sim_write_csv(summaries, summary_paths[1L])
    .sim_write_csv(.sim_factor_frequencies(factors), summary_paths[2L])
  } else {
    # A failed factor invocation must not publish frequencies computed from its
    # completed subset. Remove only these two exact summary files if stale;
    # raw rows, checkpoints and the failed manifest remain available.
    for (summary_path in summary_paths) {
      if (file.exists(summary_path) && !file.remove(summary_path))
        stop("Cannot remove a stale summary from failed results: ", summary_path)
    }
  }
  .sim_write_csv(cvs, file.path(results_dir, "cv_fold_scores.csv"))
  .sim_write_csv(selections, file.path(results_dir, "selected_parameters.csv"))
  .sim_write_csv(factors, file.path(results_dir, "factor_selections.csv"))
  .sim_write_csv(determinants, file.path(results_dir, "determinant_diagnostics.csv"))
  manifest$status <- if (is.null(run_error)) "complete" else "failed"
  manifest$error <- run_error
  manifest$finished_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  manifest$result_directory <- results_dir
  manifest$metric_rows <- nrow(rows)
  manifest$factor_rows <- nrow(factors)
  manifest$selected_parameter_rows <- nrow(selections)
  manifest$determinant_rows <- nrow(determinants)
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    public_manifest <- manifest
    public_manifest$session <- capture.output(manifest$session)
    jsonlite::write_json(public_manifest, file.path(results_dir, "manifest.json"), pretty = TRUE,
                         auto_unbox = TRUE, null = "null", na = "null")
  }
  .sim_write_rds(manifest, manifest_path)
  # Authoritative completion is the final result-file commit, after JSON too.
  .sim_write_rds(manifest, file.path(results_dir, "manifest.rds"))
  if (!is.null(run_error)) {
    # Carry the exact output location as structured metadata. The Slurm driver
    # may expose completed raw rows, while retaining a failed task status.
    failure <- structure(list(
      message = paste0("Simulation suite failed. Completed results and failure records were retained.\n",
                       run_error, "\nResults: ", results_dir),
      call = NULL, result_directory = results_dir, manifest_path = manifest_path,
      config_fingerprint = fingerprint),
      class = c("poet_simulation_failure", "error", "condition"))
    stop(failure)
  }
  invisible(list(status = "complete", result_directory = results_dir, manifest = manifest_path,
                 metrics = rows, summary = summaries, factors = factors,
                 selected_parameters = selections, determinant_diagnostics = determinants))
}
