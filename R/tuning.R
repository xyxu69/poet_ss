cv_splits <- function(n, folds = 5L, repeats = 2L, seed = 1L,
                       time_order = FALSE, gap = 5L) {
  folds <- min(as.integer(folds), n-2L)
  if (folds < 2L) stop("At least two validation folds are required")
  if (time_order) {
    # Five forward validation blocks. Repeating identical temporal folds would
    # add no information, so temporal CV has one deterministic partition.
    breaks <- floor(seq(0, n, length.out = folds+2L))
    ans <- lapply(seq_len(folds), function(f) {
      last_train <- breaks[f+1L] - as.integer(gap)
      if (last_train < 4L) stop("Insufficient past data for forward CV and gap")
      list(train = seq_len(last_train),
           validation = seq.int(breaks[f+1L]+1L, breaks[f+2L]), repeat_id = 1L, fold = f)
    })
  } else {
    ans <- .ipsn_with_seed(seed, {
      unlist(lapply(seq_len(as.integer(repeats)), function(r) {
        ids <- sample(rep(seq_len(folds), length.out = n))
        lapply(seq_len(folds), function(f)
          list(train = which(ids != f), validation = which(ids == f), repeat_id = r, fold = f))
      }), recursive = FALSE)
    })
  }
  ans
}

.cv_local_refinement_enabled <- function(cfg, task, internal_pilot) {
  # Old explicit configs remain valid. Default configs enable this only for
  # outer scatter/covariance; TME's nested pilot and other tasks are unchanged.
  points <- cfg$cv$local_refine_points
  if (is.null(points)) points <- 0L
  if (length(points) != 1L || !is.finite(points) || !points %in% c(0, 2))
    stop("cv$local_refine_points must be 0 or 2")
  points == 2L && !internal_pilot && task %in% c("scatter", "covariance")
}

.cv_local_midpoints <- function(grid, best_C) {
  grid <- sort(unique(as.numeric(grid)))
  index <- match(best_C, grid)
  if (is.na(index)) stop("Selected coarse C is absent from the evaluated grid")
  neighbors <- c(if (index > 1L) grid[index-1L],
                 if (index < length(grid)) grid[index+1L])
  # Refine once between already evaluated neighbors, after boundary expansion.
  setdiff(exp((log(best_C) + log(neighbors))/2), grid)
}

.prepare_validation <- function(X_validation, center, task) {
  d <- ncol(X_validation)
  if (task == "portfolio") return(list(data = X_validation, d = d))
  if (task %in% c("hybrid_scatter", "hybrid_precision"))
    return(list(data = spatial_sign(X_validation, center), d = d))
  D <- sweep(X_validation, 2, center)
  if (task %in% c("scatter", "precision")) {
    rr <- sqrt(rowSums(D^2))
    if (any(rr <= 0)) stop("Zero validation radius")
    D <- D/rr
  }
  list(data = D, d = d)
}

.validation_precision_parts <- function(fit, prepared) {
  # If covariance = t(U) %*% U, D covariance^{-1} D' is the squared
  # length of forwardsolve(t(U), D'). No dense full inverse is needed.
  U <- if (is.null(fit$precision)) fit$covariance_chol else NULL
  if (!is.null(U)) {
    whitened <- forwardsolve(t(U), t(prepared$data))
    return(list(logdet_precision = -2*sum(log(diag(U))),
                q = colSums(whitened^2)))
  }
  # Existing saved fits and callers with an explicitly supplied precision
  # matrix retain their original interpretation, even if other fit fields
  # have been modified independently by the caller.
  list(logdet_precision = spd_logdet(fit$precision),
       q = quadratic_rows(prepared$data, fit$precision))
}

validation_score <- function(fit, X_validation, task, .prepared = NULL) {
  prepared <- if (is.null(.prepared))
    .prepare_validation(X_validation, fit$center, task) else .prepared
  d <- prepared$d
  if (task == "portfolio") {
    U <- if (is.null(fit$precision)) fit$covariance_chol else NULL
    w <- if (is.null(U)) gmv_weights(fit$precision) else {
      inverse_ones <- backsolve(U, forwardsolve(t(U), rep(1, d)))
      denominator <- sum(inverse_ones)
      if (any(!is.finite(inverse_ones)) || !is.finite(denominator) || denominator <= 0)
        stop("Invalid GMV denominator")
      inverse_ones/denominator
    }
    return(stats::var(as.vector(prepared$data %*% w)))
  }
  if (task == "hybrid_scatter") {
    A <- fit$shape
    return((sum(A^2) - 2*mean(quadratic_rows(prepared$data, A)))/d)
  }
  if (!task %in% c("scatter", "precision", "covariance", "hybrid_precision"))
    stop("Unknown validation task: ", task)
  parts <- .validation_precision_parts(fit, prepared)
  if (task %in% c("scatter", "precision")) {
    if (any(parts$q <= 0)) stop("Nonpositive angular quadratic form")
    mean(log(parts$q)) - parts$logdet_precision/d
  } else {
    # Gaussian quasi-risk: E score needs finite second moments, not normality.
    # Its variance can still be infinite in the heaviest-tailed scenarios.
    (-parts$logdet_precision + mean(parts$q))/d
  }
}

.change_radial_scale <- function(fit, pilot, a, cfg) {
  if (fit$task != "covariance" || pilot$method %in% c("SAMPLE", "FLW")) return(fit)
  sc <- radial_scale(pilot$radial_values, a, cfg)
  old <- fit$diagnostics$scale
  ratio <- sc$scale/old
  fit$covariance <- fit$covariance*ratio
  fit$residual <- fit$residual*ratio
  if (!is.null(fit$precision)) fit$precision <- fit$precision/ratio
  if (!is.null(fit$residual_precision))
    fit$residual_precision <- fit$residual_precision/ratio
  if (!is.null(fit$covariance_chol))
    fit$covariance_chol <- fit$covariance_chol*sqrt(ratio)
  if (!is.null(fit$diagnostics$precision_logdet))
    fit$diagnostics$precision_logdet <- fit$diagnostics$precision_logdet -
      nrow(fit$covariance)*log(ratio)
  fit$radial_mult <- a
  fit$diagnostics$scale <- sc$scale
  fit$diagnostics$scale_info <- sc
  fit
}

tune_flw_from_data <- function(X, task, m, cfg, seed,
                               time_order = FALSE, internal_pilot = FALSE) {
  # Joint held-out selection of statistical threshold C and smoothing level.
  # Only a training fold enters its robust moments, factor space or PSD fit.
  X <- assert_matrix(X)
  local_enabled <- .cv_local_refinement_enabled(cfg, task, internal_pilot)
  local_started <- FALSE
  cfg$.time_order <- time_order
  splits <- cv_splits(nrow(X), cfg$cv$folds, cfg$cv$repeats, seed,
                     time_order, cfg$cv$portfolio_gap)
  mu_grid <- cfg$flw$mu_multipliers
  if (is.null(mu_grid)) mu_grid <- c(.5, 2, 8)
  mu_grid <- sort(unique(as.numeric(mu_grid)))
  grid <- sort(unique(as.numeric(cfg$cv$C_grid)))
  if (!length(grid) || any(!is.finite(grid) | grid <= 0))
    stop("C_grid must contain positive finite values")
  if (!length(mu_grid) || any(!is.finite(mu_grid) | mu_grid <= 0))
    stop("FLW mu_multipliers must contain positive finite values")
  mu_configs <- lapply(mu_grid, function(mu) {
    z <- cfg
    z$.flw_mu_multiplier <- mu
    z$.flw_psd_initial <- NULL
    z
  })
  warm_start <- if (is.null(cfg$flw$warm_start)) TRUE else isTRUE(cfg$flw$warm_start)
  # Keep the multiplier loop inside each fold so the identical training raw
  # pilot can be reused immediately, even with a small bounded cache. Solving
  # from larger to smaller mu is numerical continuation only: each candidate
  # must independently satisfy its own smoothed-objective accuracy certificate.
  pilots <- lapply(seq_along(splits), function(i) {
    tr <- splits[[i]]$train
    result <- vector("list", length(mu_grid))
    initial <- NULL
    for (j in rev(seq_along(mu_grid))) {
      z <- mu_configs[[j]]
      if (warm_start) z$.flw_psd_initial <- initial
      pp <- tryCatch(make_pilot(X[tr, , drop = FALSE], "FLW", m, z,
                                seed + i*101L, task), error = function(e) e)
      result[[j]] <- pp
      if (warm_start && !inherits(pp, "error")) {
        ridge <- pp$diagnostics$numerical_ridge
        if (is.matrix(pp$residual) && length(ridge) == 1L && is.finite(ridge) &&
            all(is.finite(pp$residual)))
          initial <- pp$residual - diag(ridge, ncol(X))
      }
    }
    result
  })
  prepared <- lapply(seq_along(splits), function(i) {
    valid <- which(!vapply(pilots[[i]], inherits, FALSE, "error"))
    if (!length(valid)) return(pilots[[i]][[1L]])
    center <- pilots[[i]][[valid[1L]]]$center
    if (!all(vapply(valid, function(j) identical(pilots[[i]][[j]]$center, center), FALSE)))
      stop("FLW training center unexpectedly depends on its smoothing multiplier")
    tryCatch(.prepare_validation(X[splits[[i]]$validation, , drop = FALSE],
                                 center, task), error = function(e) e)
  })
  records <- list()
  evaluated <- numeric()
  expanded <- 0L
  repeat {
    fresh <- setdiff(grid, evaluated)
    for (C in fresh) for (j in seq_along(mu_grid)) for (i in seq_along(splits)) {
      pp <- pilots[[i]][[j]]
      fit <- if (inherits(pp, "error")) pp else
        tryCatch(fit_from_pilot(pp, C, task, mu_configs[[j]], 1,
                               need_precision = FALSE), error = function(e) e)
      if (!inherits(fit, "error") && inherits(prepared[[i]], "error"))
        fit <- prepared[[i]]
      error <- ""
      score <- Inf
      kkt <- NA_real_
      if (inherits(fit, "error")) error <- conditionMessage(fit)
      else {
        got <- tryCatch(validation_score(fit, NULL, task, .prepared = prepared[[i]]),
                        error = function(e) e)
        if (inherits(got, "error")) error <- conditionMessage(got)
        else if (length(got) != 1L || !is.finite(got))
          error <- "Nonfinite FLW validation score"
        else score <- got
        if (!is.null(fit$diagnostics$solver$kkt)) kkt <- fit$diagnostics$solver$kkt
      }
      actual_mu <- if (inherits(pp, "error")) NA_real_ else
        pp$diagnostics$psd_projection$certificate$smoothing_mu
      if (length(actual_mu) != 1L || !is.finite(actual_mu)) actual_mu <- NA_real_
      records[[length(records)+1L]] <- data.frame(C = C, radial_mult = 1,
        mu_multiplier = mu_grid[j], smoothing_mu = actual_mu,
        repeat_id = splits[[i]]$repeat_id,
        fold = splits[[i]]$fold, n_train = length(splits[[i]]$train),
        n_validation = length(splits[[i]]$validation), score = score,
        kkt = kkt, error = error, stringsAsFactors = FALSE)
    }
    evaluated <- union(evaluated, fresh)
    details <- do.call(rbind, records)
    groups <- split(seq_len(nrow(details)),
                    interaction(details$C, details$mu_multiplier, drop = TRUE))
    summary <- do.call(rbind, lapply(groups, function(ids) {
      z <- details[ids, ]
      score <- if (any(!is.finite(z$score))) Inf else
        weighted.mean(z$score, z$n_validation)
      data.frame(C = z$C[1L], radial_mult = 1,
                 mu_multiplier = z$mu_multiplier[1L], score = score,
                 valid_folds = sum(is.finite(z$score)), total_folds = nrow(z))
    }))
    summary <- summary[order(summary$score, summary$C, summary$mu_multiplier), ]
    if (!any(is.finite(summary$score))) {
      # A failed pilot excludes one mu across every C. Stop expansion only if
      # every mu is excluded, rather than rejecting still-valid smoothing levels.
      blocked_mu <- vapply(seq_along(mu_grid), function(j)
        any(vapply(seq_along(splits), function(i)
          inherits(pilots[[i]][[j]], "error") || inherits(prepared[[i]], "error"), FALSE)), FALSE)
      if (all(blocked_mu) || expanded >= cfg$cv$max_expand) {
        errors <- sort(table(details$error[details$error != ""]), decreasing = TRUE)
        msg <- paste0("All FLW joint CV candidates failed: ", paste(names(errors), collapse = "; "),
          if (all(blocked_mu)) "; all smoothing levels have a C-independent training/validation failure" else "")
        stop(structure(list(message = msg, call = NULL, details = details,
          summary = summary, splits = splits, C_grid = grid, mu_grid = mu_grid,
          expansions = expanded, blocked_mu = mu_grid[blocked_mu],
          pilot_failures = which(vapply(pilots, function(z)
            any(vapply(z, inherits, FALSE, "error")), FALSE))),
          class = c("poet_cv_failure", "error", "condition")))
      }
      grid <- sort(unique(c(grid, max(grid)*c(2,4))))
      expanded <- expanded+1L
      next
    }
    best <- summary[1L, ]
    if (local_started) break
    at_low <- best$C == min(grid)
    at_high <- best$C == max(grid)
    if ((!at_low && !at_high) || expanded >= cfg$cv$max_expand) {
      if (!local_enabled) break
      coarse_summary <- summary
      coarse_details <- details
      coarse_C_grid <- grid
      added_C <- .cv_local_midpoints(grid, best$C)
      local_started <- TRUE
      local_start_elapsed <- proc.time()[["elapsed"]]
      if (!length(added_C)) break
      grid <- sort(unique(c(grid, added_C)))
      next
    }
    grid <- sort(unique(c(grid,
      if (at_low) min(grid)*c(.25,.5) else max(grid)*c(2,4))))
    expanded <- expanded+1L
  }
  if (local_enabled)
    local_elapsed <- proc.time()[["elapsed"]] - local_start_elapsed
  # A full-training pilot is independent of C, but depends on mu. Compute it
  # lazily and only once per multiplier while following the joint CV ranking.
  final_pilots <- vector("list", length(mu_grid))
  final_evaluated <- rep(FALSE, length(mu_grid))
  attempts <- list()
  fit <- NULL
  for (rank in which(is.finite(summary$score))) {
    candidate_row <- summary[rank, ]
    j <- match(candidate_row$mu_multiplier, mu_grid)
    if (!final_evaluated[j]) {
      final_pilots[[j]] <- tryCatch(make_pilot(X, "FLW", m, mu_configs[[j]],
                                             seed+900001L, task), error = function(e) e)
      final_evaluated[j] <- TRUE
    }
    pp <- final_pilots[[j]]
    candidate <- if (inherits(pp, "error")) pp else
      tryCatch(fit_from_pilot(pp, candidate_row$C, task, mu_configs[[j]], 1),
               error = function(e) e)
    ok <- !inherits(candidate, "error")
    attempts[[length(attempts)+1L]] <- data.frame(C = candidate_row$C,
      radial_mult = 1, mu_multiplier = candidate_row$mu_multiplier,
      cv_rank = rank, success = ok,
      error = if (ok) "" else conditionMessage(candidate), stringsAsFactors = FALSE)
    if (ok) { fit <- candidate; best <- candidate_row; break }
  }
  if (is.null(fit)) {
    stop(structure(list(message = "No joint-CV-ranked FLW candidate has a feasible full-data refit",
      call = NULL, details = details, summary = summary, splits = splits,
      C_grid = grid, mu_grid = mu_grid, expansions = expanded,
      full_refit_attempts = do.call(rbind, attempts)),
      class = c("poet_cv_failure", "error", "condition")))
  }
  fit$cv <- list(details = details, summary = summary, splits = splits,
    loss = switch(task, scatter = "angular shape likelihood",
      precision = "angular shape likelihood", covariance = "Gaussian quasi-likelihood",
      portfolio = "forward held-out GMV variance"),
    C_grid = grid, mu_grid = mu_grid, mu_selection = "joint_cv", expansions = expanded,
    full_refit_attempts = do.call(rbind, attempts),
    boundary = best$C %in% range(grid), radial_boundary = FALSE,
    mu_boundary = length(mu_grid)>1L && best$mu_multiplier %in% range(mu_grid),
    selected_C = best$C, selected_radial_mult = 1,
    selected_mu_multiplier = best$mu_multiplier,
    warm_start = warm_start,
    selection_rule = paste("C and the Zhao smoothing multiplier are selected jointly",
      "by training-only cross-validation over the recorded grids; this extends",
      "Zhao et al.'s explicit fixed multiplier 2, retaining the paper's rate scaling."))
  if (local_enabled) {
    fit$cv$coarse_summary <- coarse_summary
    fit$cv$coarse_details <- coarse_details
    fit$cv$coarse_C_grid <- coarse_C_grid
    fit$cv$local_refinement <- list(
      rule = "one round of geometric neighbor midpoints after coarse-grid boundary expansion",
      coarse_best_C = coarse_summary$C[1L],
      coarse_best_radial_mult = coarse_summary$radial_mult[1L],
      coarse_best_score = coarse_summary$score[1L],
      coarse_C_candidates = length(coarse_C_grid), total_C_candidates = length(grid),
      coarse_validation_scores = nrow(coarse_details), total_validation_scores = nrow(details),
      added_C = added_C,
      additional_C_candidates = length(added_C),
      additional_fold_candidate_evaluations = length(added_C)*length(splits)*length(mu_grid),
      additional_validation_scores = nrow(details)-nrow(coarse_details),
      scoring_seconds = local_elapsed, rounds = as.integer(length(added_C)>0L))
  }
  fit$diagnostics$psd_projection$certificate$mu_selection <-
    "selected jointly with C by training-only CV"
  fit$diagnostics$cv_boundary <- fit$cv$boundary
  fit$diagnostics$cv_radial_boundary <- FALSE
  fit$diagnostics$cv_mu_boundary <- fit$cv$mu_boundary
  fit$diagnostics$cv_mu_multiplier <- best$mu_multiplier
  fit$diagnostics$cv_score <- best$score
  fit$diagnostics$internal_pilot <- internal_pilot
  fit
}

tune_from_data <- function(X, method, task, m, cfg, seed,
                           time_order = FALSE, internal_pilot = FALSE,
                           retain_radial = FALSE) {
  X <- assert_matrix(X)
  if (retain_radial && (task != "scatter" || !method %in% c("TME", "IPSN") || time_order))
    stop("Radial reuse is only available for iid TME/IPSN scatter CV")
  local_enabled <- .cv_local_refinement_enabled(cfg, task, internal_pilot)
  local_started <- FALSE
  if (startsWith(task, "hybrid") && method != "SS") stop("Hybrid target belongs to SS only")
  flw_algorithm <- cfg$flw$psd_algorithm
  if (is.null(flw_algorithm)) flw_algorithm <- "zhao_apg"
  if (method == "FLW" && identical(flw_algorithm, "zhao_apg") &&
      identical(flw_mu_selection_mode(cfg), "joint_cv") &&
      is.null(cfg$.flw_mu_multiplier))
    return(tune_flw_from_data(X, task, m, cfg, seed, time_order, internal_pilot))
  flw_paper <- method == "FLW" && identical(flw_algorithm, "zhao_apg")
  if (flw_paper) cfg$.flw_psd_initial <- NULL
  cfg$.time_order <- time_order
  splits <- cv_splits(nrow(X), cfg$cv$folds, cfg$cv$repeats, seed,
                     time_order, cfg$cv$portfolio_gap)
  # Each fold's full pilot is fitted once and reused only across its candidate
  # penalties. No held-out observations enter a nuisance estimate.
  pilots <- lapply(seq_along(splits), function(i) {
    tr <- splits[[i]]$train
    tryCatch(make_pilot(X[tr, , drop = FALSE], method, m, cfg,
                       seed + i*101L, task), error = function(e) e)
  })
  grid <- sort(unique(as.numeric(cfg$cv$C_grid)))
  if (any(!is.finite(grid) | grid <= 0)) stop("C_grid must contain positive finite values")
  radial_grid <- if (task == "covariance" && !method %in% c("SAMPLE", "FLW"))
    as.numeric(cfg$huber$radial_multipliers) else 1
  # Centers and radial means are training-pilot quantities. They are fixed
  # over C, so their corresponding validation transformations and radial
  # scales are evaluated once per fold without changing any held-out rule.
  prepared <- lapply(seq_along(splits), function(i) {
    pp <- pilots[[i]]
    if (inherits(pp, "error")) return(pp)
    tryCatch(.prepare_validation(X[splits[[i]]$validation, , drop = FALSE],
                                 pp$center, task), error = function(e) e)
  })
  radial_scales <- if (task == "covariance" && !method %in% c("SAMPLE", "FLW"))
    lapply(pilots, function(pp) {
      if (inherits(pp, "error")) return(rep(list(pp), length(radial_grid)))
      lapply(radial_grid, function(a)
        tryCatch(radial_scale(pp$radial_values, a, cfg), error = function(e) e))
    }) else NULL
  records <- list()
  n_record <- 0L
  evaluated <- numeric()
  expanded <- 0L
  repeat {
    fresh <- setdiff(grid, evaluated)
    for (C in fresh) for (i in seq_along(splits)) {
      pp <- pilots[[i]]
      base <- if (inherits(pp, "error")) pp else
        tryCatch(fit_from_pilot(pp, C, task, cfg, radial_grid[1L],
                               need_precision = FALSE), error = function(e) e)
      if (!inherits(base, "error") && inherits(prepared[[i]], "error"))
        base <- prepared[[i]]
      # For covariance scaling Sigma_a = ratio * Sigma_base, the identical
      # Gaussian risk is (logdet(Sigma_base) + d log(ratio) + Q_base/ratio)/d.
      # One matrix solve now serves every radial candidate on this C/fold.
      covariance_parts <- if (!is.null(radial_scales) && !inherits(base, "error"))
        tryCatch(.validation_precision_parts(base, prepared[[i]]), error = function(e) e)
        else NULL
      if (inherits(covariance_parts, "error")) base <- covariance_parts
      for (a_index in seq_along(radial_grid)) {
        a <- radial_grid[a_index]
        error <- ""
        score <- Inf
        kkt <- NA_real_
        if (inherits(base, "error")) error <- conditionMessage(base)
        else {
          got <- tryCatch({
            if (is.null(radial_scales)) {
              validation_score(base, NULL, task, .prepared = prepared[[i]])
            } else {
              sc <- radial_scales[[i]][[a_index]]
              if (inherits(sc, "error")) stop(sc)
              ratio <- sc$scale/base$diagnostics$scale
              (-covariance_parts$logdet_precision + ncol(X)*log(ratio) +
                 mean(covariance_parts$q)/ratio)/ncol(X)
            }
          }, error = function(e) e)
          if (inherits(got, "error")) error <- conditionMessage(got)
          else score <- got
          if (!is.null(base$diagnostics$solver$kkt)) kkt <- base$diagnostics$solver$kkt
        }
        n_record <- n_record+1L
        records[[n_record]] <- data.frame(C = C, radial_mult = a,
          repeat_id = splits[[i]]$repeat_id, fold = splits[[i]]$fold,
          n_train = length(splits[[i]]$train), n_validation = length(splits[[i]]$validation),
          score = score, kkt = kkt, error = error, stringsAsFactors = FALSE)
        if (flw_paper) {
          cert <- if (inherits(pp, "error")) NULL else pp$diagnostics$psd_projection$certificate
          actual_mu <- cert$smoothing_mu
          multiplier <- cert$smoothing_rule$multiplier
          records[[n_record]]$smoothing_mu <- if (length(actual_mu) == 1L) actual_mu else NA_real_
          records[[n_record]]$smoothing_multiplier <- if (length(multiplier) == 1L) multiplier else NA_real_
        }
      }
    }
    evaluated <- union(evaluated, fresh)
    details <- do.call(rbind, records)
    groups <- split(seq_len(nrow(details)), interaction(details$C, details$radial_mult, drop = TRUE))
    summary <- do.call(rbind, lapply(groups, function(ids) {
      z <- details[ids, ]
      # Every fold must be valid. Dropping failed folds would reward unstable fits.
      score <- if (any(!is.finite(z$score))) Inf else
        weighted.mean(z$score, z$n_validation)
      data.frame(C = z$C[1L], radial_mult = z$radial_mult[1L], score = score,
                 valid_folds = sum(is.finite(z$score)), total_folds = nrow(z))
    }))
    summary <- summary[order(summary$score, summary$C, summary$radial_mult), ]
    if (!any(is.finite(summary$score))) {
      pilot_failed <- any(vapply(pilots, inherits, logical(1), "error"))
      if (pilot_failed || expanded >= cfg$cv$max_expand) {
        errors <- sort(table(details$error[details$error != ""]), decreasing = TRUE)
        msg <- paste0("All CV candidates failed: ", paste(names(errors), collapse = "; "),
          if (pilot_failed) "; training-fold pilot failure is independent of C" else "")
        # Every candidate still requires every fold. Preserve the entire initial
        # grid's failure record while avoiding expansions that cannot fix a pilot.
        stop(structure(list(message = msg, call = NULL, details = details,
          summary = summary, splits = splits, C_grid = grid, expansions = expanded,
          pilot_failures = which(vapply(pilots, inherits, logical(1), "error"))),
          class = c("poet_cv_failure", "error", "condition")))
      }
      grid <- sort(unique(c(grid, max(grid)*c(2,4))))
      expanded <- expanded+1L
      next
    }
    best <- summary[1L, ]
    if (local_started) break
    at_low <- best$C == min(grid)
    at_high <- best$C == max(grid)
    # If an upper region is flat because every off-diagonal has vanished,
    # choose its smallest C. It is then an interior, meaningful solution.
    if ((!at_low && !at_high) || expanded >= cfg$cv$max_expand) {
      if (!local_enabled) break
      coarse_summary <- summary
      coarse_details <- details
      coarse_C_grid <- grid
      added_C <- .cv_local_midpoints(grid, best$C)
      local_started <- TRUE
      local_start_elapsed <- proc.time()[["elapsed"]]
      if (!length(added_C)) break
      grid <- sort(unique(c(grid, added_C)))
      next
    }
    grid <- sort(unique(c(grid,
       if (at_low) min(grid)*c(0.25,0.5) else max(grid)*c(2,4))))
    expanded <- expanded+1L
  }
  if (local_enabled)
    local_elapsed <- proc.time()[["elapsed"]] - local_start_elapsed
  final_pilot <- tryCatch(make_pilot(X, method, m, cfg, seed+900001L, task),
                          error = function(e) e)
  if (inherits(final_pilot, "error")) {
    stop(structure(list(
      message = paste0("Full-data pilot failed after CV: ", conditionMessage(final_pilot)),
      call = NULL, details = details, summary = summary, splits = splits,
      C_grid = grid, expansions = expanded,
      full_pilot_error = conditionMessage(final_pilot),
      full_refit_attempts = data.frame(C = numeric(), radial_mult = numeric(),
        cv_rank = integer(), success = logical(), error = character(),
        stringsAsFactors = FALSE)),
      class = c("poet_cv_failure", "error", "condition")))
  }
  # The estimator must also exist on the full training sample. In particular,
  # soft thresholding can be PD on every fold yet indefinite on the full data.
  # Predeclared feasibility rule: follow CV ranking, accepting the first valid
  # full-data fit. Never change scores or silently add a spectral repair.
  attempts <- list()
  fit <- NULL
  eligible <- which(is.finite(summary$score))
  for (j in eligible) {
    candidate_row <- summary[j, ]
    candidate <- tryCatch(fit_from_pilot(final_pilot, candidate_row$C, task, cfg,
                                        candidate_row$radial_mult), error = function(e) e)
    ok <- !inherits(candidate, "error")
    attempts[[length(attempts)+1L]] <- data.frame(C = candidate_row$C,
      radial_mult = candidate_row$radial_mult, cv_rank = j, success = ok,
      error = if (ok) "" else conditionMessage(candidate), stringsAsFactors = FALSE)
    if (ok) { fit <- candidate; best <- candidate_row; break }
  }
  if (is.null(fit)) {
    stop(structure(list(
      message = "No CV-ranked candidate has a feasible full-data refit",
      call = NULL, details = details, summary = summary, splits = splits,
      C_grid = grid, expansions = expanded,
      full_refit_attempts = do.call(rbind, attempts)),
      class = c("poet_cv_failure", "error", "condition")))
  }
  fit$cv <- list(details = details, summary = summary, splits = splits,
                 loss = switch(task, scatter = "angular shape likelihood",
                   precision = "angular shape likelihood", covariance = "Gaussian quasi-likelihood",
                   hybrid_scatter = "bounded sign second-moment Frobenius proxy",
                   hybrid_precision = "bounded sign quasi-likelihood proxy",
                   portfolio = "forward held-out GMV variance"),
                 C_grid = grid, expansions = expanded, full_refit_attempts = do.call(rbind, attempts),
                 boundary = best$C %in% range(grid),
                 radial_boundary = length(radial_grid)>1L && best$radial_mult %in% range(radial_grid),
                 selected_C = best$C, selected_radial_mult = best$radial_mult)
  if (local_enabled) {
    fit$cv$coarse_summary <- coarse_summary
    fit$cv$coarse_details <- coarse_details
    fit$cv$coarse_C_grid <- coarse_C_grid
    fit$cv$local_refinement <- list(
      rule = "one round of geometric neighbor midpoints after coarse-grid boundary expansion",
      coarse_best_C = coarse_summary$C[1L],
      coarse_best_radial_mult = coarse_summary$radial_mult[1L],
      coarse_best_score = coarse_summary$score[1L],
      coarse_C_candidates = length(coarse_C_grid), total_C_candidates = length(grid),
      coarse_validation_scores = nrow(coarse_details), total_validation_scores = nrow(details),
      added_C = added_C,
      additional_C_candidates = length(added_C),
      additional_fold_candidate_evaluations = length(added_C)*length(splits),
      additional_validation_scores = nrow(details)-nrow(coarse_details),
      scoring_seconds = local_elapsed, rounds = as.integer(length(added_C)>0L))
  }
  fit$diagnostics$cv_boundary <- fit$cv$boundary
  fit$diagnostics$cv_radial_boundary <- fit$cv$radial_boundary
  fit$diagnostics$cv_score <- best$score
  fit$diagnostics$internal_pilot <- internal_pilot
  if (retain_radial) {
    fit$.radial_reuse <- list(
      identity = .separate_radial_identity(X, method, m, cfg, seed, splits),
      folds = lapply(pilots, function(pp) pp$radial_values),
      full_pilot = final_pilot)
    if (method == "TME" && identical(cfg$.tme_pilot_objective, "covariance_frobenius"))
      fit$diagnostics$pilot_cv_folds <- lapply(pilots, function(pp) pp$diagnostics$pilot_cv)
  }
  if (flw_paper) {
    explicit <- !is.null(cfg$.flw_mu_multiplier)
    fit$cv$mu_selection <- if (explicit) "explicit_multiplier" else "paper_rate"
    fit$cv$smoothing_multiplier <- fit$diagnostics$psd_projection$certificate$smoothing_rule$multiplier
    fit$cv$mu_boundary <- NA
    fit$cv$selection_rule <- paste("C is selected by training-only CV; smoothing mu is computed",
      "from each training sample using the recorded rate and scale, not selected by CV.")
    fit$diagnostics$psd_projection$certificate$mu_selection <- if (explicit)
      "explicit smoothing multiplier; C selected by training-only CV" else
      "paper-rate rule from training data; C selected by CV, mu not selected by CV"
  }
  fit
}

fit_tuned <- function(X, method, task = "scatter", m = 3L,
                      cfg = default_config(), seed = 1L, time_order = FALSE,
                      shape_seed = NULL) {
  if (task == "covariance" && .separate_covariance_enabled(cfg, method)) {
    if (time_order) stop("Separate scalar covariance CV is currently specified for iid simulations only")
    return(fit_separate_covariance(X, method, m, cfg,
      if (is.null(shape_seed)) seed else shape_seed, covariance_seed = seed))
  }
  tune_from_data(X, method, task, m, cfg, seed, time_order)
}
