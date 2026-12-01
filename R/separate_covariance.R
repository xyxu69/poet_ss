# Covariance estimation with separate angular shape and scalar radial tuning.
# No population parameter or simulation label is accepted by these functions.

.separate_covariance_enabled <- function(cfg, method) {
  selection <- cfg$covariance$selection
  if (is.null(selection) || identical(selection, "joint")) return(FALSE)
  if (!identical(selection, "separate_shape_scale"))
    stop("Unknown covariance selection protocol")
  methods <- cfg$covariance$separate_methods
  if (!identical(as.character(methods), c("TME", "IPSN")))
    stop("This release's separate covariance protocol is validated for TME and IPSN only")
  method %in% methods
}

.separate_radial_identity <- function(X, method, m, cfg, seed, splits) {
  cfg$.time_order <- FALSE
  list(X = X, method = method, m = m, cfg = cfg, seed = seed,
       splits = splits, rng_kind = RNGkind())
}

fit_separate_covariance <- function(X, method, m, cfg, shape_seed,
                                   covariance_seed = shape_seed) {
  X <- assert_matrix(X)
  if (!method %in% c("TME", "IPSN")) stop("Unsupported separate-covariance method")
  # Task-local dispatch: covariance-specific pilot selection must not change
  # scatter, precision or portfolio fits using the same public configuration.
  objective <- cfg$covariance$tme_pilot_objective
  if (!is.null(objective) && !objective %in% c("sign_frobenius", "covariance_frobenius"))
    stop("Unknown TME covariance pilot objective")
  cfg$.tme_pilot_objective <- if (method == "TME") objective else NULL
  # Fit anew from the current sample; never import an archived/trial shape fit.
  # The simulation caller supplies the paired main-scatter CV seed. The outer
  # 15+2 angular selection uses the covariance-specific pilot rule when enabled.
  shape_fit <- tune_from_data(X, method, "scatter", m, cfg, shape_seed,
                              retain_radial = TRUE)
  scale_cv <- tune_covariance_scale(X, method, m, cfg, shape_seed,
    splits = shape_fit$cv$splits, training_radial = shape_fit$.radial_reuse)
  pp <- full_radial_pilot_from_scatter(X, shape_fit, cfg, shape_seed)
  scale_info <- .separate_radial_scale(pp$radial_values, scale_cv$a, cfg)
  fit <- assemble_scaled_covariance(shape_fit, scale_info, scale_cv)
  fit$diagnostics$radial_recovery <- pp$radial_recovery
  fit$diagnostics$shape_seed <- shape_seed
  fit$diagnostics$scale_seed <- shape_seed
  fit$diagnostics$covariance_seed <- covariance_seed
  fit$cv$shape_seed <- shape_seed
  fit$cv$scale_seed <- shape_seed
  fit$cv$covariance_seed <- covariance_seed
  fit$diagnostics$fold_radial_reused <- TRUE
  fit$.radial_reuse <- NULL
  fit
}

.separate_radial_family <- function(cfg) {
  family <- cfg$covariance$radial_family
  if (is.null(family)) family <- "calibrated"
  if (length(family) != 1L || !family %in% c("calibrated", "absolute_h10"))
    stop("Unknown separate-covariance radial family")
  family
}

.separate_radial_scale <- function(q, multiplier, cfg) {
  if (.separate_radial_family(cfg) == "calibrated") return(radial_scale(q, multiplier, cfg))
  if (length(q) < 2L || any(!is.finite(q) | q < 0) ||
      length(multiplier) != 1L || !is.finite(multiplier) || multiplier <= 0 ||
      !identical(as.numeric(cfg$huber$epsilon), 0.1))
    stop("Invalid absolute-H radial input or moment exponent")
  H <- multiplier*length(q)^(2/(2+cfg$huber$epsilon))
  s <- huber_location(q, H)
  if (!is.finite(s) || s <= 0) stop("Invalid absolute-H radial mean")
  list(scale = s, threshold = H, multiplier = multiplier, epsilon = cfg$huber$epsilon,
       plugin = "one; H = multiplier * N^(2/2.1)", family = "absolute_h10")
}

.validation_trace_scale <- function(X) {
  if (!is.matrix(X) || !is.numeric(X) || nrow(X) < 2L || ncol(X) < 1L ||
      any(!is.finite(X)))
    stop("Scale validation requires a finite matrix with at least two observations")
  D <- sweep(X, 2L, colMeans(X))
  result <- sum(D * D)/(ncol(X) * (nrow(X)-1L))
  if (!is.finite(result) || result < 0)
    stop("Invalid held-out trace-covariance reference")
  result
}

.separate_scale_validate_splits <- function(splits, n) {
  if (!is.list(splits) || !length(splits)) stop("No scale CV splits supplied")
  good_ids <- function(ids, minimum) is.numeric(ids) && length(ids) >= minimum &&
    all(is.finite(ids)) && all(ids == as.integer(ids)) &&
    all(ids >= 1L & ids <= n) && !anyDuplicated(ids)
  for (i in seq_along(splits)) {
    z <- splits[[i]]
    if (!is.list(z) || !good_ids(z$train, 3L) || !good_ids(z$validation, 2L))
      stop("Invalid indices in scale CV split ", i)
    if (length(intersect(z$train, z$validation)))
      stop("Training and validation overlap in scale CV split ", i)
    if (is.null(z$repeat_id)) z$repeat_id <- 1L
    if (is.null(z$fold)) z$fold <- i
    splits[[i]] <- z
  }
  splits
}

tune_covariance_scale <- function(X, method, m, cfg, seed, splits = NULL,
                                  training_radial = NULL) {
  X <- assert_matrix(X)
  if (length(method) != 1L || !method %in% c("TME", "IPSN"))
    stop("Separate scale CV currently supports TME and IPSN")
  if (length(seed) != 1L || !is.finite(seed)) stop("A finite scatter-CV seed is required")
  grid <- if (.separate_radial_family(cfg) == "absolute_h10") seq(.3, 1, length.out = 10L) else
    sort(unique(as.numeric(cfg$huber$radial_multipliers)))
  if (!length(grid) || any(!is.finite(grid) | grid <= 0))
    stop("radial_multipliers must be positive finite values")
  if (is.null(splits))
    splits <- cv_splits(nrow(X), cfg$cv$folds, cfg$cv$repeats, seed,
                        time_order = FALSE, gap = cfg$cv$portfolio_gap)
  splits <- .separate_scale_validate_splits(splits, nrow(X))
  # Match the scatter fitting protocol, including its nested pilot CV seeds.
  cfg$.time_order <- FALSE
  if (!is.null(training_radial)) {
    expected <- .separate_radial_identity(X, method, m, cfg, seed, splits)
    if (!identical(training_radial$identity, expected) ||
        length(training_radial$folds) != length(splits))
      stop("Retained shape-CV radial values do not match these data/configuration/seeds/splits")
  }
  records <- vector("list", length(splits)*length(grid))
  references <- vector("list", length(splits))
  k <- 0L
  for (i in seq_along(splits)) {
    sp <- splits[[i]]
    pp <- if (!is.null(training_radial)) list(radial_values = training_radial$folds[[i]]) else
      tryCatch(make_pilot(X[sp$train, , drop = FALSE], method, m, cfg,
                         seed + i*101L, task = "scatter"), error = function(e) e)
    tv <- tryCatch(.validation_trace_scale(X[sp$validation, , drop = FALSE]),
                   error = function(e) e)
    references[[i]] <- data.frame(split_id = i, repeat_id = sp$repeat_id,
      fold = sp$fold, n_train = length(sp$train), n_validation = length(sp$validation),
      trace_scale = if (inherits(tv, "error")) NA_real_ else tv,
      error = if (inherits(tv, "error")) conditionMessage(tv) else "",
      stringsAsFactors = FALSE)
    for (a in grid) {
      k <- k+1L
      sc <- if (inherits(pp, "error")) pp else
        tryCatch(.separate_radial_scale(pp$radial_values, a, cfg), error = function(e) e)
      score <- Inf
      error <- ""
      s <- threshold <- NA_real_
      if (inherits(sc, "error")) error <- conditionMessage(sc)
      else if (inherits(tv, "error")) error <- conditionMessage(tv)
      else if (length(sc$scale) != 1L || !is.finite(sc$scale) || sc$scale <= 0)
        error <- "Invalid training radial scale"
      else {
        s <- sc$scale
        threshold <- if (length(sc$threshold) == 1L) sc$threshold else NA_real_
        # (s - T_V)^2 minus T_V^2. Dropping the common term avoids requiring
        # a fourth moment of validation observations for the expected score.
        score <- s*s - 2*s*tv
        if (!is.finite(score)) {
          score <- Inf
          error <- "Nonfinite scale validation score"
        }
      }
      records[[k]] <- data.frame(a = a, radial_mult = a, split_id = i,
        repeat_id = sp$repeat_id, fold = sp$fold, n_train = length(sp$train),
        n_validation = length(sp$validation), training_scale = s,
        huber_threshold = threshold,
        trace_reference = if (inherits(tv, "error")) NA_real_ else tv,
        score = score, error = error, stringsAsFactors = FALSE)
    }
  }
  details <- do.call(rbind, records)
  references <- do.call(rbind, references)
  summary <- do.call(rbind, lapply(grid, function(a) {
    z <- details[details$a == a, , drop = FALSE]
    valid <- is.finite(z$score)
    data.frame(a = a, radial_mult = a,
      score = if (all(valid) && nrow(z) == length(splits))
        weighted.mean(z$score, z$n_validation) else Inf,
      valid_folds = sum(valid), total_folds = length(splits))
  }))
  # Exact ties are resolved by the smaller multiplier, declared before fitting.
  summary <- summary[order(summary$score, summary$a), , drop = FALSE]
  rownames(summary) <- NULL
  protocol <- list(
    target = "trace(population covariance)/d",
    training = "same training-only scatter pilot and seed as angular CV; existing radial Huber estimator",
    validation = "sum((X_validation-colMeans(X_validation))^2)/(d*(n_validation-1))",
    aggregation = "validation-size-weighted mean over all folds and repeats",
    candidate_rule = "every fold must be valid; no grid expansion or refinement",
    tie_rule = "smallest multiplier among exactly equal minimum scores",
    centering = "validation sample mean is used only in the unbiased scalar validation reference",
    interpretation = paste("Conditional on each training sample, expected validation score equals",
      "s_hat^2 - 2*s_hat*trace(Cov(X))/d; no fourth moment is needed for that conditional expectation.",
      "Heavy tails may nevertheless give very noisy validation scores."),
    pilot_seed = "scatter_seed + 101 * split_id")
  result <- list(a = summary$a[1L], selected_radial_mult = summary$a[1L],
    details = details, summary = summary, splits = splits,
    fold_reference = references, grid = grid,
    loss = "scalar mean quadratic score with candidate-independent term removed",
    protocol = protocol, seed = seed, radial_reused = !is.null(training_radial),
    radial_family = .separate_radial_family(cfg))
  if (!any(is.finite(summary$score))) {
    stop(structure(c(list(message = "Every scale candidate failed at least one CV fold",
                         call = NULL), result),
                   class = c("poet_scale_cv_failure", "error", "condition")))
  }
  result
}

.separate_scale_relative_error <- function(actual, expected) {
  if (!identical(dim(actual), dim(expected)) || length(actual) != length(expected) ||
      !length(expected) || any(!is.finite(actual)) || any(!is.finite(expected))) return(Inf)
  max(abs(actual-expected))/max(.Machine$double.eps, max(abs(expected)))
}

full_radial_pilot_from_scatter <- function(X, shape_fit, cfg, shape_seed) {
  X <- assert_matrix(X)
  if (!identical(shape_fit$task, "scatter") ||
      !shape_fit$method %in% c("TME", "IPSN"))
    stop("A TME or IPSN scatter fit is required")
  if (length(shape_seed) != 1L || !is.finite(shape_seed))
    stop("A finite original scatter-CV seed is required")
  cfg$.time_order <- FALSE
  pilot_C <- if (shape_fit$method == "TME") shape_fit$diagnostics$pilot_C else NULL
  if (shape_fit$method == "TME" &&
      (length(pilot_C) != 1L || !is.finite(pilot_C) || pilot_C <= 0))
    stop("Scatter fit is missing its selected full-data internal pilot C")
  if (!is.null(shape_fit$.radial_reuse)) {
    expected <- .separate_radial_identity(X, shape_fit$method, shape_fit$m,
                                          cfg, shape_seed, shape_fit$cv$splits)
    # Numerical m may be integer/double in different public callers; the
    # retained fit's m must still have exactly the requested numerical value.
    saved_identity <- shape_fit$.radial_reuse$identity
    if (length(saved_identity$m) == 1L && length(expected$m) == 1L &&
        is.numeric(saved_identity$m) && is.numeric(expected$m) && saved_identity$m == expected$m)
      expected$m <- saved_identity$m
    if (!identical(saved_identity, expected))
      stop("Retained full-data pilot belongs to different data/configuration/seeds/splits")
    pp <- shape_fit$.radial_reuse$full_pilot
  } else pp <- make_pilot(X, shape_fit$method, shape_fit$m, cfg,
                          shape_seed+900001L, task = "scatter", pilot_C = pilot_C)
  matrix_error <- .separate_scale_relative_error(pp$matrix, shape_fit$pilot)
  center_error <- .separate_scale_relative_error(pp$center, shape_fit$center)
  if (matrix_error > 1e-8 || center_error > 1e-8)
    stop("Recovered full-data radial pilot does not match the saved scatter pilot/center")
  pp$radial_recovery <- list(matrix_relative_error = matrix_error,
    center_relative_error = center_error, seed = shape_seed+900001L,
    internal_pilot_C_reused = pilot_C,
    rule = "reuse the already selected full-data pilot C; preserve the saved scatter fit")
  pp
}

assemble_scaled_covariance <- function(shape_fit, scale_info, scale_cv) {
  if (!identical(shape_fit$task, "scatter") ||
      !shape_fit$method %in% c("TME", "IPSN"))
    stop("A TME or IPSN scatter fit is required for covariance composition")
  s <- scale_info$scale
  if (length(s) != 1L || !is.finite(s) || s <= 0)
    stop("Covariance scale must be finite and strictly positive")
  if (length(scale_cv$a) != 1L || !is.finite(scale_cv$a) ||
      length(scale_info$multiplier) != 1L || scale_info$multiplier != scale_cv$a)
    stop("Full-data radial multiplier differs from the scale-CV selection")
  if (.separate_scale_relative_error(shape_fit$covariance, shape_fit$shape) > 1e-8)
    stop("Scatter fit covariance is not in the original shape units")
  d <- nrow(shape_fit$shape)
  if (!is.finite(sum(diag(shape_fit$shape))) ||
      abs(sum(diag(shape_fit$shape))/d-1) > 1e-8)
    stop("Scatter fit does not have trace d")
  fit <- shape_fit
  fit$task <- "covariance"
  fit$covariance <- s*shape_fit$shape
  fit$residual <- s*shape_fit$residual
  if (!is.null(shape_fit$precision)) fit$precision <- shape_fit$precision/s
  if (!is.null(shape_fit$residual_precision))
    fit$residual_precision <- shape_fit$residual_precision/s
  if (!is.null(shape_fit$covariance_chol))
    fit$covariance_chol <- sqrt(s)*shape_fit$covariance_chol
  if (!is.null(shape_fit$diagnostics$precision_logdet))
    fit$diagnostics$precision_logdet <- shape_fit$diagnostics$precision_logdet-d*log(s)
  fit$radial_mult <- scale_cv$a
  fit$diagnostics$scale <- s
  fit$diagnostics$scale_info <- scale_info
  fit$diagnostics$cv_shape_score <- shape_fit$diagnostics$cv_score
  fit$diagnostics$cv_scale_score <- scale_cv$summary$score[1L]
  fit$diagnostics$cv_score <- NULL
  fit$diagnostics$cv_radial_boundary <- scale_cv$a %in% range(scale_cv$grid)
  fit$diagnostics$covariance_selection <-
    "angular-CV scatter shape held fixed; scalar target selects the radial Huber multiplier"
  fit$cv <- list(shape = shape_fit$cv, scale = scale_cv,
    loss = "separate angular shape likelihood and scalar scale score",
    selected_C = shape_fit$C, selected_radial_mult = scale_cv$a,
    boundary = shape_fit$cv$boundary,
    radial_boundary = fit$diagnostics$cv_radial_boundary)
  # shape, factor eigenvalues, vectors and pilot deliberately retain scatter units,
  # matching fit_from_pilot's covariance-task contract.
  fit
}
