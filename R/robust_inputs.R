# Independent rank-based inputs and robust moment estimators from the primary
# Ding--Zheng and Fan--Liu--Wang papers; no earlier implementation is sourced.

.ipsn_check_matrix <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  if (length(dim(X)) != 2L || nrow(X) < 2L || ncol(X) < 1L ||
      any(!is.finite(X))) stop("X must be a finite numeric matrix with at least two rows")
  X
}

.ipsn_with_seed <- function(seed, expression) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  set.seed(as.integer(seed %% .Machine$integer.max))
  force(expression)
}

huber_location <- function(y, tau) {
  y <- as.numeric(y)
  if (!length(y) || any(!is.finite(y))) stop("Huber data must be nonempty and finite")
  if (length(tau) != 1L || is.na(tau) || tau <= 0) stop("tau must be strictly positive")
  if (is.infinite(tau)) return(mean(y))
  if (min(y) == max(y)) return(y[1L])
  # Scaling preserves the estimating equation and prevents sum/score overflow.
  scale_y <- max(abs(y), tau)
  z <- y / scale_y
  h <- tau / scale_y
  if (h == 0) stop("Huber threshold is below floating-point resolution")
  # If every residual at the arithmetic mean lies in the quadratic region,
  # that mean exactly solves the Huber equation. Return the unscaled mean so
  # different (inactive) clipping thresholds do not create numerical jitter
  # in mathematically identical CV candidates. The scaled check avoids
  # overflow in y-mean(y), and uses only this training sample.
  arithmetic_mean <- mean(y)
  if (is.finite(arithmetic_mean) && all(abs(z-arithmetic_mean/scale_y) <= h))
    return(arithmetic_mean)
  lower <- min(z)
  upper <- max(z)
  mu <- stats::median(z)
  for (iteration in seq_len(160L)) {
    residual <- z - mu
    score <- sum(pmax(-h, pmin(h, residual)))
    if (score == 0) return(mu * scale_y)
    if (score > 0) lower <- mu else upper <- mu
    if (upper - lower <= 8 * .Machine$double.eps * max(1, abs(mu))) break
    slope <- sum(abs(residual) < h)
    proposal <- if (slope > 0) mu + score / slope else NaN
    mu <- if (is.finite(proposal) && proposal > lower && proposal < upper)
      proposal else lower + (upper - lower) / 2
  }
  (lower + (upper - lower) / 2) * scale_y
}

# FLW (2018), final Annals version, Section 4.2, equations (4.2)--(4.5).
# The authors used Catoni's influence function in their simulations. These
# routines use only their supplied training observations and never use RNG/CV.
catoni_influence <- function(x) {
  x <- as.numeric(x)
  if (any(!is.finite(x))) stop("Catoni influence inputs must be finite")
  a <- abs(x)
  out <- numeric(length(x))
  ordinary <- a <= sqrt(.Machine$double.xmax / 4)
  out[ordinary] <- log1p(a[ordinary] + a[ordinary]^2 / 2)
  # Algebraically identical, without squaring an overflowing argument.
  if (any(!ordinary)) {
    b <- a[!ordinary]
    out[!ordinary] <- 2 * log(b) + log(.5 + 1 / b + (1 / b)^2)
  }
  sign(x) * out
}

.catoni_scaled_equation <- function(residual, log_b) {
  # b = alpha * data_scale. A common positive rescaling of the estimating
  # equation does not change its root; use it for tiny b to avoid underflow.
  if (log_b <= 0) {
    b <- exp(log_b)
    if (b == 0) return(list(score = residual, derivative = rep(1, length(residual))))
    t <- b * abs(residual)
    denominator <- 1 + t + t^2 / 2
    return(list(score = sign(residual) * log1p(t + t^2 / 2) / b,
                derivative = (1 + t) / denominator))
  }
  log_t <- log_b + log(abs(residual))
  log_denominator <- log_one_plus_t <- numeric(length(residual))
  ordinary <- log_t <= 350
  t <- exp(log_t[ordinary])
  log_denominator[ordinary] <- log1p(t + t^2 / 2)
  log_one_plus_t[ordinary] <- log1p(t)
  if (any(!ordinary)) {
    lt <- log_t[!ordinary]
    log_denominator[!ordinary] <- 2 * lt + log(.5 + exp(-lt) + exp(-2 * lt))
    log_one_plus_t[!ordinary] <- lt + log1p(exp(-lt))
  }
  list(score = sign(residual) * log_denominator,
       derivative = exp(log_b + log_one_plus_t - log_denominator))
}

catoni_location <- function(y, alpha, tolerance = 1e-12, maxit = 160L,
                            return_diagnostics = FALSE) {
  y <- as.numeric(y)
  if (!length(y) || any(!is.finite(y))) stop("Catoni data must be nonempty and finite")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0)
    stop("Catoni alpha must be finite and strictly positive")
  if (length(tolerance) != 1L || !is.finite(tolerance) || tolerance <= 0 || tolerance >= 1)
    stop("Catoni root tolerance must be finite and between zero and one")
  if (length(maxit) != 1L || !is.finite(maxit) || maxit < 1 || maxit != as.integer(maxit))
    stop("Catoni maxit must be a positive integer")
  if (min(y) == max(y)) {
    ans <- list(center = y[1L], iterations = 0L, converged = TRUE,
                normalized_bracket_width = 0, normalized_score = 0,
                data_scale = 0, constant = TRUE)
    return(if (isTRUE(return_diagnostics)) ans else ans$center)
  }
  # Center before scaling to retain precision for a large common location.
  # In the exceptional case that subtraction overflows, scale first instead.
  origin <- stats::median(y)
  centered <- y - origin
  if (all(is.finite(centered))) {
    data_scale <- max(abs(centered))
    z <- centered / data_scale
  } else {
    origin <- 0
    data_scale <- max(abs(y))
    z <- y / data_scale
  }
  log_b <- log(alpha) + log(data_scale)
  lower <- min(z); upper <- max(z)
  mu <- mean(z)
  converged <- FALSE
  iteration <- 0L
  for (it in seq_len(as.integer(maxit))) {
    iteration <- it
    equation <- .catoni_scaled_equation(z - mu, log_b)
    score <- sum(equation$score)
    if (!is.finite(score)) stop("Nonfinite Catoni estimating equation")
    if (score == 0) {
      lower <- upper <- mu
      converged <- TRUE
      break
    }
    if (score > 0) lower <- mu else upper <- mu
    if (upper - lower <= tolerance) {
      mu <- lower + (upper - lower) / 2
      converged <- TRUE
      break
    }
    slope <- sum(equation$derivative)
    proposal <- if (is.finite(slope) && slope > 0) mu + score / slope else NaN
    mu <- if (is.finite(proposal) && proposal > lower && proposal < upper)
      proposal else lower + (upper - lower) / 2
  }
  # If safeguarded Newton exhausts its budget, complete the SAME monotone
  # estimating equation with bisection. The successful Newton path above is
  # unchanged. This is a numerical fallback, not a change to Catoni alpha,
  # the variance plug-in, the estimator, or the original width tolerance.
  # maxit is a budget for each phase; at the default tolerance, a bracket
  # contained in [-1,1] needs at most 41 bisections.
  fallback_iterations <- 0L
  if (!converged) for (bt in seq_len(as.integer(maxit))) {
    fallback_iterations <- bt
    iteration <- as.integer(maxit) + bt
    mu <- lower + (upper - lower) / 2
    score <- sum(.catoni_scaled_equation(z - mu, log_b)$score)
    if (!is.finite(score)) stop("Nonfinite Catoni estimating equation")
    if (score == 0) {
      lower <- upper <- mu
      converged <- TRUE
      break
    }
    if (score > 0) lower <- mu else upper <- mu
    if (upper - lower <= tolerance) {
      mu <- lower + (upper - lower) / 2
      converged <- TRUE
      break
    }
  }
  if (!converged) stop("Catoni root did not converge within Newton and bisection budgets")
  center <- origin + data_scale * mu
  if (!is.finite(center)) stop("Catoni location exceeds floating-point range")
  final_score <- mean(.catoni_scaled_equation(z - mu, log_b)$score)
  ans <- list(center = center, iterations = iteration, converged = TRUE,
              normalized_bracket_width = upper - lower,
              normalized_score = final_score, data_scale = data_scale,
              constant = FALSE)
  if (fallback_iterations > 0L)
    ans$bisection_fallback_iterations <- fallback_iterations
  if (isTRUE(return_diagnostics)) ans else ans$center
}

.flw_catoni_mean <- function(X, variance_multiplier, root_tolerance, maxit) {
  n <- nrow(X); p <- ncol(X)
  log_inverse_epsilon <- 2 * log(max(n, p))
  # FLW's theoretical v is a variance upper bound. Its actual simulation
  # substitutes three times the largest sample variance, not a CV estimate.
  variance_plugin <- vapply(seq_len(p), function(j) stats::var(X[, j]), 0.0)
  if (any(!is.finite(variance_plugin)) || any(variance_plugin < 0))
    stop("FLW Catoni sample variance is outside finite floating-point range")
  variance_bound <- variance_multiplier * max(variance_plugin)
  if (!is.finite(variance_bound))
    stop("FLW Catoni variance plug-in is outside finite floating-point range")
  constant <- vapply(seq_len(p), function(j) min(X[, j]) == max(X[, j]), FALSE)
  if (variance_bound == 0 && !all(constant))
    stop("FLW Catoni variance plug-in underflowed for nonconstant data")
  # This algebra avoids n*v and v+2vL/(n-2L) overflow in the printed formula.
  alpha <- if (variance_bound > 0)
    (sqrt(2 * log_inverse_epsilon / n) * sqrt(1 - 2 * log_inverse_epsilon / n)) /
      sqrt(variance_bound) else NA_real_
  if (variance_bound > 0 && (!is.finite(alpha) || alpha <= 0))
    stop("FLW Catoni alpha is outside finite positive floating-point range")
  roots <- lapply(seq_len(p), function(j) {
    if (constant[j]) return(list(center = X[1L, j], iterations = 0L, converged = TRUE,
      normalized_bracket_width = 0, normalized_score = 0, data_scale = 0, constant = TRUE))
    catoni_location(X[, j], alpha, tolerance = root_tolerance, maxit = maxit,
                    return_diagnostics = TRUE)
  })
  center <- vapply(roots, `[[`, 0.0, "center")
  names(center) <- names(variance_plugin) <- colnames(X)
  list(center = center, alpha = alpha, variance_bound = variance_bound,
       variance_plugin = variance_plugin, variance_multiplier = variance_multiplier,
       n = n, p = p, epsilon = exp(-log_inverse_epsilon),
       log_inverse_epsilon = log_inverse_epsilon, constant = constant,
       root_diagnostics = roots,
       selection = "FLW2018 Catoni training-data plug-in; no CV",
       variance_bound_status = "sample-variance plug-in, not a certified population upper bound")
}

flw_catoni_moments <- function(X, variance_floor = 1e-8,
                               variance_multiplier = 3,
                               root_tolerance = 1e-12, maxit = 160L) {
  X <- .ipsn_check_matrix(X)
  if (length(variance_floor) != 1L || !is.finite(variance_floor) || variance_floor <= 0)
    stop("FLW Catoni variance_floor must be finite and strictly positive")
  if (length(variance_multiplier) != 1L || !is.finite(variance_multiplier) || variance_multiplier <= 0)
    stop("FLW Catoni variance_multiplier must be finite and strictly positive")
  if (length(root_tolerance) != 1L || !is.finite(root_tolerance) ||
      root_tolerance <= 0 || root_tolerance >= 1)
    stop("FLW Catoni root_tolerance must be finite and between zero and one")
  if (length(maxit) != 1L || !is.finite(maxit) || maxit < 1 || maxit != as.integer(maxit))
    stop("FLW Catoni maxit must be a positive integer")
  n <- nrow(X); p <- ncol(X)
  log_inverse_epsilon <- 2 * log(max(n, p))
  if (n <= 2 * log_inverse_epsilon)
    stop("FLW Catoni tuning requires n > 4*log(max(n,p))")
  squared <- X^2
  if (any(!is.finite(squared))) stop("FLW Catoni squared data exceed finite floating-point range")
  location <- .flw_catoni_mean(X, variance_multiplier, root_tolerance, as.integer(maxit))
  second <- .flw_catoni_mean(squared, variance_multiplier, root_tolerance, as.integer(maxit))
  variance_unfloored <- second$center - location$center^2
  if (any(!is.finite(variance_unfloored))) stop("FLW Catoni variance exceeds floating-point range")
  variances <- pmax(variance_unfloored, variance_floor)
  names(variances) <- colnames(X)
  list(center = location$center, variances = variances,
       location = location, second_moment = second,
       diagnostics = list(moment_estimator = "catoni", variance_floor = variance_floor,
         variance_floor_source = "numerical delta0 choice; FLW does not prescribe a numeric value",
         variance_unfloored = variance_unfloored,
         variance_floored = variance_unfloored < variance_floor,
         squared_data_rule = "Apply the same variance_multiplier*max(sample variance) rule to squared training data",
         theory = "FLW2018 requires bounded marginal fourth moments; sample plug-ins do not certify the unknown population variance bounds"))
}

.ipsn_location_scale <- function(X) {
  # MAD is a scale-equivariant practical plug-in, not a formula specified by IPSN.
  p <- ncol(X)
  ans <- vapply(seq_len(p), function(j) stats::mad(X[, j], constant = 1.482602218505602), 0.0)
  bad <- !is.finite(ans) | ans <= 0
  if (any(bad)) ans[bad] <- vapply(which(bad), function(j) stats::sd(X[, j]), 0.0)
  bad <- !is.finite(ans) | ans <= 0
  if (any(bad)) ans[bad] <- vapply(which(bad), function(j) {
    z <- max(abs(X[, j]))
    if (z > 0) max(z * sqrt(.Machine$double.eps), .Machine$double.xmin) else 1
  }, 0.0)
  ans
}

huber_center <- function(X, cfg = list(), seed = 1L) {
  X <- .ipsn_check_matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  hc <- cfg$huber
  if (is.null(hc)) hc <- list()
  mult <- hc$multipliers
  if (is.null(mult)) mult <- c(0.5, 1, 1.5)
  mult <- sort(unique(as.numeric(mult)))
  if (!length(mult) || any(!is.finite(mult) | mult <= 0)) stop("Invalid Huber multiplier grid")
  folds <- if (is.null(hc$folds)) 5L else as.integer(hc$folds)
  repeats <- if (is.null(hc$repeats)) 1L else as.integer(hc$repeats)
  if (length(folds) != 1L || is.na(folds) || folds < 2L ||
      length(repeats) != 1L || is.na(repeats) || repeats < 1L) stop("Invalid Huber CV configuration")
  folds <- min(folds, n)
  if (n - ceiling(n / folds) < 2L) stop("Huber CV needs at least two training observations per fold")
  time_order <- isTRUE(cfg$.time_order)
  if (time_order) {
    # Training always precedes validation; each block has an explicit gap.
    repeats <- 1L
    gap <- if (is.null(cfg$cv$portfolio_gap)) 5L else as.integer(cfg$cv$portfolio_gap)
    if (length(gap) != 1L || is.na(gap) || gap < 0L) stop("Invalid portfolio validation gap")
    boundaries <- floor(seq(0, n, length.out = folds + 2L))
    labels <- integer(n)
    partitions <- lapply(seq_len(folds), function(f) {
      first_valid <- boundaries[f + 1L] + 1L
      last_valid <- boundaries[f + 2L]
      last_train <- first_valid - gap - 1L
      if (last_train < 2L || last_valid < first_valid)
        stop("Too few observations for expanding Huber CV with the requested gap")
      validation <- seq.int(first_valid, last_valid)
      labels[validation] <<- f
      list(repeat_id = 1L, fold = f, training = seq_len(last_train), validation = validation)
    })
    fold_ids <- list(labels)
  } else {
    gap <- 0L
    fold_ids <- .ipsn_with_seed(seed, lapply(seq_len(repeats), function(r)
      sample(rep(seq_len(folds), length.out = n))))
    partitions <- unlist(lapply(seq_len(repeats), function(r)
      lapply(seq_len(folds), function(f) list(repeat_id = r, fold = f,
        training = which(fold_ids[[r]] != f), validation = which(fold_ids[[r]] == f)))),
      recursive = FALSE)
  }
  total_scores <- matrix(0, p, length(mult), dimnames = list(colnames(X), as.character(mult)))
  details <- vector("list", repeats * folds * length(mult))
  record <- 0L
  for (partition in partitions) {
    r <- partition$repeat_id
    f <- partition$fold
    validation <- partition$validation
    training <- partition$training
    Xt <- X[training, , drop = FALSE]
    scale_train <- .ipsn_location_scale(Xt)
    reference <- apply(Xt, 2L, stats::median)
    valid_mean <- colMeans(X[validation, , drop = FALSE])
    rate <- sqrt(length(training) / log(max(p, 2L)))
    for (a in seq_along(mult)) {
      tau_train <- mult[a] * scale_train * rate
      fitted <- vapply(seq_len(p), function(j) huber_location(Xt[, j], tau_train[j]), 0.0)
      delta <- fitted - reference
      # Exactly the held-out squared loss minus a candidate-independent
      # squared-loss reference. No squared validation observations are formed.
      score <- delta * (delta - 2 * (valid_mean - reference))
      if (any(!is.finite(score))) stop("Nonfinite Huber CV score; input scale exceeds numerical range")
      total_scores[, a] <- total_scores[, a] + length(validation) * score
      record <- record + 1L
      details[[record]] <- data.frame(repeat_id = r, fold = f,
        coordinate = seq_len(p), multiplier = mult[a],
        training_scale = scale_train, tau = tau_train, score = score,
        n_train = length(training), n_validation = length(validation))
    }
  }
  total_validation <- sum(vapply(partitions, function(s) length(s$validation), 0L))
  total_scores <- total_scores / total_validation
  # A deterministic tie rule: the smaller clipping threshold wins.
  chosen <- max.col(-total_scores, ties.method = "first")
  selected_mult <- mult[chosen]
  tau <- selected_mult * .ipsn_location_scale(X) * sqrt(n / log(max(p, 2L)))
  center <- vapply(seq_len(p), function(j) huber_location(X[, j], tau[j]), 0.0)
  names(center) <- names(tau) <- names(selected_mult) <- colnames(X)
  list(center = center, tau = tau, mult = selected_mult,
    cv = list(scores = total_scores, details = do.call(rbind, details),
      folds = fold_ids, splits = partitions, grid = mult,
      time_order = time_order, gap = gap,
      loss = "squared loss minus training-median reference"))
}

spatial_kendall <- function(X, block_size = 128L) {
  X <- .ipsn_check_matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  block_size <- as.integer(block_size)
  if (length(block_size) != 1L || is.na(block_size) || block_size < 1L)
    stop("block_size must be a positive integer")
  # A weighted graph Laplacian gives the exact all-pairs matrix:
  # X' L X = sum_{i<j} (x_i-x_j)(x_i-x_j)' / ||x_i-x_j||^2.
  # This avoids storing a choose(n,2)-by-p matrix or approximating the pairs.
  centered <- sweep(X, 2L, apply(X, 2L, stats::median), "-")
  global_scale <- max(abs(centered))
  if (!is.finite(global_scale) || global_scale <= 0) stop("Spatial Kendall is undefined for identical observations")
  Z <- centered / global_scale
  squared_norm <- rowSums(Z * Z)
  W <- matrix(0, n, n)
  close_sum <- matrix(0, p, p)
  nonzero_pairs <- 0L
  for (first in seq.int(1L, n, by = block_size)) {
    ids <- first:min(n, first + block_size - 1L)
    distances <- outer(squared_norm[ids], squared_norm, "+") -
      2 * tcrossprod(Z[ids, , drop = FALSE], Z)
    for (ii in seq_along(ids)) {
      i <- ids[ii]
      if (i == n) next
      js <- seq.int(i + 1L, n)
      distance <- distances[ii, js]
      tolerance <- 128 * .Machine$double.eps * (squared_norm[i] + squared_norm[js])
      near <- !is.finite(distance) | distance <= tolerance
      if (any(near)) {
        for (j in js[near]) {
          difference <- Z[i, ] - Z[j, ]
          norm_difference <- sqrt(sum(difference * difference))
          if (norm_difference > 0) {
            unit <- difference / norm_difference
            close_sum <- close_sum + tcrossprod(unit)
            nonzero_pairs <- nonzero_pairs + 1L
          }
        }
      }
      if (any(!near)) {
        ordinary <- js[!near]
        W[i, ordinary] <- 1 / distance[!near]
        W[ordinary, i] <- W[i, ordinary]
        nonzero_pairs <- nonzero_pairs + length(ordinary)
      }
    }
  }
  if (nonzero_pairs == 0L) stop("Spatial Kendall has no nonzero pairwise differences")
  laplacian_times_Z <- sweep(Z, 1L, rowSums(W), "*") - W %*% Z
  K <- crossprod(Z, laplacian_times_Z) + close_sum
  K <- (K + t(K)) / 2
  trace_K <- sum(diag(K))
  if (!is.finite(trace_K) || trace_K <= 0) stop("Invalid spatial Kendall trace")
  K <- K / trace_K
  dimnames(K) <- list(colnames(X), colnames(X))
  attr(K, "nonzero_pairs") <- nonzero_pairs
  attr(K, "total_pairs") <- n * (n - 1) / 2
  K
}

marginal_kendall <- function(X, backend = c("fast", "base")) {
  backend <- match.arg(backend)
  X <- .ipsn_check_matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  pairs <- n * (n - 1) / 2
  untied <- vapply(seq_len(p), function(j) {
    counts <- as.numeric(table(X[, j]))
    pairs - sum(counts * (counts - 1) / 2)
  }, 0.0)
  ans <- matrix(0, p, p)
  nonconstant <- which(untied > 0)
  if (length(nonconstant)) {
    if (backend == "fast") {
      if (!requireNamespace("pcaPP", quietly = TRUE))
        stop("Install pcaPP for exact O(n log n) Kendall; backend='base' is available for checks")
      tau_b <- pcaPP::cor.fk(X[, nonconstant, drop = FALSE])
    } else tau_b <- stats::cor(X[, nonconstant, drop = FALSE], method = "kendall")
    # cor(...,kendall) uses tau-b. Undo tie normalization to recover the
    # requested raw pairwise-sign average (tau-a), including its diagonal.
    ans[nonconstant, nonconstant] <- tau_b *
      outer(sqrt(untied[nonconstant]), sqrt(untied[nonconstant])) / pairs
  }
  diag(ans) <- untied / pairs
  dimnames(ans) <- list(colnames(X), colnames(X))
  attr(ans, "backend") <- backend
  ans
}

ipsn_raw <- function(X, m, cfg = list(), seed = 1L, location = NULL, factor_pilot = NULL) {
  X <- .ipsn_check_matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  m <- as.integer(m)
  if (length(m) != 1L || is.na(m) || m < 0L || m >= min(n, p))
    stop("IPSN factor count must satisfy 0 <= m < min(n,p)")
  if (is.null(location)) {
    fitted_location <- huber_center(X, cfg, seed)
    center <- fitted_location$center
  } else {
    fitted_location <- if (is.list(location)) location else list(center = as.numeric(location))
    center <- fitted_location$center
    if (length(center) != p || any(!is.finite(center))) stop("Invalid supplied IPSN center")
  }
  if (is.null(factor_pilot)) K <- spatial_kendall(X)
  else {
    K <- as.matrix(factor_pilot)
    if (!identical(dim(K), c(p, p)) || any(!is.finite(K)) ||
        max(abs(K - t(K))) > 1e-8 * max(1, max(abs(K))) ||
        abs(sum(diag(K)) - 1) > 1e-6)
      stop("Supplied spatial Kendall factor pilot must be symmetric p by p with trace one")
  }
  factor_basis <- if (m > 0L) eigen(K, symmetric = TRUE)$vectors[, seq_len(m), drop = FALSE]
    else matrix(0, p, 0L)
  centered <- sweep(X, 2L, center, "-")
  common_scale <- max(abs(centered))
  if (!is.finite(common_scale) || common_scale <= 0) stop("Degenerate IPSN data")
  scaled <- centered / common_scale
  residual <- if (m > 0L) scaled - (scaled %*% factor_basis) %*% t(factor_basis) else scaled
  projected_norm <- sqrt(rowSums(residual * residual))
  if (any(!is.finite(projected_norm) | projected_norm <= 0))
    stop("An IPSN idiosyncratic projected norm is zero or nonfinite")
  transformed <- sqrt(p) * sweep(scaled, 1L, projected_norm, "/")
  pilot <- crossprod(transformed) / n
  pilot <- p * pilot / sum(diag(pilot))
  pilot <- (pilot + t(pilot)) / 2
  radial_values <- rowSums(scaled * scaled) * (common_scale^2 / p)
  if (any(!is.finite(radial_values))) stop("Squared input scale exceeds numerical range")
  dimnames(pilot) <- list(colnames(X), colnames(X))
  list(matrix = pilot, center = center, factor_pilot = K,
    radial_values = radial_values,
    diagnostics = list(location = fitted_location,
      kendall_nonzero_pairs = attr(K, "nonzero_pairs"),
      kendall_total_pairs = attr(K, "total_pairs"),
      min_scaled_projected_norm = min(projected_norm),
      normalization = "Ding-Zheng eqs 2.4-2.6; second moment, trace p",
      final_factor_instruction = "Recompute leading eigenpairs from matrix, not factor_pilot"))
}
