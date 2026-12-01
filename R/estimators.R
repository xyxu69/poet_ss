# Theoretical rates define a search coordinate, not a claim that a finite-sample
# CV constant attains a stated asymptotic bound (notably the loose TME b_n).
threshold_rate <- function(method, n, d) {
  if (method == "IPSN") sqrt(log(d)/n) + sqrt(log(d)/d)
  else if (method %in% c("SS", "TME"))
    sqrt(log(d)/n) + sqrt(log(n)/n) + 1/sqrt(d)
  else sqrt(log(d)/n) + 1/sqrt(d)
}

resolve_m <- function(S, X, m, cfg) {
  if (is.character(m) && m == "GR")
    as.integer(factor_number(S, nrow(X), "GR", cfg$portfolio$max_factors))
  else as.integer(m)
}

# Keep a thin leading eigenspace from an already computed complete spectrum.
# This is a storage limit, not a truncated/approximate eigensolver. Fixed factor
# counts above the retained cap use an exact full-spectrum fallback below.
.factor_basis_cap <- function(cfg, d) {
  requested <- cfg$portfolio$max_factors
  if (length(requested) != 1L || !is.finite(requested) || requested < 1)
    requested <- 3L
  as.integer(min(d, max(3, requested)))
}

.ss_factor_base_uncached <- function(X, cfg) {
  center <- spatial_median(X)
  Z <- spatial_sign(X, center)
  S <- sym(crossprod(Z)/nrow(X))
  ee <- eigen(sym(S), symmetric = TRUE)
  cap <- .factor_basis_cap(cfg, ncol(X))
  list(matrix = S, center = center, eigenvalues = ee$values,
       vectors = ee$vectors[, seq_len(cap), drop = FALSE],
       radial_values = rowSums(sweep(X, 2, center)^2)/ncol(X))
}

.ss_factor_base <- function(X, cfg) {
  compute <- function() .ss_factor_base_uncached(X, cfg)
  if (!exists(".pilot_cached", mode = "function")) return(compute())
  .pilot_cached("ss_factor_base",
    list(X = X, retained_cap = .factor_basis_cap(cfg, ncol(X))), compute)
}

.ss_raw_uncached <- function(X, m, cfg) {
  base <- .ss_factor_base(X, cfg)
  select_m <- function() resolve_m(base$matrix, X, m, cfg)
  mm <- if (is.character(m) && m == "GR" &&
            exists(".cached_factor_count", mode = "function"))
    .cached_factor_count("ss_factor_count", X, cfg, select_m) else select_m()
  if (mm < 1L || mm >= ncol(X)) stop("m must be between 1 and d-1")
  # Selecting columns from the same full decomposition preserves the original
  # eigenpairs. An unusually large explicit m remains fully supported.
  ee <- if (mm <= ncol(base$vectors))
    list(values = base$eigenvalues[seq_len(mm)],
         vectors = base$vectors[, seq_len(mm), drop = FALSE]) else
    eigen_top(base$matrix, mm)
  L <- tcrossprod(sweep(ee$vectors, 2, sqrt(ee$values), "*"))
  list(method = "SS", matrix = base$matrix, values = ee$values, vectors = ee$vectors,
       residual = sym(base$matrix-L), center = base$center, m = mm, n_effective = nrow(X),
       radial_values = base$radial_values,
       diagnostics = list(target = "hybrid H0; not the covariance shape itself"))
}

ss_raw <- function(X, m, cfg) {
  # Cache the expensive m-independent basis, not four copies of S/eigenpairs
  # plus m-dependent residuals. The latter are inexpensive rank-m products.
  .ss_raw_uncached(X, m, cfg)
}

.training_huber <- function(X, cfg, seed, squared = FALSE) {
  if (exists(".cached_huber_center", mode = "function"))
    .cached_huber_center(X, cfg, seed, squared) else huber_center(X, cfg, seed)
}

.training_kendall <- function(X) {
  if (exists(".cached_spatial_kendall", mode = "function"))
    .cached_spatial_kendall(X) else spatial_kendall(X)
}

.flw_factor_base_uncached <- function(X, cfg, seed) {
  d <- ncol(X)
  moment_method <- flw_moment_method(cfg)
  if (moment_method == "catoni") {
    multiplier <- cfg$flw$catoni_variance_multiplier
    if (is.null(multiplier)) multiplier <- 3
    moments <- flw_catoni_moments(X, variance_floor = cfg$numerics$eig_floor,
                                 variance_multiplier = multiplier)
    loc <- moments$location
    second <- moments$second_moment
  } else {
    loc <- .training_huber(X, cfg, seed)
    second <- .training_huber(X^2, cfg, seed + 17L, squared = TRUE)
  }
  variances <- if (moment_method == "catoni") moments$variances else
    pmax(second$center-loc$center^2, cfg$numerics$eig_floor)
  tau <- marginal_kendall(X)
  R <- sin(pi*tau/2); diag(R) <- 1
  raw_cov <- sym(R * sqrt(outer(variances, variances)))
  covariance_scale <- sum(diag(raw_cov))/d
  S <- raw_cov/covariance_scale
  K <- .training_kendall(X)
  # Keep the original routines: only.values for FLW eigenvalues/GR, and the
  # complete symmetric eigensolver for the spatial-Kendall eigenvectors.
  values <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  ee <- eigen(sym(K), symmetric = TRUE)
  cap <- .factor_basis_cap(cfg, d)
  list(matrix = S, eigenvalues = values,
       vectors = ee$vectors[, seq_len(cap), drop = FALSE],
       center = loc$center, covariance_scale = covariance_scale,
       location = loc, second_moment = second,
       moment_diagnostics = if (moment_method == "catoni") moments$diagnostics else
         list(moment_estimator = "huber_cv"))
}

.flw_factor_base <- function(X, cfg, seed) {
  compute <- function() .flw_factor_base_uncached(X, cfg, seed)
  if (!exists(".pilot_cached", mode = "function")) return(compute())
  moment_method <- flw_moment_method(cfg)
  # Catoni's published plug-in depends on X,n,d, not a CV seed or Huber grid.
  tuning <- if (moment_method == "catoni")
    list(variance_multiplier = cfg$flw$catoni_variance_multiplier) else
    list(huber = cfg$huber, seed = seed, rng_kind = RNGkind(),
         time_order = isTRUE(cfg$.time_order), gap = cfg$cv$portfolio_gap)
  .pilot_cached("flw_factor_base", list(X = X,
    retained_cap = .factor_basis_cap(cfg, ncol(X)),
    moment_method = moment_method, tuning = tuning,
    eig_floor = cfg$numerics$eig_floor), compute)
}

flw_moment_method <- function(cfg) {
  method <- cfg$flw$moment_estimator
  if (is.null(method)) method <- "catoni"
  if (length(method) != 1L || !method %in% c("catoni", "huber_cv"))
    stop("FLW moment_estimator must be 'catoni' or 'huber_cv'")
  method
}

.flw_raw_uncached <- function(X, m, cfg, seed) {
  base <- .flw_factor_base(X, cfg, seed)
  mm <- if (is.character(m) && m == "GR")
    as.integer(factor_number(base$matrix, nrow(X), "GR", cfg$portfolio$max_factors,
                             eigenvalues = base$eigenvalues)) else as.integer(m)
  if (mm < 1L || mm >= ncol(X)) stop("m must be between 1 and d-1")
  vals <- base$eigenvalues[seq_len(mm)]
  vecs <- if (mm <= ncol(base$vectors))
    base$vectors[, seq_len(mm), drop = FALSE] else
    eigen_top(.training_kendall(X), mm)$vectors
  if (any(vals <= 0)) stop("FLW retained eigenvalues must be positive")
  L <- tcrossprod(sweep(vecs, 2, sqrt(vals), "*"))
  list(matrix = base$matrix, values = vals, vectors = vecs,
       residual = sym(base$matrix-L), center = base$center, m = mm,
       covariance_scale = base$covariance_scale,
       location = base$location, second_moment = base$second_moment,
       moment_diagnostics = base$moment_diagnostics)
}

.flw_raw <- function(X, m, cfg, seed) {
  # Each m still gets its own factor residual and its own PSD solve downstream.
  # No smoothing/candidate result is shared across different residual matrices.
  .flw_raw_uncached(X, m, cfg, seed)
}

flw_smoothing_parameters <- function(A, n, multiplier) {
  d <- ncol(A)
  if (length(multiplier) != 1L || !is.finite(multiplier) || multiplier <= 0)
    stop("FLW smoothing multiplier must be positive")
  # FLW's residual error rate includes the factor-estimation term d^(-1/2).
  # The robust diagonal scale is estimated only from the current training data.
  # A positive homogeneous fallback also handles indefinite toy inputs.
  diagonal_scale <- median(diag(A))
  if (!is.finite(diagonal_scale) || diagonal_scale <= 0) diagonal_scale <- max(abs(A))
  if (!is.finite(diagonal_scale) || diagonal_scale <= 0) diagonal_scale <- 1
  rate <- sqrt(log(d)/n) + 1/sqrt(d)
  list(mu = multiplier * rate * diagonal_scale, multiplier = multiplier,
       rate = rate, scale = diagonal_scale,
       rule = "multiplier * (sqrt(log(d)/n) + 1/sqrt(d)) * training residual diagonal scale")
}

regtyler_raw <- function(X, cfg) {
  d <- ncol(X)
  q <- floor(nrow(X)/2)
  D <- X[seq.int(1, 2*q, 2), , drop = FALSE] -
       X[seq.int(2, 2*q, 2), , drop = FALSE]
  rr <- sqrt(rowSums(D^2))
  if (any(rr <= 0)) stop("Zero difference in the RegTME pairs")
  Z <- D / rr
  gamma <- d/q
  # All data directions lie in span(Z'). Its orthogonal complement remains a
  # scalar ridge and never contributes to the directional denominators.
  # Keep ambient d in the update: reducing that coefficient would change TME.
  basis <- NULL
  work <- Z
  if (q < d) {
    decomp <- svd(Z, nu = q, nv = q)
    basis <- decomp$v
    work <- sweep(decomp$u, 2L, decomp$d, "*")
  }
  rule <- cfg$regtme$alpha_rule
  if (is.null(rule)) rule <- "data_contraction"
  data_bound <- contraction <- margin <- NA_real_
  if (rule == "data_contraction") {
    contraction <- cfg$regtme$contraction
    if (is.null(contraction)) contraction <- .5
    margin <- cfg$regtme$alpha_margin
    if (is.null(margin)) margin <- .1
    if (length(contraction)!=1L || !is.finite(contraction) || contraction<=0 || contraction>=1 ||
        length(margin)!=1L || !is.finite(margin) || margin<=0)
      stop("RegTME contraction must be in (0,1) and its strict margin positive")
    spectral <- if (q < d) max(decomp$d)^2 else
      max(eigen(crossprod(Z),symmetric=TRUE,only.values=TRUE)$values)
    data_bound <- (3+1/contraction)*(d/q)*spectral-1
    alpha <- max(.1,(1+margin)*data_bound)
    alpha_plugin <- "Goes Lemma 1 observed-direction contraction bound, R=1/2 by default"
  } else if (rule == "manuscript_plugin") {
    # Historical sensitivity only: a sample plug-in does not certify the
    # population spectral bound used in the original asymptotic theorem.
    Dc <- sweep(D,2L,colMeans(D)); plugin_trace <- sum(Dc^2)
    if (!is.finite(plugin_trace) || plugin_trace<=0)
      stop("RegTME sample-covariance plug-in has zero or nonfinite trace")
    gram <- if (q < d) tcrossprod(Dc) else crossprod(Dc)
    smax <- d*max(eigen(gram,symmetric=TRUE,only.values=TRUE)$values)/plugin_trace
    alpha <- max(.1,1.1*(gamma-1+smax*(1+sqrt(gamma))^2))
    alpha_plugin <- "historical trace-normalized centered sample covariance plug-in"
  } else if (rule == "original_fixed") {
    alpha <- cfg$regtme$alpha
    alpha_plugin <- "explicit fixed-alpha sensitivity"
  } else stop("Unknown RegTME alpha_rule")
  if (length(alpha)!=1L || !is.finite(alpha) || alpha<=max(0,gamma-1))
    stop("RegTME alpha violates the existence constraint")
  work_d <- ncol(work)
  ridge <- alpha/(1+alpha)
  R <- diag(ridge, work_d)
  previous_shape <- NULL
  converged <- FALSE
  for (it in seq_len(cfg$numerics$tyler_maxit)) {
    den <- quadratic_rows(work, spd_inverse(R))
    if (any(!is.finite(den) | den <= 0)) stop("Invalid RegTME denominator")
    data_component <- sym(crossprod(work / sqrt(den)) * d/(q*(1+alpha)))
    Rnew <- data_component + diag(ridge, work_d)
    # The complement is ridge*I from initialization onward. Include its norm
    # to preserve the full-dimensional stopping rule under exact reduction.
    numerator <- sum((Rnew-R)^2)
    denominator <- sum(R^2) + (d-work_d)*ridge^2
    change <- sqrt(numerator)/max(1, sqrt(denominator))
    # Accuracy is needed after removing the ridge too: a large alpha must not
    # conceal unfinished changes in the returned normalized data component.
    current_shape <- data_component/sum(diag(data_component))
    shape_change <- if (is.null(previous_shape)) Inf else
      sqrt(sum((current_shape-previous_shape)^2))/sqrt(sum(previous_shape^2))
    previous_shape <- current_shape
    R <- Rnew
    if (change < cfg$numerics$tyler_tol && shape_change < cfg$numerics$tyler_tol) {
      converged <- TRUE; break
    }
  }
  if (!converged) stop("Regularized Tyler iteration failed to converge")
  if (!is.null(basis)) data_component <- sym(basis %*% data_component %*% t(basis))
  # Store the positive data component directly; subtracting nearly equal
  # diagonal terms would lose precision at large alpha.
  list(matrix = trace_normalize(data_component),
       diagnostics = list(alpha = alpha, alpha_rule = rule,
         alpha_existence_lower_bound = max(0, gamma-1), iterations = it,
         alpha_plugin = alpha_plugin, data_contraction_lower_bound = data_bound,
         contraction = contraction, alpha_margin = margin,
         shape_iteration_change = shape_change,
         ambient_dimension = d, iteration_dimension = work_d,
         original_observations = nrow(X), effective_pairs = q, dimension_ratio = gamma,
         correction = "subtract alpha/(1+alpha) I before trace normalization",
         scope = "RegTME plus factor POET is an extension baseline"))
}

choose_ss_pilot_C <- function(X, m, cfg, seed, precision = FALSE) {
  if (identical(cfg$.tme_pilot_objective, "covariance_frobenius")) {
    if (precision) stop("Covariance pilot selection cannot be used for precision estimation")
    return(select_covariance_pilot(X, m, cfg, seed))
  }
  pc <- cfg
  pc$cv$folds <- cfg$cv$pilot_folds
  pc$cv$repeats <- cfg$cv$pilot_repeats
  pc$cv$C_grid <- cfg$cv$pilot_C_grid
  task <- if (precision) "hybrid_precision" else "hybrid_scatter"
  compute <- function() {
    result <- tune_from_data(X, "SS", task, m, pc, seed,
                             time_order = isTRUE(cfg$.time_order), internal_pilot = TRUE)
    list(C = result$C, cv = result$cv, diagnostics = result$diagnostics, fit = result)
  }
  if (!exists(".pilot_cached", mode = "function")) return(compute())
  # Exact training data and the COMPLETE selection protocol are part of the key.
  # In particular GR is not replaced by its full-data answer: inner folds may
  # select different m. Distinct validation folds cannot share a selected pilot.
  .pilot_cached("ss_selected_pilot", list(X = X, m = m, task = task,
    cv = pc$cv, numerics = pc$numerics, max_factors = pc$portfolio$max_factors,
    time_order = isTRUE(pc$.time_order), seed = seed, rng_kind = RNGkind(),
    glasso_backend = getOption("poet.glasso.backend", "auto")), compute)
}

make_pilot <- function(X, method, m, cfg, seed, task = "scatter", pilot_C = NULL) {
  X <- assert_matrix(X)
  d <- ncol(X)
  n <- nrow(X)
  diag_info <- list()
  if (method == "SS") return(ss_raw(X, m, cfg))
  if (method == "TME") {
    raw <- ss_raw(X, m, cfg)
    use_glasso <- task %in% c("precision", "hybrid_precision")
    selection <- if (is.null(pilot_C))
      choose_ss_pilot_C(X, m, cfg, seed, precision = use_glasso) else list(C = pilot_C)
    # The inner CV has already refitted this same deterministic SS pilot on
    # all of X. Reuse that full selected fit rather than rebuilding it.
    base <- if (!is.null(selection$fit)) selection$fit else fit_from_pilot(raw, selection$C,
            if (use_glasso) "hybrid_precision" else "hybrid_scatter", cfg)
    P <- base$precision
    D <- sweep(X, 2, raw$center)
    den <- quadratic_rows(D, P)
    if (any(den <= 0 | !is.finite(den))) stop("Invalid one-step Tyler denominator")
    unnormalized <- sym(crossprod(D/sqrt(den)) * d/n)
    kappa <- sum(diag(unnormalized))/d
    S <- unnormalized/kappa
    center <- raw$center
    radial <- kappa*den/d
    if (!is.null(selection$tyler_pilot)) {
      # Independent triangular-solve/Gram construction from inner selection
      # must agree with the outer explicit-inverse Tyler update.
      selected_pilot <- selection$tyler_pilot
      if (max(abs(S-selected_pilot$matrix)) >= 1e-9 ||
          max(abs(radial-selected_pilot$radial_values)) >= 1e-9 ||
          max(abs(raw$center-selected_pilot$center)) != 0)
        stop("Selected covariance pilot does not reproduce the outer Tyler update")
    }
    mm <- resolve_m(S, X, m, cfg)
    diag_info <- list(pilot_C = selection$C, pilot_cv = selection$cv,
                     pilot_kind = if (use_glasso) "GLASSO-SS" else "POET-SS inverse",
                     kappa = kappa, tyler_updates = 1L,
                     rate_note = "finite-sample pilot rate search; not literal unknown-sparsity b_n")
  } else if (method == "IPSN") {
    loc <- .training_huber(X, cfg, seed)
    K <- .training_kendall(X)
    mm <- resolve_m(K, X, m, cfg)
    # Pass K to avoid computing the same all-pairs statistic twice.
    raw <- ipsn_raw(X, mm, cfg, seed, location = loc, factor_pilot = K)
    S <- raw$matrix; center <- raw$center; radial <- raw$radial_values
    diag_info <- raw$diagnostics
    diag_info$extension <- "GLASSO, when used, is this manuscript's comparison pipeline"
  } else if (method == "FLW") {
    raw <- .flw_raw(X, m, cfg, seed)
    S <- raw$matrix; vals <- raw$values; vecs <- raw$vectors; mm <- raw$m
    algorithm <- cfg$flw$psd_algorithm
    if (is.null(algorithm)) algorithm <- "zhao_apg"
    if (algorithm == "zhao_apg") {
      multiplier <- cfg$.flw_mu_multiplier
      if (is.null(multiplier)) multiplier <- if (is.null(cfg$flw$mu_default)) 2 else cfg$flw$mu_default
      smoothing <- flw_smoothing_parameters(raw$residual, n, multiplier)
      get_flw <- function(name, fallback) if (is.null(cfg$flw[[name]])) fallback else cfg$flw[[name]]
      psd_args <- list(A = raw$residual, mu = smoothing$mu,
        epsilon = get_flw("zhao_epsilon", 1e-3), maxit = get_flw("zhao_maxit", 4000L),
        gap_fraction = get_flw("gap_fraction", 0.1),
        backtracking = get_flw("backtracking", TRUE),
        eta_initial = smoothing$mu * get_flw("eta_factor", 1),
        initial = cfg$.flw_psd_initial,
        check_every = get_flw("check_every", 1L),
        final_diagnostic = get_flw("final_diagnostic", FALSE),
        dual_strategy = get_flw("dual_strategy", "adaptive"))
      compute_projection <- function() do.call(zhao_smooth_psd, psd_args)
      projection <- if (exists(".pilot_cached", mode = "function"))
        .pilot_cached("flw_psd", psd_args, compute_projection) else compute_projection()
      projection$certificate$smoothing_rule <- smoothing
      projection$certificate$mu_selection <- if (is.null(cfg$.flw_mu_multiplier))
        "paper-rate smoothing level from training data" else "explicit smoothing multiplier"
    } else if (algorithm == "maxnorm_admm") {
      projection <- maxnorm_psd(raw$residual, cfg$numerics$psd_tol, cfg$numerics$psd_maxit)
    } else stop("Unknown FLW PSD algorithm: ", algorithm)
    residual <- projection$matrix
    # The downstream soft-threshold feasibility test requires lambda_min >
    # floor, strictly. A single floor cancels that margin at a zero diagonal
    # (and can expose tiny negative spectral-reconstruction roundoff).
    base_floor <- cfg$numerics$eig_floor * max(1, median(diag(residual)))
    eps <- 2 * base_floor
    residual <- residual + diag(eps, d)
    if (algorithm == "zhao_apg") {
      projection$certificate$bound_matrix <- "PSD solution before numerical ridge"
      projection$certificate$post_ridge_perturbation <- eps
      projection$certificate$post_ridge_smooth_gap_upper_bound <-
        projection$certificate$smooth_gap + eps
      projection$certificate$post_ridge_nonsmooth_excess_bound <-
        projection$certificate$nonsmooth_excess_bound + eps
    }
    return(list(method = method, matrix = S, values = vals, vectors = vecs,
      residual = residual, center = raw$center, m = mm, n_effective = n,
      covariance_scale = raw$covariance_scale,
      radial_values = rowSums(sweep(X, 2, raw$center)^2)/d,
      diagnostics = list(location = raw$location, second_moment = raw$second_moment,
        moment_estimation = raw$moment_diagnostics,
        psd_projection = projection[c("correction", "gap", "iterations", "certificate")],
        numerical_ridge = eps, numerical_floor_base = base_floor,
        numerical_ridge_rule = "twice the floor, leaving a strict downstream PD margin",
        moments = "FLW finite-fourth-moment guarantee does not cover t4 or t2.2",
        eigenpairs = "values: marginal Kendall covariance; vectors: spatial Kendall",
        precision_extension = "common GLASSO within the user-specified factor framework")))
  } else if (method == "SAMPLE") {
    center <- colMeans(X)
    D <- sweep(X, 2, center)
    raw_cov <- sym(crossprod(D)/n)
    covariance_scale <- sum(diag(raw_cov))/d
    S <- raw_cov/covariance_scale
    radial <- rowSums(D^2)/d
    mm <- resolve_m(S, X, m, cfg)
    diag_info <- list(covariance_scale = covariance_scale)
  } else if (method == "RegTME") {
    rt <- regtyler_raw(X, cfg)
    S <- rt$matrix; center <- spatial_median(X)
    radial <- rowSums(sweep(X, 2, center)^2)/d
    # The de-ridged shape comes from q independent differences. Its spectral
    # tail and admissible factor-count range must use q, even though the
    # location and radial scale below still use all original observations.
    mm <- if (is.character(m) && m == "GR")
      as.integer(factor_number(S, rt$diagnostics$effective_pairs, "GR",
                               cfg$portfolio$max_factors)) else as.integer(m)
    diag_info <- rt$diagnostics
  } else stop("Unknown method: ", method)
  e <- eigen_top(S, mm)
  if (any(e$values <= 0)) stop("Nonpositive leading factor eigenvalue")
  L <- tcrossprod(sweep(e$vectors, 2, sqrt(e$values), "*"))
  list(method = method, matrix = S, values = e$values, vectors = e$vectors,
       residual = sym(S-L), center = center, m = mm,
       radial_values = radial,
       covariance_scale = if (method == "SAMPLE") covariance_scale else NULL,
       n_effective = if (method == "RegTME") floor(n/2) else n,
       diagnostics = diag_info)
}

radial_scale <- function(q, multiplier, cfg) {
  # epsilon=.1 is a common moment assumption valid in every simulated scenario,
  # including t2.2. It is never inferred from the scenario label.
  eps <- cfg$huber$epsilon
  if (!is.finite(eps) || eps <= 0) stop("epsilon must be positive")
  eps <- min(eps, 2)
  scale <- max(median(q), stats::mad(q), .Machine$double.eps)
  h <- multiplier * scale * length(q)^(2/(2+eps))
  s <- huber_location(q, h)
  if (!is.finite(s) || s <= 0) stop("Invalid estimated radial mean")
  list(scale = s, threshold = h, multiplier = multiplier,
       epsilon = eps, plugin = "max(median(q),MAD(q)); scale equivariant implementation choice")
}

fit_from_pilot <- function(pilot, C, task, cfg, radial_mult = 1,
                           need_precision = TRUE, require_pd = TRUE) {
  if (!require_pd && (task != "covariance" || need_precision))
    stop("Matrix-only unconstrained fits are allowed only for covariance error evaluation")
  method <- pilot$method
  d <- nrow(pilot$matrix)
  rate <- threshold_rate(method, pilot$n_effective, d)
  L <- tcrossprod(sweep(pilot$vectors, 2, sqrt(pilot$values), "*"))
  precision_task <- task %in% c("precision", "hybrid_precision")
  if (precision_task) {
    # Preserve the original C-to-lambda calibration. The fixed diagonal
    # regularizer below is an additional precision-only input adjustment,
    # not a change to Zhao's PSD problem or the penalty search scale.
    lambda <- C*rate*median(diag(pilot$residual))
    glasso_input <- pilot$residual
    delta_info <- NULL
    delta_multiplier <- cfg$flw$precision_delta_multiplier
    if (method == "FLW" && task == "precision" && !is.null(delta_multiplier)) {
      if (length(delta_multiplier) != 1L || !is.finite(delta_multiplier) ||
          delta_multiplier <= 0) stop("FLW precision delta multiplier must be positive")
      ridge <- pilot$diagnostics$numerical_ridge
      N <- pilot$n_effective
      if (length(ridge) != 1L || !is.finite(ridge) || ridge < 0 ||
          length(N) != 1L || !is.finite(N) || N <= 0)
        stop("Missing FLW numerical ridge or training sample size")
      # Undo only the known numerical ridge when measuring Zhao's PSD scale.
      psd_diagonal_scale <- median(diag(pilot$residual)-ridge)
      delta_rate <- sqrt(log(d)/N)+1/sqrt(d)
      delta <- delta_multiplier*psd_diagonal_scale*delta_rate
      if (!is.finite(delta) || delta <= 0)
        stop("FLW precision delta requires a positive median PSD diagonal")
      diag(glasso_input) <- diag(glasso_input)+delta
      delta_info <- list(delta = delta, multiplier = delta_multiplier,
        training_n = N, psd_diagonal_scale = psd_diagonal_scale, rate = delta_rate,
        existing_numerical_ridge = ridge,
        rule = "fixed multiplier * median(diag(Zhao PSD)) * (sqrt(log(d)/N)+1/sqrt(d))",
        penalty_scale = "unchanged: C * original rate * median(diag(pilot residual))")
    }
    gf <- glasso_checked(glasso_input, lambda, cfg)
    Vu <- gf$precision
    R <- gf$covariance
    shape <- sym(L+R)
    solver <- gf[c("kkt", "iterations", "lambda", "backend", "requested_backend",
                   "fallback", "fallback_reason", "inverse_error")]
    if (!is.null(delta_info)) solver$fixed_delta <- delta_info
  } else {
    R <- soft_residual(pilot$residual, C, rate, cfg$numerics$eig_floor, require_pd)
    Vu <- if (need_precision) spd_inverse(R) else NULL
    shape <- sym(L+R)
    solver <- list()
  }
  # Cholesky solves and Woodbury represent the same inverse. CV needs only
  # logdet, quadratic forms or weights, so it does not materialize a dense
  # inverse or multiply it back into the covariance. Full returned estimates
  # still undergo the inverse-identity check. The hybrid shape-only score does
  # not need a factorization of shape; its residual PD test above is retained.
  covariance_chol <- if (require_pd && (need_precision || task != "hybrid_scatter"))
    chol(shape) else NULL
  P <- if (need_precision) sym(chol2inv(covariance_chol)) else NULL
  inverse_error <- NA_real_
  if (need_precision) {
    inverse_error <- max(abs(shape %*% P-diag(d)))
    if (!is.finite(inverse_error) || inverse_error > 1e-6)
      stop("Full precision inverse identity is numerically unresolved")
  }
  full_solver <- if (need_precision) "full-covariance Cholesky (Woodbury equivalent)" else
    if (require_pd) "Cholesky validation without explicit full inverse" else "matrix errors only; no inverse required"
  # The manuscript compares FLW/SAMPLE on the trace-d scatter scale. PSD
  # correction can change the trace after the original covariance pilot was
  # normalized. Normalize the complete reconstruction, its residual and its
  # factor eigenvalue estimates together; do not change the fitted solver
  # problem. The original pilot and solver diagnostics retain their input units.
  shape_multiplier <- 1
  values <- pilot$values
  final_normalization <- NULL
  if (method %in% c("SAMPLE", "FLW")) {
    trace_before <- sum(diag(shape))
    if (!is.finite(trace_before) || trace_before <= 0)
      stop("Invalid final FLW/SAMPLE scatter trace")
    shape_multiplier <- d/trace_before
    shape <- sym(shape*shape_multiplier)
    R <- sym(R*shape_multiplier)
    values <- values*shape_multiplier
    if (!is.null(P)) P <- sym(P/shape_multiplier)
    if (!is.null(Vu)) Vu <- sym(Vu/shape_multiplier)
    if (!is.null(covariance_chol))
      covariance_chol <- covariance_chol*sqrt(shape_multiplier)
    final_normalization <- list(
      rule = "manuscript final FLW/SAMPLE scatter trace = d",
      multiplier = shape_multiplier, trace_before = trace_before,
      trace_after = sum(diag(shape)), input_pilot_trace = sum(diag(pilot$matrix)),
      values_interpretation = "factor-pilot eigenvalue estimates rescaled with final scatter; not the final matrix eigenvalues",
      solver_units = "original input pilot units; all solver certificates refer to the unscaled problem")
    if (precision_task) {
      solver$lambda_final_scatter_units <- shape_multiplier*lambda
      solver$lambda_units <- "original input residual units"
      if (!is.null(solver$fixed_delta))
        solver$fixed_delta$delta_final_scatter_units <- shape_multiplier*solver$fixed_delta$delta
    }
  }
  s <- 1
  scale_info <- NULL
  if (task == "covariance") {
    if (method %in% c("SAMPLE", "FLW")) {
      # Retain the original native covariance estimator: rescaling scatter
      # must be compensated by its scalar, not erase physical return units.
      s <- pilot$covariance_scale/shape_multiplier
      scale_info <- list(scale = s,
        rule = "native covariance-pilot trace / d, compensated for final scatter normalization",
        native_pilot_scale = pilot$covariance_scale,
        final_scatter_multiplier = shape_multiplier)
    } else {
      scale_info <- radial_scale(pilot$radial_values, radial_mult, cfg)
      s <- scale_info$scale
    }
  }
  residual_pd <- if (require_pd) TRUE else tryCatch({chol(R); TRUE}, error = function(e) FALSE)
  covariance_pd <- if (require_pd) TRUE else tryCatch({chol(shape); TRUE}, error = function(e) FALSE)
  list(method = method, task = task, shape = shape, covariance = sym(s*shape),
       covariance_chol = if (is.null(covariance_chol)) NULL else sqrt(s)*covariance_chol,
       precision = if (is.null(P)) NULL else sym(P/s), residual = sym(s*R),
       residual_precision = if (is.null(Vu)) NULL else sym(Vu/s),
       values = values, vectors = pilot$vectors, center = pilot$center,
       C = C, radial_mult = radial_mult, pilot = pilot$matrix,
       m = pilot$m, diagnostics = c(pilot$diagnostics,
                    list(scale = s, scale_info = scale_info, solver = solver,
                         final_normalization = final_normalization,
                         rate = rate, C = C,
                         full_precision_solver = full_solver,
                         residual_positive_definite = residual_pd,
                         covariance_positive_definite = covariance_pd,
                         positive_definite_required = require_pd,
                         explicit_precision_required = need_precision,
                         woodbury_identity_error = NA_real_,
                         full_inverse_error = inverse_error)))
}

fit_model <- function(X, method, task = "scatter", m = 3L, C = 1,
                      cfg = default_config(), seed = 1L, pilot_C = NULL,
                      radial_mult = 1, need_precision = TRUE, require_pd = TRUE) {
  pilot <- make_pilot(X, method, m, cfg, seed, task, pilot_C)
  fit_from_pilot(pilot, C, task, cfg, radial_mult, need_precision, require_pd)
}
