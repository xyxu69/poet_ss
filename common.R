# Shared R implementation for all five paper experiment entries.
# This file defines functions and initializes process-local caches only.
# It does not start fitting, read historical estimates, or require a source tree.
.paper_common_file <- local({
  paths <- lapply(sys.frames(), function(frame) frame$ofile)
  paths <- unlist(Filter(Negate(is.null), paths), use.names = FALSE)
  paths <- paths[basename(paths) == "common.R"]
  if (!length(paths)) stop("Load this file with source('/path/to/common.R').")
  normalizePath(tail(paths, 1L), winslash = "/", mustWork = TRUE)
})
.code2_root <- dirname(.paper_common_file)
.simulation_module_root <- .code2_root

.paper_code_files <- function(root = .code2_root) {
  files <- file.path(root, c("common.R", "scatter.R", "covariance.R", "precision.R", "factor.R", "empirical.R"))
  if (any(!file.exists(files))) stop("The six-file code distribution is incomplete.")
  files
}

implementation_fingerprint <- function() {
  # A real identity for this distribution; never imitate the old module hashes.
  unname(tools::md5sum(.paper_common_file))
}


# ----- config.R -----

# Independent R reproduction, based on manuscript and primary papers only.
default_config <- function() {
  list(
    version = "code2-literature-audited-20261124",
    cv = list(folds = 5L, repeats = 2L,
              C_grid = 2^seq(-4, 3, length.out = 15), max_expand = 3L,
              local_refine_points = 2L,
              pilot_folds = 5L, pilot_repeats = 1L,
              pilot_C_grid = 2^seq(-4, 3, length.out = 10),
              score_aggregation = "mean", portfolio_gap = 5L),
    huber = list(folds = 5L, repeats = 1L,
                 multipliers = c(0.5, 1, 1.5), epsilon = 0.1,
                 radial_multipliers = c(0.25, 0.5, 1, 2, 4)),
    numerics = list(eig_floor = 1e-8, glasso_thr = 1e-7,
                    glasso_kkt_tol = 5e-5, glasso_maxit = 10000L,
                    psd_tol = 2e-5, psd_maxit = 4000L,
                    tyler_tol = 1e-7, tyler_maxit = 2000L),
    flw = list(moment_estimator = "catoni", catoni_variance_multiplier = 3,
               psd_algorithm = "zhao_apg", mu_selection = "paper_rate",
               mu_multipliers = c(0.5, 2, 8),
               mu_default = 2, zhao_epsilon = 1e-3, gap_fraction = 0.1,
               zhao_maxit = 4000L,
               backtracking = TRUE, eta_factor = 1, check_every = 1L,
               final_diagnostic = FALSE, dual_strategy = "adaptive",
               warm_start = TRUE),
    simulation = list(n = 250L, d = 500L, m = 3L, reps = 100L,
                      factor_dims = c(200L, 300L, 400L, 500L),
                      factor_reps = 1000L, factor_max = 5L,
                      master_seed = 20261123L, save_data = TRUE,
                      fixed_C = list(TME = 0.8, IPSN = 1, FLW = 1, SAMPLE = 1),
                      penalty_C = c(0.0625, 0.125, 0.25, 0.5, 1, 2, 4)),
    portfolio = list(train_months = 120L, start = "2005-01-01",
                     end = "2023-12-31", max_factors = 10L,
                     factor_settings = c("GR", "1", "2", "3"),
                     missing_policy = "error", weight_policy = "constant", return_type = "raw",
                     hac_kernel = "Bartlett", hac_bandwidth = NULL),
    regtme = list(alpha_rule = "data_contraction", contraction = 0.5,
                  alpha_margin = 0.1, alpha = 10),
    methods = c("TME", "IPSN", "FLW", "SAMPLE", "RegTME", "SS"))
}

flw_mu_selection_mode <- function(cfg) {
  mode <- cfg$flw$mu_selection
  if (is.null(mode)) mode <- "paper_rate"
  if (!is.character(mode) || length(mode) != 1L || is.na(mode) ||
      !mode %in% c("paper_rate", "joint_cv"))
    stop("FLW mu_selection must be 'paper_rate' or 'joint_cv'")
  mode
}

merge_config <- function(base, updates) {
  for (nm in names(updates)) {
    if (is.list(updates[[nm]]) && is.list(base[[nm]]))
      base[[nm]] <- merge_config(base[[nm]], updates[[nm]])
    else base[[nm]] <- updates[[nm]]
  }
  base
}

read_config <- function(path = NULL) {
  cfg <- default_config()
  if (!is.null(path)) {
    if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite")
    cfg <- merge_config(cfg, jsonlite::fromJSON(path, simplifyVector = TRUE))
  }
  cfg
}

smoke_config <- function() {
  cfg <- default_config()
  cfg$cv <- modifyList(cfg$cv, list(folds = 2L, repeats = 1L,
                    C_grid = c(0.25, 1, 4), max_expand = 2L,
                    pilot_folds = 2L, pilot_repeats = 1L,
                    pilot_C_grid = c(0.25, 1, 4)))
  cfg$huber$folds <- 2L
  cfg$simulation <- modifyList(cfg$simulation, list(n = 60L, d = 24L,
           reps = 1L, factor_dims = c(20L, 24L), factor_reps = 2L,
           penalty_C = c(0.25, 1, 4), save_estimates = TRUE))
  cfg
}


# ----- numerics.R -----

sym <- function(A) (A + t(A)) / 2

assert_matrix <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  if (length(dim(X)) != 2L || nrow(X) < 4L || ncol(X) < 2L ||
      any(!is.finite(X))) stop("X must be a finite n by d matrix (n>=4,d>=2)")
  X
}

spd_logdet <- function(A) 2 * sum(log(diag(chol(sym(A)))))
spd_inverse <- function(A) sym(chol2inv(chol(sym(A))))
psd_project <- function(A, floor = 0, with_complement = FALSE) {
  A <- sym(A)
  e <- eigen(A, symmetric = TRUE)
  below <- e$values < floor
  if (!any(below)) {
    if (with_complement)
      return(list(matrix = A, complement = matrix(0,nrow(A),ncol(A))))
    return(A)
  }
  # Both expressions are the same spectral projection.  Reconstruct through
  # whichever eigenspace has fewer columns, avoiding a dense rank-d product.
  if (sum(below) <= sum(!below)) {
    Q <- sweep(e$vectors[, below, drop = FALSE], 2,
               sqrt(floor-e$values[below]), "*")
    complement <- sym(tcrossprod(Q))
    out <- sym(A + complement)
    if (with_complement) return(list(matrix = out, complement = complement))
    return(out)
  }
  Q <- sweep(e$vectors[, !below, drop = FALSE], 2,
             sqrt(e$values[!below]-floor), "*")
  out <- tcrossprod(Q)
  diag(out) <- diag(out) + floor
  out <- sym(out)
  if (with_complement) {
    # Needed only at certificate checks; use the already computed eigenpairs
    # to obtain the PSD negative part without cancellation in out-A.
    Qneg <- sweep(e$vectors[,below,drop=FALSE],2,
                  sqrt(floor-e$values[below]),"*")
    return(list(matrix = out, complement = sym(tcrossprod(Qneg))))
  }
  out
}

trace_normalize <- function(A) {
  tr <- sum(diag(A))
  if (!is.finite(tr) || tr <= 0) stop("Nonpositive matrix trace")
  sym(A * nrow(A) / tr)
}

eigen_top <- function(A, m) {
  e <- eigen(sym(A), symmetric = TRUE)
  m <- as.integer(m)
  if (m < 1L || m >= nrow(A)) stop("m must be between 1 and d-1")
  list(values = e$values[seq_len(m)], vectors = e$vectors[, seq_len(m), drop = FALSE],
       all_values = e$values)
}

factor_number <- function(S, n, selector = "GR", max_factors = 10L, eigenvalues = NULL) {
  # Ahn--Horenstein: V_j sums j+1,...,min(n,d). Do not discard a positive
  # smallest eigenvalue when n>d; centering does not force that eigenvalue zero.
  ev <- if (is.null(eigenvalues)) eigen(sym(S), symmetric = TRUE, only.values = TRUE)$values else {
    supplied <- as.numeric(eigenvalues)
    if (length(supplied) != nrow(S) || any(!is.finite(supplied)) ||
        is.unsorted(-supplied)) stop("Invalid supplied factor eigenspectrum")
    supplied
  }
  ev <- pmax(ev, 0)
  r <- min(n, length(ev))
  M <- min(as.integer(max_factors), r - 2L)
  if (M < 1L) stop("Too few observations for factor selection")
  if (selector == "ER") scores <- ev[seq_len(M)] / pmax(ev[2:(M+1L)], .Machine$double.eps)
  else if (selector == "GR") {
    # Ahn--Horenstein: log(V_{j-1}/V_j)/log(V_j/V_{j+1}).
    # In log1p form the denominators are V_j and V_{j+1}, respectively.
    # The manuscript's displayed V_{j-1}, V_j denominators are shifted.
    V <- vapply(0:(M+1L), function(j) sum(ev[(j+1L):r]), numeric(1))
    scores <- log1p(ev[seq_len(M)] / pmax(V[2:(M+1L)], .Machine$double.eps)) /
      pmax(log1p(ev[2:(M+1L)] / pmax(V[3:(M+2L)], .Machine$double.eps)), .Machine$double.eps)
  } else stop("selector must be ER or GR")
  ans <- which.max(scores)
  attr(ans, "scores") <- scores
  ans
}

spatial_median <- function(X, tol = 1e-8, maxit = 3000L) {
  # Modified Weiszfeld iteration also handles coincidence with a sample point.
  X <- assert_matrix(X)
  a <- apply(X, 2, median)
  scale <- max(sqrt(mean(rowSums(sweep(X, 2, a)^2))), .Machine$double.eps)
  for (it in seq_len(maxit)) {
    D <- sweep(X, 2, a)
    rr <- sqrt(rowSums(D^2))
    nz <- rr > tol * scale * 1e-3
    if (!any(nz)) return(a)
    w <- 1 / rr[nz]
    b <- colSums(X[nz, , drop = FALSE] * w) / sum(w)
    if (any(!nz)) {
      r <- sqrt(sum(colSums(D[nz, , drop = FALSE] / rr[nz])^2))
      eta <- min(1, sum(!nz) / max(r, .Machine$double.eps))
      b <- (1-eta) * b + eta * a
    }
    if (sqrt(sum((b-a)^2)) <= tol * scale) return(b)
    a <- b
  }
  stop("Spatial median failed to converge")
}

spatial_sign <- function(X, center) {
  D <- sweep(X, 2, center)
  rr <- sqrt(rowSums(D^2))
  if (any(rr <= .Machine$double.eps)) stop("Zero centered radius in spatial signs")
  sqrt(ncol(X)) * D / rr
}

woodbury_precision <- function(Vu, values, vectors) {
  if (any(values <= 0)) stop("Nonpositive retained factor eigenvalues")
  A <- Vu %*% vectors
  middle <- diag(1 / values, length(values)) + crossprod(vectors, A)
  sym(Vu - A %*% spd_inverse(middle) %*% t(A))
}

soft_residual <- function(R, C, rate, floor = 1e-8, require_pd = TRUE) {
  dj <- diag(R)
  if (any(dj <= 0)) stop("Nonpositive residual diagonal")
  thresholds <- C * rate * sqrt(outer(dj, dj))
  out <- sign(R) * pmax(abs(R)-thresholds, 0)
  diag(out) <- dj
  out <- sym(out)
  # Reject genuinely indefinite candidates instead of silently repairing them.
  # lambda_min(out)>eps iff out-eps*I is SPD. Cholesky tests the same
  # mathematical feasibility condition without computing every eigenvalue.
  if (require_pd) {
    eps <- floor * max(1, median(dj))
    checked <- out
    diag(checked) <- diag(checked) - eps
    feasible <- tryCatch({chol(checked); TRUE}, error = function(e) FALSE)
    if (!feasible) stop("Thresholded residual is not positive definite")
  }
  out
}

project_l1_ball <- function(x, radius = 1) {
  if (!is.finite(radius) || radius < 0 || any(!is.finite(x)))
    stop("l1 projection requires finite inputs and a nonnegative radius")
  if (radius == 0) return(x * 0)
  a <- abs(x)
  total <- sum(a)
  if (total <= radius) return(x)
  # Solve sum(pmax(abs(x)-theta,0)) = radius.  Starting with every index,
  # the threshold increases monotonically, so a removed index never returns.
  # This is the exact same soft-threshold projection as the sorting formula.
  u <- a
  theta <- (total-radius) / length(u)
  repeat {
    active <- u > theta
    if (all(active)) break
    if (!any(active)) {
      # If radius is far below machine precision relative to the entries,
      # subtraction can round theta to the maximum.  Resolve the tied maxima
      # directly instead of dividing by an empty active set.
      peaks <- a == max(a)
      return(sign(x) * ifelse(peaks, radius/sum(peaks), 0))
    }
    u <- u[active]
    theta <- (sum(u)-radius) / length(u)
  }
  sign(x) * pmax(a-theta, 0)
}

maxnorm_psd <- function(A, tol = 2e-5, maxit = 4000L,
                        keep_certificate = FALSE) {
  # FLW Sec.2.5: solve min_{X >= 0} ||X-A||_max, not spectral clipping.
  # Over-relaxed ADMM is Boyd et al. (2011), Sec.3.4.3, alpha in (0,2).
  # rho controls the numerical solver only; it is not a statistical threshold.
  # Both old tolerances (normalized gap and primal/dual residuals) are retained.
  if (!is.matrix(A) || nrow(A) != ncol(A) || any(!is.finite(A)) ||
      !is.finite(tol) || tol <= 0 || !is.finite(maxit) || maxit < 1)
    stop("Invalid max-norm PSD projection arguments")
  A <- sym(A)
  d <- nrow(A)
  sc <- max(max(abs(A)), 1e-12)
  B <- A / sc
  if (min(eigen(B, symmetric = TRUE, only.values = TRUE)$values) >= -1e-12) {
    out <- psd_project(A)
    correction <- max(abs(out-A))
    ans <- list(matrix = out, correction = correction, gap = correction,
      iterations = 0L, certificate = list(scale = sc,
        primal_bound = correction, dual_bound = 0,
        normalized_gap = correction/sc, primal_residual = 0,
        dual_residual = 0, stationarity_residual = 0,
        dual_l1_norm = 0, rho = NA_real_,
        dual_source = "zero dual",
        phase = "PSD input",
        algorithm = "PSD input", normalized_tolerance = tol))
    if (keep_certificate) ans$dual_certificate <- matrix(0, d, d)
    if (correction/sc <= tol) return(ans)
  }
  # The infinity-norm subgradient has total l1 norm at most one; scaling rho
  # with dimension avoids the very long initial transient of rho=1 at d=500.
  rho <- 1 / d
  alpha <- 1.8
  Y <- B
  U <- matrix(0, d, d)
  best_lower <- 0
  best_Z <- matrix(0, d, d)
  best_source <- "zero dual"
  base_rho <- rho
  for (it in seq_len(as.integer(maxit))) {
    # A predeclared finite continuation: balance for 100 maps, then use four
    # bounded lower-penalty phases to improve the dual bound, restoring the
    # saved penalty between phases. Every change preserves rho*U.
    # This uses neither simulation truth nor validation data, and does not
    # add any maps beyond maxit. After map 1600 this is fixed-rho ADMM.
    if (it %in% c(101L,801L,1101L,1401L)) {
      base_rho <- rho
      rho <- base_rho/8
      U <- U*8
    } else if (it %in% c(301L,1001L,1301L,1601L)) {
      rho <- base_rho
      U <- U/8
    }
    phase <- if (it <= 100L) "initial residual balancing" else
      if (it <= 300L || (it >= 801L && it <= 1000L) ||
          (it >= 1101L && it <= 1300L) || (it >= 1401L && it <= 1600L))
        "lower-penalty dual polishing" else "restored fixed penalty"
    prox_input <- Y-U
    certificate_check <- it %% 10L == 0L || it == as.integer(maxit)
    projection <- psd_project(prox_input,with_complement=certificate_check)
    X <- if (certificate_check) projection$matrix else projection
    oldY <- Y
    relaxed_X <- alpha*X + (1-alpha)*oldY
    V <- relaxed_X + U - B
    Y <- B + V - matrix(project_l1_ball(as.vector(V), 1/rho), d)
    U <- U + relaxed_X - Y
    if (certificate_check) {
      # The dual is max -<Z,B> subject to Z PSD and ||Z||_1 <= 1.
      # Projecting and rescaling gives a feasible lower bound at every check.
      Z <- psd_project(rho * U)
      zn <- sum(abs(Z))
      # A nonzero PSD ray with a positive objective attains its best feasible
      # lower bound at l1 norm one; scaling UP when zn<1 is also feasible.
      Z <- Z / if (is.finite(zn) && zn > 0 && -sum(Z*B) > 0) zn else max(1,zn)
      primal <- max(abs(X-B))
      lower <- -sum(Z*B)
      dual_source <- "projected ADMM multiplier"
      # Projection geometry also gives X-(Y_old-U_old) PSD, complementary
      # to X.  Its rescaled l1-feasible version is a second valid dual point.
      # The better of two feasible bounds can only tighten the certificate.
      Zx <- rho*projection$complement
      zn <- sum(abs(Zx))
      Zx <- Zx / if (is.finite(zn) && zn > 0 && -sum(Zx*B) > 0) zn else max(1,zn)
      lower_x <- -sum(Zx*B)
      if (lower_x > lower) {
        Z <- Zx
        lower <- lower_x
        dual_source <- "X-projection normal"
      }
      # A dual point feasible at any earlier check remains feasible for this
      # same B.  Keep its best lower bound; the primal and all residual checks
      # below always concern the current X, not an earlier primal iterate.
      if (lower > best_lower) {
        best_lower <- lower
        best_Z <- Z
        best_source <- dual_source
      }
      Z <- best_Z
      lower <- best_lower
      dual_source <- best_source
      gap <- primal-lower
      pr <- sqrt(sum((X-Y)^2))
      dr <- rho*sqrt(sum((Y-oldY)^2))
      # For relaxed ADMM also check the exact discrepancy between the
      # X-subproblem multiplier and the current multiplier rho*U.
      stationarity <- rho*sqrt(sum(((1-alpha)*(X-Y) +
                                     (2-alpha)*(Y-oldY))^2))
      roundoff <- 64*.Machine$double.eps*max(1, abs(lower), primal)
      if (gap >= -roundoff && gap <= tol && pr <= tol*d && dr <= tol*d &&
          stationarity <= tol*d) {
        ans <- list(matrix = sym(X*sc), correction = primal*sc,
          gap = max(0, gap)*sc, iterations = it,
          certificate = list(scale = sc, primal_bound = primal*sc,
            dual_bound = lower*sc, normalized_gap = max(0, gap),
            primal_residual = pr, dual_residual = dr,
            stationarity_residual = stationarity,
            dual_l1_norm = sum(abs(Z)), rho = rho,
            dual_source = dual_source,
            phase = phase,
            continuation = list(initial_maps = 100L, lower_penalty_maps = 200L,
              penalty_divisor = 8, map_budget = as.integer(maxit),
              lower_penalty_starts = c(101L,801L,1101L,1401L),
              restored_penalty_starts = c(301L,1001L,1301L,1601L)),
            algorithm = "over-relaxed ADMM with finite penalty continuation (alpha=1.8)",
            normalized_tolerance = tol))
        if (keep_certificate) ans$dual_certificate <- Z
        return(ans)
      }
      # Both the balancing and continuation phases are finite; the remainder
      # is fixed-rho over-relaxed ADMM.  Rescale U whenever rho changes.
      if (it <= 100L) {
        if (pr > 10*dr && rho < 1e8) { rho <- rho*2; U <- U/2 }
        else if (dr > 10*pr && rho > 1e-8) { rho <- rho/2; U <- U*2 }
      }
    }
  }
  stop("FLW max-norm PSD projection did not reach its primal-dual tolerance")
}

glasso_checked <- function(S, lambda, cfg,
                           backend = getOption("poet.glasso.backend", "auto")) {
  backend <- match.arg(backend, c("auto", "glassoFast", "glasso"))
  if (length(lambda) != 1L || !is.finite(lambda) || lambda <= 0)
    stop("lambda must be positive")
  if (!is.matrix(S) || nrow(S) != ncol(S) || any(!is.finite(S)))
    stop("GLASSO input must be a finite square matrix")
  S <- sym(S)
  d <- nrow(S)
  off <- row(S) != col(S)
  # Both backends solve precisely the same off-diagonal-only objective.
  # A cold start avoids path-dependent warm-start convergence problems.
  run_backend <- function(which) {
    if (!requireNamespace(which, quietly = TRUE))
      stop("Package ", which, " is unavailable")
    if (which == "glassoFast") {
      rho <- matrix(lambda, d, d)
      diag(rho) <- 0
      fit <- glassoFast::glassoFast(S, rho = rho,
        thr = cfg$numerics$glasso_thr, maxIt = cfg$numerics$glasso_maxit,
        start = "cold")
    } else {
      fit <- glasso::glasso(S, rho = lambda, penalize.diagonal = FALSE,
        thr = cfg$numerics$glasso_thr, maxit = cfg$numerics$glasso_maxit,
        start = "cold")
    }
    if (!is.null(fit$errflag) && fit$errflag != 0L) stop("GLASSO returned an error")
    if (!is.matrix(fit$wi) || !identical(dim(fit$wi), dim(S)) ||
        any(!is.finite(fit$wi))) stop("GLASSO precision is invalid")
    Theta <- sym(fit$wi)
    # Cholesky enforces SPD. Recompute the covariance from Theta; a backend's
    # supplied covariance may be an inaccurate inverse even at convergence.
    W <- spd_inverse(Theta)
    inverse_error <- max(abs(W %*% Theta-diag(d)))
    if (!is.finite(inverse_error) || inverse_error > 1e-6)
      stop("GLASSO inverse identity is numerically unresolved")
    G <- S-W
    active <- off & abs(Theta) > 1e-7
    inactive <- off & !active
    residual <- max(c(abs(diag(G)),
      abs(G[active] + lambda*sign(Theta[active])),
      pmax(abs(G[inactive])-lambda, 0)))
    if (!is.finite(residual) || residual > cfg$numerics$glasso_kkt_tol * max(1, max(abs(S))))
      stop(sprintf("GLASSO KKT residual %.4g exceeds tolerance", residual))
    list(precision = Theta, covariance = W, kkt = residual,
         iterations = fit$niter, lambda = lambda, backend = which,
         inverse_error = inverse_error)
  }
  # Stock glasso remains a checked fallback when the accelerated package is
  # absent, errors, or fails any SPD/inverse/KKT certificate. Its failure is
  # never accepted or turned into a score; both reasons are retained.
  candidates <- if (backend == "glasso") "glasso" else c("glassoFast", "glasso")
  errors <- character()
  for (which in candidates) {
    result <- tryCatch(run_backend(which), error = identity)
    if (!inherits(result, "error")) {
      result$requested_backend <- backend
      result$fallback <- length(errors) > 0L
      result$fallback_reason <- paste(errors, collapse = "; ")
      return(result)
    }
    errors <- c(errors, paste0(which, ": ", conditionMessage(result)))
  }
  stop("GLASSO solvers failed: ", paste(errors, collapse = "; "))
}

quadratic_rows <- function(X, A) rowSums((X %*% A) * X)
gmv_weights <- function(precision) {
  z <- rowSums(precision)
  den <- sum(z)
  if (!is.finite(den) || den <= 0) stop("Invalid GMV denominator")
  z / den
}


# ----- zhao_psd.R -----

# Zhao, Roeder and Liu (2014), JCGS 23(4), Secs. 3.3--3.4.
# Independent R implementation. mu is explicit and has the same units as A.
# This solves the SMOOTHED problem (3.10), not the nonsmooth problem (3.4).

zhao_sym <- function(A) (A + t(A))/2

zhao_l1_project <- function(x, radius = 1) {
  if (length(radius) != 1L || !is.finite(radius) || radius < 0 ||
      any(!is.finite(x))) stop("Invalid l1 projection input")
  if (radius == 0) return(x*0)
  a <- abs(x)
  total <- sum(a)
  if (total <= radius) return(x)
  # Active-set solution of sum(max(abs(x)-gamma,0))=radius.
  u <- a
  gamma <- (total-radius)/length(u)
  repeat {
    keep <- u > gamma
    if (all(keep)) break
    if (!any(keep)) {
      peaks <- a == max(a)
      return(sign(x)*ifelse(peaks,radius/sum(peaks),0))
    }
    u <- u[keep]
    gamma <- (sum(u)-radius)/length(u)
  }
  ans <- sign(x)*pmax(a-gamma,0)
  # Compensate only positive roundoff in the feasibility constraint.
  mass <- sum(abs(ans))
  if (mass > radius) ans <- ans*(radius/mass)
  ans
}

.zhao_psd_from_eigen <- function(A, ee, complement = FALSE) {
  neg <- ee$values < 0
  if (!any(neg)) {
    if (complement) return(list(matrix=A,negative=matrix(0,nrow(A),ncol(A))))
    return(A)
  }
  if (sum(neg) <= sum(!neg)) {
    Q <- sweep(ee$vectors[,neg,drop=FALSE],2,sqrt(-ee$values[neg]),"*")
    correction <- zhao_sym(tcrossprod(Q))
    out <- zhao_sym(A+correction)
    if (complement) return(list(matrix=out,negative=correction))
    return(out)
  }
  Q <- sweep(ee$vectors[,!neg,drop=FALSE],2,sqrt(ee$values[!neg]),"*")
  out <- zhao_sym(tcrossprod(Q))
  if (complement) {
    Qn <- sweep(ee$vectors[,neg,drop=FALSE],2,sqrt(-ee$values[neg]),"*")
    return(list(matrix=out,negative=zhao_sym(tcrossprod(Qn))))
  }
  out
}

zhao_psd_project <- function(A, complement = FALSE) {
  A <- zhao_sym(A)
  .zhao_psd_from_eigen(A, eigen(A,symmetric=TRUE), complement)
}

zhao_smooth_value <- function(D, mu, gradient = FALSE) {
  U <- matrix(zhao_l1_project(as.vector(D/mu)),nrow(D),ncol(D))
  ans <- sum(U*D) - (mu/2)*sum(U*U)
  if (gradient) list(value=ans,dual=U) else ans
}

zhao_smooth_psd <- function(A, mu, epsilon = 1e-3, maxit = 4000L,
                            keep_trace = FALSE, keep_certificate = FALSE,
                            initial = NULL, eta_initial = NULL,
                            backtracking = FALSE, shrinkage = 0.5,
                            check_every = 1L, dual_check_every = 10L,
                            progress = NULL,
                            fail_on_nonconvergence = TRUE, gap_fraction = NULL,
                            dual_strategy = c("adaptive", "cadence", "none"),
                            final_diagnostic = FALSE) {
  dual_strategy <- match.arg(dual_strategy)
  if (is.null(gap_fraction)) gap_fraction <- epsilon
  if (!is.matrix(A) || nrow(A) != ncol(A) || nrow(A) < 1L ||
      any(!is.finite(A)) || length(mu) != 1L || !is.finite(mu) || mu <= 0 ||
      length(epsilon) != 1L || !is.finite(epsilon) || epsilon <= 0 ||
      length(gap_fraction) != 1L || !is.finite(gap_fraction) || gap_fraction <= 0 ||
      length(maxit) != 1L || !is.finite(maxit) || maxit < 1 ||
      maxit != as.integer(maxit) || length(check_every) != 1L ||
      !is.finite(check_every) || check_every < 1 ||
      check_every != as.integer(check_every) ||
      length(dual_check_every) != 1L || !is.finite(dual_check_every) ||
      dual_check_every < 1 || dual_check_every != as.integer(dual_check_every) ||
      !is.logical(final_diagnostic) || length(final_diagnostic) != 1L ||
      is.na(final_diagnostic) ||
      !is.finite(shrinkage) || shrinkage <= 0 || shrinkage >= 1)
    stop("Invalid Zhao smooth PSD solver arguments")
  if (!is.null(progress) && !is.function(progress))
    stop("progress must be NULL or a function")
  A <- zhao_sym(A)
  d <- nrow(A)
  sc <- max(abs(A))
  # Numerical normalization only: homogeneous f_mu(sc*D)=sc*f_(mu/sc)(D).
  # The absolute smoothing error bound in original units remains mu/2.
  if (sc == 0) sc <- mu
  B <- A/sc
  mun <- mu/sc
  if (!is.finite(mun) || mun <= 0) stop("Unrepresentable relative smoothing")
  if (is.null(initial)) S <- zhao_psd_project(B) else {
    if (!is.matrix(initial) || !identical(dim(initial),dim(A)) ||
        any(!is.finite(initial))) stop("Invalid PSD initial matrix")
    S <- zhao_sym(initial/sc)
    # One full decomposition validates the supplied initial point and also
    # supplies any roundoff-scale negative directions that need clipping.
    ee_initial <- eigen(S,symmetric=TRUE)
    mineig <- min(ee_initial$values)
    if (mineig < -1e-10*max(1,max(abs(S)))) stop("Initial matrix is not PSD")
    S <- .zhao_psd_from_eigen(S, ee_initial)
  }
  W <- S
  eta <- if (is.null(eta_initial)) mun else eta_initial/sc
  if (length(eta) != 1L || !is.finite(eta) || eta <= 0)
    stop("Invalid initial step size")
  if (!backtracking && eta > mun*(1+1e-14))
    stop("A step larger than mu requires backtracking")
  eta <- max(eta,mun)
  oldval <- zhao_smooth_value(B-S,mun)
  bestlower <- 0
  bestZ <- matrix(0,d,d)
  bestsource <- "zero dual"
  bestX <- S
  bestupper <- oldval
  best_primal_source <- "initial PSD matrix"
  paper_stop <- NA_integer_
  trace <- vector("list",if (keep_trace) maxit else 0L)
  initial_roundoff <- 256*.Machine$double.eps*max(1, abs(bestupper))
  if (!is.finite(bestupper) || bestupper < -initial_roundoff)
    stop("Invalid initial smooth objective bound")
  bestupper <- max(0, bestupper)
  # Zero is a feasible dual. An already accurate PSD initial point therefore
  # has a genuine global certificate; no heuristic correction-size skip.
  converged <- bestupper <= gap_fraction*mun
  total_projections <- 1L
  auxiliary_projections <- 0L
  final_projections <- 0L
  last_auxiliary_iteration <- NA_integer_
  total_backtracks <- 0L
  lastdelta <- Inf
  pg_norm <- NA_real_
  # Solve the one-dimensional concave quadratic on a PSD dual ray. A smooth
  # objective may have ||Z||_1<1 at the optimum, unlike a nonsmooth max norm.
  ray_certificate <- function(Z) {
    mass <- sum(abs(Z))
    if (!is.finite(mass) || mass <= 0)
      return(list(lower=0,Z=matrix(0,d,d)))
    Z <- Z/mass
    mass <- sum(abs(Z))
    if (mass > 1) Z <- Z/mass
    linear <- -sum(B*Z)
    square <- sum(Z*Z)
    ray_scale <- if (linear > 0 && square > 0)
      min(1,linear/(mun*square)) else 0
    Z <- Z*ray_scale
    list(lower=-sum(B*Z)-(mun/2)*sum(Z*Z),Z=Z)
  }
  it <- 0L
  for (iteration in if (converged) integer(0L) else seq_len(as.integer(maxit))) {
    it <- iteration
    theta <- 2/(it+1)
    M <- (1-theta)*S + theta*W
    atM <- zhao_smooth_value(B-M,mun,gradient=TRUE)
    G <- -atM$dual
    tries <- 0L
    repeat {
      V <- W-(eta/theta)*G
      projection <- zhao_psd_project(V,complement=TRUE)
      total_projections <- total_projections+1L
      Wnew <- projection$matrix
      Snew <- zhao_sym((1-theta)*S+theta*Wnew)
      val <- zhao_smooth_value(B-Snew,mun)
      # Standard smooth quadratic majorant at M.  Its coefficient is 1/(2eta),
      # not the internally inconsistent printed Q in equation (3.15).
      delta <- Snew-M
      rhs <- atM$value + sum(G*delta) + sum(delta*delta)/(2*eta)
      slack <- 32*.Machine$double.eps*max(1,abs(val),abs(rhs))
      if (!backtracking || val <= rhs+slack || eta <= mun*(1+1e-14)) break
      eta <- max(mun,eta*shrinkage)
      tries <- tries+1L
      if (tries > 200L) stop("Zhao backtracking did not terminate")
    }
    total_backtracks <- total_backtracks+tries
    # Projection optimality gives Z=(theta/eta)*(Wnew-V) PSD.  It is therefore
    # a feasible smooth dual ray after imposing ||Z||_1<=1. Optimize its scalar
    # length on that ray to obtain a genuine lower bound for (3.10).
    ray <- ray_certificate((theta/eta)*projection$negative)
    if (is.finite(ray$lower) && ray$lower > bestlower) {
        bestlower <- ray$lower
        bestZ <- ray$Z
        bestsource <- "PSD proximal normal ray"
    }
    if (val < bestupper) {
      bestupper <- val; bestX <- Snew; best_primal_source <- "accelerated S iterate"
    }
    lastdelta <- abs(val-oldval)
    paper_met <- lastdelta <= epsilon*mun
    if (is.na(paper_stop) && paper_met) paper_stop <- it
    # The proximal normal above already provides a valid dual ray with no
    # further spectral decomposition. Ask for a stronger auxiliary ray only
    # while the gap budget is unmet. Adaptive mode waits for the paper's
    # change criterion, then spaces such checks by dual_check_every iterations.
    gap_unmet <- bestupper-bestlower > gap_fraction*mun
    cadence_due <- it %% dual_check_every == 0L
    adaptive_due <- paper_met && (is.na(last_auxiliary_iteration) ||
      it-last_auxiliary_iteration >= dual_check_every)
    auxiliary_due <- gap_unmet && dual_strategy != "none" &&
      (it == maxit || if (dual_strategy == "cadence") cadence_due else adaptive_due)
    if (auxiliary_due) {
      Wval <- zhao_smooth_value(B-Wnew,mun)
      if (Wval < bestupper) {
        bestupper <- Wval;bestX <- Wnew;best_primal_source <- "PSD proximal W iterate"
      }
      # The optimum gradient belongs to the PSD normal cone. Projecting a
      # current gradient and scaling on its PSD ray supplies an independent
      # valid dual point; it does not change any primal APG iterate.
      if (bestupper-bestlower > gap_fraction*mun) {
        atS <- zhao_smooth_value(B-bestX,mun,gradient=TRUE)
        ray <- ray_certificate(zhao_psd_project(-atS$dual))
        total_projections <- total_projections+1L
        auxiliary_projections <- auxiliary_projections+1L
        last_auxiliary_iteration <- it
        if (is.finite(ray$lower) && ray$lower > bestlower) {
          bestlower <- ray$lower
          bestZ <- ray$Z
          bestsource <- "projected objective gradient ray"
        }
      }
    }
    rawgap <- bestupper-bestlower
    roundoff <- 256*.Machine$double.eps*max(1,abs(bestupper),abs(bestlower))
    if (!is.finite(rawgap) || rawgap < -roundoff)
      stop("Smooth dual bound exceeds primal bound beyond numerical roundoff")
    gap <- max(0,rawgap)
    if (keep_trace) trace[[it]] <- data.frame(iteration=it,eta=eta*sc,
      smooth_value=val*sc,best_primal=bestupper*sc,dual_bound=bestlower*sc,
      smooth_gap=gap*sc,objective_change=lastdelta*sc,
      maxnorm=max(abs(B-Snew))*sc,backtracks=tries)
    W <- Wnew
    S <- Snew
    oldval <- val
    if (!is.null(progress)) progress(list(iteration=it,primal=bestupper*sc,
      dual=bestlower*sc,gap=gap*sc,tolerance=gap_fraction*mu,eta=eta*sc))
    # Both scalar tests are already available on every iteration. Do not pay
    # extra APG/eigen steps merely to reach the next historical check interval.
    # check_every remains accepted for API compatibility and is recorded below.
    if (gap <= gap_fraction*mun && paper_met) {
      converged <- TRUE; break
    }
  }
  out <- zhao_sym(bestX*sc)
  # A direct projected-gradient residual is a diagnostic, not a replacement for
  # the global primal--dual certificate used above.
  if (isTRUE(final_diagnostic) && it > 0L) {
    grad_final <- -zhao_smooth_value(B-bestX,mun,gradient=TRUE)$dual
    pg <- zhao_psd_project(bestX-mun*grad_final)
    total_projections <- total_projections+1L
    final_projections <- 1L
    pg_norm <- sqrt(sum((bestX-pg)^2))/mun
  }
  certificate <- list(algorithm="Zhao-Roeder-Liu accelerated proximal gradient",
    problem="smoothed elementwise max norm over PSD cone (3.10)",
    smoothing_mu=mu,smoothing_error_bound=mu/2,
    primal_bound=bestupper*sc,dual_bound=bestlower*sc,
    primal_source=best_primal_source,
    smooth_gap=max(0,bestupper-bestlower)*sc,
    raw_smooth_gap=(bestupper-bestlower)*sc,
    smooth_gap_tolerance=gap_fraction*mu,normalized_gap=max(0,bestupper-bestlower)/mun,
    nonsmooth_excess_bound=mu/2+max(0,bestupper-bestlower)*sc,
    epsilon=epsilon,gap_fraction=gap_fraction,objective_change_tolerance=epsilon*mu,
    projected_gradient_frobenius=pg_norm,
    projected_gradient_computed=isTRUE(final_diagnostic) && it > 0L,
    dual_l1_norm=sum(abs(bestZ)),dual_source=bestsource,
    numerical_scale=sc,eta=eta*sc,backtracking=backtracking,
    backtracks=total_backtracks,PSD_projections=total_projections,
    initialization_eigendecompositions=1L,
    main_eigendecompositions=it+total_backtracks,
    auxiliary_eigendecompositions=auxiliary_projections,
    final_diagnostic_eigendecompositions=final_projections,
    dual_strategy=dual_strategy,dual_check_every=as.integer(dual_check_every),
    stop_check_every=1L,requested_check_every=as.integer(check_every),
    global_gap_satisfied=max(0,bestupper-bestlower) <= gap_fraction*mun,
    objective_change_satisfied=if (it > 0L) lastdelta <= epsilon*mun else NA,
    stop_reason=if (converged) {
      if (it == 0L) "initial global certificate" else "objective change and certified global gap"
    } else "iteration limit without both stopping conditions",
    paper_objective_change_stop_iteration=paper_stop,
    last_objective_change=lastdelta*sc,converged=converged)
  ans <- list(matrix=out,correction=max(abs(out-A)),gap=certificate$smooth_gap,
    iterations=it,certificate=certificate)
  if (keep_certificate) ans$dual_certificate <- bestZ
  if (keep_trace) ans$trace <- if (it > 0L) do.call(rbind,trace[seq_len(it)]) else
    data.frame(iteration=integer(),eta=numeric(),smooth_value=numeric(),
      best_primal=numeric(),dual_bound=numeric(),smooth_gap=numeric(),
      objective_change=numeric(),maxnorm=numeric(),backtracks=integer())
  if (!converged && fail_on_nonconvergence) {
    failure <- structure(list(message=sprintf(
      paste0("Zhao smooth PSD solver did not converge: gap %.6g (target %.6g), ",
             "objective change %.6g (target %.6g), after %d iterations"),
      certificate$smooth_gap,certificate$smooth_gap_tolerance,
      certificate$last_objective_change,certificate$objective_change_tolerance,it),call=NULL,
      diagnostics=certificate,partial_result=ans),
      class=c("zhao_psd_failure","error","condition"))
    stop(failure)
  }
  ans
}


# ----- robust_inputs.R -----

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


# ----- memoization.R -----

# Bounded process-local memoization of deterministic training-only calculations.
# Full input identity is checked after hashing; no statistical rule depends on a
# cache hit, eviction, byte limit, or the order in which methods are run.
.pilot_cache <- new.env(parent = emptyenv())
pilot_cache_clear <- function() {
  .pilot_cache$entries <- list()
  .pilot_cache$clock <- 0
  .pilot_cache$hits <- 0L
  .pilot_cache$misses <- 0L
  invisible(NULL)
}
pilot_cache_clear()

pilot_cache_info <- function() {
  entries <- .pilot_cache$entries
  list(entries = length(entries), bytes = sum(vapply(entries, `[[`, 0.0, "bytes")),
       hits = .pilot_cache$hits, misses = .pilot_cache$misses,
       max_bytes = getOption("poet.cache.max_bytes", 96 * 1024^2),
       priority_kinds = getOption("poet.cache.priority_kinds", NULL))
}

.pilot_cached <- function(kind, inputs, compute) {
  enabled <- isTRUE(getOption("poet.cache.enabled", TRUE))
  budget <- as.numeric(getOption("poet.cache.max_bytes", 96 * 1024^2))
  capacity <- as.integer(getOption("poet.cache.entries_per_kind", 12L))
  if (!enabled || length(budget) != 1L || !is.finite(budget) || budget <= 0 ||
      length(capacity) != 1L || is.na(capacity) || capacity < 1L) return(compute())
  if (!requireNamespace("digest", quietly = TRUE)) return(compute())
  key <- paste0(kind, ":", digest::digest(inputs, algo = "sha256", serialize = TRUE))
  .pilot_cache$clock <- .pilot_cache$clock + 1
  cached <- .pilot_cache$entries[[key]]
  if (!is.null(cached) && identical(cached$inputs, inputs)) {
    cached$used <- .pilot_cache$clock
    .pilot_cache$entries[[key]] <- cached
    .pilot_cache$hits <- .pilot_cache$hits + 1L
    return(cached$value)
  }
  .pilot_cache$misses <- .pilot_cache$misses + 1L
  value <- compute()
  entry <- list(kind = kind, inputs = inputs, value = value, used = .pilot_cache$clock)
  entry$bytes <- as.numeric(object.size(entry))
  if (entry$bytes > budget) return(value)
  .pilot_cache$entries[[key]] <- entry
  repeat {
    entries <- .pilot_cache$entries
    same <- which(vapply(entries, function(x) identical(x$kind, kind), TRUE))
    over_kind <- length(same) > capacity
    over_bytes <- sum(vapply(entries, `[[`, 0.0, "bytes")) > budget
    if (!over_kind && !over_bytes) break
    eligible <- if (over_kind) same else {
      all_entries <- seq_along(entries)
      # An explicitly scoped caller may protect expensive reusable bases from
      # cheaper transient entries. This changes only global byte-budget LRU:
      # per-kind capacity and the total byte limit remain unconditional.
      # NULL (the default) follows the original global LRU path exactly.
      priority <- getOption("poet.cache.priority_kinds", NULL)
      if (is.character(priority) && length(priority)) {
        ordinary <- which(!vapply(entries,
          function(x) x$kind %in% priority, logical(1)))
        if (length(ordinary)) ordinary else all_entries
      } else all_entries
    }
    used <- vapply(entries[eligible], `[[`, 0.0, "used")
    .pilot_cache$entries[[eligible[which.min(used)]]] <- NULL
  }
  value
}

.cached_huber_center <- function(X, cfg, seed, squared = FALSE) {
  if (!exists(".pilot_cached", mode = "function")) return(huber_center(X, cfg, seed))
  inputs <- list(X = X, huber = cfg$huber, seed = seed, rng_kind = RNGkind(),
                 time_order = isTRUE(cfg$.time_order), gap = cfg$cv$portfolio_gap)
  .pilot_cached(if (squared) "huber_squared" else "huber_location", inputs,
                function() huber_center(X, cfg, seed))
}

.cached_spatial_kendall <- function(X) {
  .pilot_cached("spatial_kendall", list(X = X), function() spatial_kendall(X))
}

.cached_factor_count <- function(kind, X, cfg, compute) {
  .pilot_cached(kind, list(X = X, max_factors = cfg$portfolio$max_factors), compute)
}


# ----- estimators.R -----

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


# ----- tuning.R -----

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

.cv_validate_supplied_splits <- function(splits, n, time_order = FALSE) {
  if (!is.list(splits) || !length(splits)) stop("Supplied CV splits must be a nonempty list")
  valid_ids <- function(ids, minimum) is.numeric(ids) && length(ids) >= minimum &&
    all(is.finite(ids)) && all(ids == as.integer(ids)) &&
    all(ids >= 1L & ids <= n) && !anyDuplicated(ids)
  for (i in seq_along(splits)) {
    sp <- splits[[i]]
    if (!is.list(sp) || !valid_ids(sp$train, 4L) || !valid_ids(sp$validation, 2L) ||
        length(intersect(sp$train, sp$validation)))
      stop("Invalid or overlapping supplied CV indices in split ", i)
    if (time_order && max(sp$train) >= min(sp$validation))
      stop("Supplied forward CV split uses observations after validation begins")
    for (field in c("repeat_id", "fold"))
      if (length(sp[[field]]) != 1L || !is.numeric(sp[[field]]) ||
          !is.finite(sp[[field]]) || sp[[field]] < 1L || sp[[field]] != as.integer(sp[[field]]))
        stop("Supplied CV split lacks a positive integer ", field)
  }
  splits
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
                               time_order = FALSE, internal_pilot = FALSE,
                               splits = NULL) {
  # Joint held-out selection of statistical threshold C and smoothing level.
  # Only a training fold enters its robust moments, factor space or PSD fit.
  X <- assert_matrix(X)
  local_enabled <- .cv_local_refinement_enabled(cfg, task, internal_pilot)
  local_started <- FALSE
  cfg$.time_order <- time_order
  splits <- if (is.null(splits))
    cv_splits(nrow(X), cfg$cv$folds, cfg$cv$repeats, seed,
              time_order, cfg$cv$portfolio_gap) else
    .cv_validate_supplied_splits(splits, nrow(X), time_order)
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
                           retain_radial = FALSE, splits = NULL) {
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
    return(tune_flw_from_data(X, task, m, cfg, seed, time_order, internal_pilot,
                              splits = splits))
  flw_paper <- method == "FLW" && identical(flw_algorithm, "zhao_apg")
  if (flw_paper) cfg$.flw_psd_initial <- NULL
  cfg$.time_order <- time_order
  splits <- if (is.null(splits))
    cv_splits(nrow(X), cfg$cv$folds, cfg$cv$repeats, seed,
              time_order, cfg$cv$portfolio_gap) else
    .cv_validate_supplied_splits(splits, nrow(X), time_order)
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
                      shape_seed = NULL, splits = NULL) {
  if (task == "covariance" && .separate_covariance_enabled(cfg, method)) {
    if (time_order) stop("Separate scalar covariance CV is currently specified for iid simulations only")
    return(fit_separate_covariance(X, method, m, cfg,
      if (is.null(shape_seed)) seed else shape_seed, covariance_seed = seed,
      splits = splits))
  }
  tune_from_data(X, method, task, m, cfg, seed, time_order, splits = splits)
}


# ----- covariance_pilot.R -----

# Training-only selection of the SS pilot used by one-step Tyler covariance fits.
# The four pilot thresholds are compared by profiling the auxiliary reconstruction
# threshold and radial Huber multiplier under ordinary covariance-Frobenius risk.
# Only the selected SS pilot enters the subsequent, separate outer shape and
# scale selections. No sample truth, historical results or scenario is an input.
# All row indices here are relative to the supplied training matrix.

.covariance_pilot_hash <- function(x) digest::digest(x, algo='sha256')

.covariance_pilot_huber <- function(q, h) {
  stopifnot(length(q)>=2L, all(is.finite(q)), all(q>=0),
    length(h)==1L, is.finite(h), h>0)
  H <- h*length(q)^(2/2.1)
  s <- huber_location(q,H)
  if(length(s)!=1L || !is.finite(s) || s<=0)stop('Invalid joint-covF radial scale')
  list(scale=s,H=H,huber_c=h)
}

.covariance_pilot_splits <- function(splits, n) {
  if(!is.list(splits) || !length(splits))stop('Empty covariance validation splits')
  valid <- function(v,minimum) is.numeric(v) && length(v)>=minimum &&
    all(is.finite(v)) && all(v==as.integer(v)) && all(v>=1L & v<=n) && !anyDuplicated(v)
  for(i in seq_along(splits)) {
    sp <- splits[[i]]
    if(!valid(sp$train,3L) || !valid(sp$validation,2L) ||
       length(intersect(sp$train,sp$validation)))stop('Invalid/disjointness failure in covariance split ',i)
    if(is.null(sp$repeat_id))sp$repeat_id<-1L
    if(is.null(sp$fold))sp$fold<-i
    splits[[i]]<-sp
  }
  splits
}

.covariance_pilot_tyler <- function(X, raw, base, Cp, m, cfg) {
  N<-nrow(X);d<-ncol(X);D<-sweep(X,2,raw$center)
  if(!is.null(base$covariance_chol))
    den<-colSums(forwardsolve(t(base$covariance_chol),t(D))^2)
  else if(!is.null(base$precision))den<-quadratic_rows(D,base$precision)
  else stop('SS base has neither Cholesky factor nor precision')
  if(any(!is.finite(den)|den<=0))stop('Invalid one-step Tyler denominator')
  W<-D/sqrt(den);T<-sym(crossprod(W)*d/N);kappa<-sum(diag(T))/d
  if(!is.finite(kappa)||kappa<=0)stop('Invalid one-step Tyler trace calibration')
  S<-T/kappa;mm<-resolve_m(S,X,m,cfg)
  orth<-resid<-NA_real_
  if(N<d) {
    factor<-d/(N*kappa);eg<-eigen(sym(tcrossprod(W)*factor),symmetric=TRUE)
    vals<-eg$values[seq_len(mm)]
    if(any(vals<=0))stop('Nonpositive Gram factor eigenvalue')
    vecs<-sweep(crossprod(W,eg$vectors[,seq_len(mm),drop=FALSE]),2,sqrt(vals/factor),'/')
    orth<-max(abs(crossprod(vecs)-diag(mm)))
    resid<-max(abs(S%*%vecs-sweep(vecs,2,vals,'*')))/max(1,max(vals))
    if(orth>1e-8||resid>1e-8)stop('Exact Gram eigenpair reconstruction failed')
    ee<-list(values=vals,vectors=vecs)
  } else ee<-eigen_top(S,mm)
  if(any(ee$values<=0))stop('Nonpositive Tyler leading eigenvalue')
  L<-tcrossprod(sweep(ee$vectors,2,sqrt(ee$values),'*'))
  list(method='TME',matrix=S,values=ee$values,vectors=ee$vectors,residual=sym(S-L),
    center=raw$center,m=mm,n_effective=N,radial_values=kappa*den/d,covariance_scale=NULL,
    diagnostics=list(pilot_C=Cp,kappa=kappa,tyler_updates=1L,
      inner_linear_algebra='triangular solves and exact Gram eigenpairs',
      gram_orthogonality_error=orth,gram_eigen_residual=resid))
}

.covariance_pilot_shape_stats <- function(pp,D,cfg,V) {
  # Keep exactly the production residual-PD and full-shape Cholesky checks.
  # No inverse is needed by the covariance Frobenius score.
  fit<-fit_from_pilot(pp,D,'scatter',cfg,need_precision=FALSE)
  S<-fit$shape
  list(sum_S_squared=sum(S*S),tr_S_validation=sum(S*V),
    shape_trace=sum(diag(S)),shape_hash=.covariance_pilot_hash(S))
}

select_covariance_pilot <- function(X,m,cfg,seed,splits=NULL) {
  started<-proc.time()[3L];X<-assert_matrix(X);n<-nrow(X);d<-ncol(X)
  method<-'TME'
  if(length(seed)!=1L||!is.finite(seed))stop('Invalid joint covariance seed')
  if(is.null(splits))splits<-cv_splits(n,cfg$cv$pilot_folds,cfg$cv$pilot_repeats,seed,
    isTRUE(cfg$.time_order),cfg$cv$portfolio_gap)
  splits<-.covariance_pilot_splits(splits,n)
  if(length(cfg$cv$C_grid)!=15L || !identical(as.integer(cfg$cv$local_refine_points),2L))
    stop('Covariance pilot selection requires the declared 15+2 reconstruction grid')
  if(length(cfg$cv$pilot_C_grid)<8L)stop('Four declared pilot coordinates are unavailable')
  pgrid<-sort(unique(as.numeric(cfg$cv$pilot_C_grid[5:8])))
  if(length(pgrid)!=4L||any(!is.finite(pgrid)|pgrid<=0))stop('Invalid fixed four-point pilot grid')
  hgrid<-seq(.3,1,length.out=10L)
  input_hash<-.covariance_pilot_hash(X);global_rows<-seq_len(n)
  train<-lapply(splits,function(sp)X[sp$train,,drop=FALSE])
  validation<-lapply(splits,function(sp)X[sp$validation,,drop=FALSE])
  validation_cov<-lapply(validation,function(V){Z<-sweep(V,2,colMeans(V));sym(crossprod(Z)/(nrow(V)-1L))})
  fold_hashes<-data.frame(split_id=seq_along(splits),
    training_hash=vapply(train,.covariance_pilot_hash,''),validation_hash=vapply(validation,.covariance_pilot_hash,''),
    validation_covariance_hash=vapply(validation_cov,.covariance_pilot_hash,''))
  fold_rows<-lapply(splits,function(sp)list(training_global_rows=global_rows[sp$train],
    validation_global_rows=global_rows[sp$validation]))
  stopifnot(all(vapply(fold_rows,function(z)!length(intersect(z$training_global_rows,z$validation_global_rows)),TRUE)))
  raw<-lapply(train,function(z)tryCatch(ss_raw(z,m,cfg),error=function(e)e))
  last<-vector('list',length(splits));last_profile<-NULL
  pilots_built<-pilot_reuses<-profile_reuses<-shape_score_reuses<-0L
  profiles<-list()
  for(pi in seq_along(pgrid)) {
    Cp<-pgrid[pi];reused<-rep(FALSE,length(splits))
    pilots<-lapply(seq_along(splits),function(i)tryCatch({
      rr<-raw[[i]];if(inherits(rr,'error'))stop(conditionMessage(rr))
      R<-soft_residual(rr$residual,Cp,threshold_rate('SS',nrow(train[[i]]),d),cfg$numerics$eig_floor)
      old<-last[[i]]
      if(!is.null(old)&&identical(R,old$residual)) {
        reused[i]<<-TRUE;pilot_reuses<<-pilot_reuses+1L
        pp<-old$pilot;pp$diagnostics$pilot_C<-Cp;return(pp)
      }
      # SS 'scatter' and 'hybrid_scatter' have identical matrices; scatter
      # additionally retains a Cholesky factor needed for triangular solves.
      base<-fit_from_pilot(rr,Cp,'scatter',cfg,need_precision=FALSE)
      pp<-.covariance_pilot_tyler(train[[i]],rr,base,Cp,m,cfg)
      last[[i]]<<-list(residual=R,pilot=pp);pilots_built<<-pilots_built+1L;pp
    },error=function(e)e))
    if(all(reused)&&!is.null(last_profile)&&!length(last_profile$pilot_failed_folds)) {
      pr<-last_profile;pr$pilot_C<-Cp;pr$details$pilot_C<-Cp;pr$summary$pilot_C<-Cp
      if(!is.null(pr$coarse_summary))pr$coarse_summary$pilot_C<-Cp
      pr$exact_profile_reuse_from<-last_profile$pilot_C
      profiles[[pi]]<-pr;last_profile<-pr;profile_reuses<-profile_reuses+1L;next
    }
    scales<-lapply(pilots,function(pp)if(inherits(pp,'error'))pp else tryCatch(
      vapply(hgrid,function(h).covariance_pilot_huber(pp$radial_values,h)$scale,0),error=function(e)e))
    dgrid<-sort(unique(as.numeric(cfg$cv$C_grid)));initial_dgrid<-dgrid
    if(any(!is.finite(dgrid)|dgrid<=0))stop('Invalid reconstruction grid')
    tested<-numeric();records<-list();expanded<-0L;refined<-FALSE;added<-numeric();coarse<-NULL
    previous<-vector('list',length(splits))
    repeat {
      fresh<-setdiff(dgrid,tested)
      for(D in fresh)for(i in seq_along(splits)) {
        pp<-pilots[[i]];ss<-scales[[i]];error<-''
        st<-if(inherits(pp,'error'))pp else if(inherits(ss,'error'))ss else tryCatch({
          R<-soft_residual(pp$residual,D,threshold_rate(method,pp$n_effective,d),
            cfg$numerics$eig_floor,require_pd=FALSE)
          old<-previous[[i]]
          if(!is.null(old)&&identical(R,old$residual)) {
            shape_score_reuses<-shape_score_reuses+1L;old$stats
          } else {
            z<-.covariance_pilot_shape_stats(pp,D,cfg,validation_cov[[i]])
            previous[[i]]<-list(residual=R,stats=z);z
          }
        },error=function(e)e)
        scores<-rep(Inf,length(hgrid));S2<-SV<-traceS<-NA_real_;shape_hash<-''
        if(inherits(st,'error'))error<-conditionMessage(st) else {
          S2<-st$sum_S_squared;SV<-st$tr_S_validation;traceS<-st$shape_trace;shape_hash<-st$shape_hash
          scores<-(ss^2*S2-2*ss*SV)/d
          if(any(!is.finite(scores))) {scores[]<-Inf;error<-'Nonfinite covariance-Frobenius validation score'}
        }
        scales_out<-if(inherits(ss,'error'))rep(NA_real_,length(hgrid))else ss
        records[[length(records)+1L]]<-data.frame(pilot_C=Cp,reconstruction_C=D,huber_c=hgrid,
          split_id=i,repeat_id=splits[[i]]$repeat_id,fold=splits[[i]]$fold,
          n_train=nrow(train[[i]]),n_validation=nrow(validation[[i]]),
          H=hgrid*nrow(train[[i]])^(2/2.1),training_scale=scales_out,
          sum_S_squared=S2,tr_S_validation=SV,shape_trace=traceS,score=scores,error=error,
          training_hash=fold_hashes$training_hash[i],validation_hash=fold_hashes$validation_hash[i],
          validation_covariance_hash=fold_hashes$validation_covariance_hash[i],
          center_hash=if(inherits(pp,'error'))''else .covariance_pilot_hash(pp$center),shape_hash=shape_hash)
      }
      tested<-union(tested,fresh);detail<-do.call(rbind,records)
      groups<-split(seq_len(nrow(detail)),paste(format(detail$reconstruction_C,digits=17),
        format(detail$huber_c,digits=17),sep='|'))
      summary<-do.call(rbind,lapply(groups,function(ix){z<-detail[ix,,drop=FALSE]
        if(nrow(z)!=length(splits)||anyDuplicated(z$split_id))stop('Incomplete/duplicated joint candidate fold tuple')
        data.frame(pilot_C=Cp,reconstruction_C=z$reconstruction_C[1L],huber_c=z$huber_c[1L],
          score=if(any(!is.finite(z$score)))Inf else weighted.mean(z$score,z$n_validation),
          valid_folds=sum(is.finite(z$score)),total_folds=nrow(z))
      }))
      summary<-summary[order(summary$score,summary$reconstruction_C,summary$huber_c),,drop=FALSE]
      if(!any(is.finite(summary$score))) {
        if(any(vapply(pilots,inherits,TRUE,'error'))||any(vapply(scales,inherits,TRUE,'error'))||expanded>=cfg$cv$max_expand)break
        dgrid<-sort(unique(c(dgrid,max(dgrid)*c(2,4))));expanded<-expanded+1L;next
      }
      bestD<-summary$reconstruction_C[1L]
      if(refined)break
      low<-bestD==min(dgrid);high<-bestD==max(dgrid)
      if((!low&&!high)||expanded>=cfg$cv$max_expand) {
        coarse<-summary;added<-.cv_local_midpoints(dgrid,bestD);refined<-TRUE
        if(!length(added))break
        dgrid<-sort(unique(c(dgrid,added)));next
      }
      dgrid<-sort(unique(c(dgrid,if(low)min(dgrid)*c(.25,.5)else max(dgrid)*c(2,4))))
      expanded<-expanded+1L
    }
    fold_radial<-lapply(pilots,function(pp)if(inherits(pp,'error'))NULL else pp$radial_values)
    fold_centers<-lapply(pilots,function(pp)if(inherits(pp,'error'))NULL else pp$center)
    fold_diagnostics<-lapply(pilots,function(pp)if(inherits(pp,'error'))list(error=conditionMessage(pp))else pp$diagnostics)
    pr<-list(pilot_C=Cp,details=detail,summary=summary,initial_grid=initial_dgrid,grid=dgrid,
      expansions=expanded,added_midpoints=added,coarse_summary=coarse,
      pilot_failed_folds=which(vapply(pilots,inherits,TRUE,'error')),
      fold_radial=fold_radial,fold_centers=fold_centers,fold_diagnostics=fold_diagnostics)
    profiles[[pi]]<-pr;last_profile<-pr
  }
  joint<-do.call(rbind,lapply(profiles,function(pr)pr$summary))
  joint<-joint[order(joint$score,ifelse(is.na(joint$pilot_C),0,joint$pilot_C),
    joint$reconstruction_C,joint$huber_c),,drop=FALSE];rownames(joint)<-NULL
  if(!any(is.finite(joint$score))) {
    errors<-unique(unlist(lapply(profiles,function(pr)pr$details$error)))
    errors<-errors[nzchar(errors)]
    stop('All covariance-Frobenius joint candidates failed: ',paste(errors,collapse='; '))
  }
  raw_full<-ss_raw(X,m,cfg)
  cache<-list();attempts<-list();selected<-NULL
  for(rank in which(is.finite(joint$score))) {
    cand<-joint[rank,];Cp<-cand$pilot_C;D<-cand$reconstruction_C;h<-cand$huber_c
    ck<-format(Cp,digits=17)
    if(is.null(cache[[ck]])) {
      got<-tryCatch({
          base<-fit_from_pilot(raw_full,Cp,'scatter',cfg,need_precision=FALSE)
          list(base=base,pilot=.covariance_pilot_tyler(X,raw_full,base,Cp,m,cfg))
      },error=function(e)e);cache[[ck]]<-got
    }
    got<-cache[[ck]]
    candidate_fit<-if(inherits(got,'error'))got else tryCatch({
      f<-fit_from_pilot(got$pilot,D,'scatter',cfg,need_precision=FALSE)
      s<-.covariance_pilot_huber(got$pilot$radial_values,h)
      # The outer Tyler step consumes an explicitly checked SS inverse.
      # Keep this feasibility check after scoring, in the same CV rank order.
      if(is.null(got$base$precision)) {
        got$base<-fit_from_pilot(raw_full,Cp,'hybrid_scatter',cfg)
        cache[[ck]]<-got
      }
      list(fit=f,scale=s,base=got$base,pilot=got$pilot)
    },error=function(e)e)
    ok<-!inherits(candidate_fit,'error')
    attempts[[length(attempts)+1L]]<-data.frame(pilot_C=Cp,reconstruction_C=D,huber_c=h,
      cv_rank=rank,success=ok,error=if(ok)''else conditionMessage(candidate_fit))
    if(ok){selected<-candidate_fit;selected$rank<-rank;selected$Cp<-Cp;selected$D<-D;selected$h<-h;break}
  }
  if(is.null(selected))stop('No CV-ranked covariance-Frobenius full refit is feasible')
  details<-do.call(rbind,lapply(profiles,function(pr)pr$details))
  elapsed<-unname(proc.time()[3L]-started)
  cv<-list(loss='unbiased-validation-covariance ordinary Frobenius risk proxy',
    formula='(s^2 * sum(S*S) - 2*s*sum(S*V))/d; V centered within validation, denominator Nv-1',
    selection_rule='joint Cp,D,h; every fold finite; ties smaller Cp then D then h; full-refit feasibility in CV rank order',
    details=details,summary=joint,splits=splits,fold_hashes=fold_hashes,fold_global_rows=fold_rows,
    input_hash=input_hash,global_rows=global_rows,global_row_scope='input_local',seed=seed,
    pilot_initial_grid=pgrid,pilot_grid=pgrid,pilot_expansions=0L,huber_grid=hgrid,
    profiles=profiles,selected_C=selected$Cp,selected_reconstruction_C=selected$D,
    selected_huber_c=selected$h,selected_score=joint$score[selected$rank],
    full_refit_attempts=do.call(rbind,attempts),Tyler_pilots_built=pilots_built,
    identical_pilot_reuses=pilot_reuses,identical_profile_reuses=profile_reuses,
    identical_reconstruction_score_reuses=shape_score_reuses,elapsed_seconds=elapsed)
  list(C=selected$Cp,fit=selected$base,cv=cv,tyler_pilot=selected$pilot)
}


# ----- separate_covariance.R -----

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
                                   covariance_seed = shape_seed, splits = NULL) {
  X <- assert_matrix(X)
  if (!method %in% c("TME", "IPSN")) stop("Unsupported separate-covariance method")
  # Task-local dispatch: covariance-specific pilot selection must not change
  # scatter, precision or portfolio fits using the same public configuration.
  objective <- cfg$covariance$tme_pilot_objective
  if (!is.null(objective) && !objective %in% c("sign_frobenius", "covariance_frobenius"))
    stop("Unknown TME covariance pilot objective")
  cfg$.tme_pilot_objective <- if (method == "TME") objective else NULL
  # Fit anew from the current sample; never import an archived/trial shape fit.
  # The simulation caller supplies the common covariance seed and the same
  # outer row partitions used by every covariance method. The 15+2 angular
  # selection retains its covariance-specific training-only pilot rule.
  shape_fit <- tune_from_data(X, method, "scatter", m, cfg, shape_seed,
                              retain_radial = TRUE, splits = splits)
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


# ----- metrics.R -----

# Losses use population quantities only after fitting and parameter selection.
.metric_sym <- function(A) (A + t(A)) / 2

.metric_matrix <- function(A, label = "matrix") {
  if (is.null(A)) stop(label, " is missing")
  A <- as.matrix(A)
  if (nrow(A) != ncol(A) || any(!is.finite(A)))
    stop(label, " must be a finite square matrix")
  .metric_sym(A)
}

spectral_error <- function(A, B) {
  D <- .metric_matrix(A, "estimate") - .metric_matrix(B, "target")
  max(abs(eigen(D, symmetric = TRUE, only.values = TRUE)$values))
}

relative_frobenius_error <- function(A, B) {
  # Cholesky whitening has the same Frobenius norm as symmetric whitening.
  B <- .metric_matrix(B, "target")
  D <- .metric_matrix(A, "estimate") - B
  L <- t(chol(B))
  Z <- forwardsolve(L, D)
  Z <- t(forwardsolve(L, t(Z)))
  sqrt(sum(Z * Z) / nrow(B))
}

matrix_errors <- function(A, B, relative = FALSE) {
  A <- .metric_matrix(A, "estimate")
  B <- .metric_matrix(B, "target")
  if (!identical(dim(A), dim(B))) stop("Estimate and target dimensions differ")
  D <- A - B
  ans <- c(frobenius_scaled = sqrt(sum(D * D) / nrow(B)),
           maximum = max(abs(D)),
           spectral = max(abs(eigen(D, symmetric = TRUE, only.values = TRUE)$values)))
  if (relative) ans <- c(ans, relative_frobenius = relative_frobenius_error(A, B))
  ans
}

align_eigenvectors <- function(estimate, target) {
  estimate <- as.matrix(estimate)
  target <- as.matrix(target)
  if (!identical(dim(estimate), dim(target)))
    stop("Estimated and true factor eigenvectors have different dimensions")
  signs <- sign(colSums(estimate * target))
  signs[signs == 0] <- 1
  sweep(estimate, 2, signs, "*")
}

.metric_rows <- function(values, target) {
  if (length(values) == 0L || any(!is.finite(values)))
    stop("Nonfinite or empty simulation losses for ", target)
  data.frame(target = target, metric = names(values), value = as.numeric(values),
             stringsAsFactors = FALSE)
}

.true_shape <- function(truth) {
  ans <- truth$shape
  if (is.null(ans)) ans <- truth$covariance
  .metric_matrix(ans, "population shape")
}

.fit_precision <- function(fit) {
  if (!is.null(fit$precision)) return(.metric_matrix(fit$precision, "precision"))
  chol2inv(chol(.metric_matrix(fit$shape, "shape")))
}

evaluate_simulation_fit <- function(fit, truth, task) {
  S0 <- .true_shape(truth)
  d <- nrow(S0)
  m <- as.integer(truth$m)
  if (task == "scatter") {
    if (length(fit$values) < m || ncol(as.matrix(fit$vectors)) < m)
      stop("Fit does not contain the retained factor eigenpairs")
    G <- align_eigenvectors(fit$vectors[, seq_len(m), drop = FALSE],
                           truth$vectors[, seq_len(m), drop = FALSE])
    shape_loss <- matrix_errors(fit$shape, S0, relative = TRUE)
    return(rbind(
      .metric_rows(shape_loss[c("maximum", "relative_frobenius")], "Sigma0"),
      .metric_rows(c(eigenvalue_ratio_max = max(abs(fit$values[seq_len(m)] /
                                      truth$values[seq_len(m)] - 1)),
                     eigenvector_scaled_max = sqrt(d) * max(abs(G - truth$vectors[, seq_len(m), drop = FALSE]))),
                   "factor_eigenpairs"),
      .metric_rows(c(spectral = spectral_error(fit$residual, truth$residual)), "Sigma_u")))
  }
  if (task == "covariance") {
    scale <- if (is.null(truth$scale)) 1 else truth$scale
    loss <- matrix_errors(fit$covariance, scale * S0, relative = TRUE)
    return(.metric_rows(loss[c("maximum", "relative_frobenius", "spectral")], "Sigma"))
  }
  if (task %in% c("precision", "hybrid_precision")) {
    if (task == "hybrid_precision") {
      if (is.null(truth$hybrid)) stop("Hybrid population quantities were not computed")
      targets <- list(full = truth$hybrid$precision,
                      residual = truth$residual_precision / truth$hybrid$c_d)
      labels <- c("P0", "c_d^-1 V_u")
    } else {
      targets <- list(full = truth$precision, residual = truth$residual_precision)
      labels <- c("V0", "V_u")
    }
    return(rbind(.metric_rows(matrix_errors(.fit_precision(fit), targets$full), labels[1]),
                 .metric_rows(matrix_errors(fit$residual_precision, targets$residual), labels[2])))
  }
  if (task == "hybrid_scatter") {
    H <- truth$hybrid
    if (is.null(H)) stop("Hybrid population quantities were not computed")
    G <- align_eigenvectors(fit$vectors[, seq_len(m), drop = FALSE],
                           truth$vectors[, seq_len(m), drop = FALSE])
    return(rbind(
      .metric_rows(c(eigenvalue_ratio_max = max(abs(fit$values[seq_len(m)] / H$sign_values - 1)),
                     eigenvector_scaled_max = sqrt(d) * max(abs(G - truth$vectors[, seq_len(m), drop = FALSE]))),
                   "sign_eigenpairs"),
      .metric_rows(c(relative_frobenius = relative_frobenius_error(fit$shape, H$shape)), "H0"),
      .metric_rows(c(spectral = spectral_error(fit$residual, H$c_d * truth$residual)), "c_d Sigma_u"),
      .metric_rows(c(spectral = spectral_error(.fit_precision(fit), H$precision)), "P0")))
  }
  stop("Unknown simulation task: ", task)
}

shape_scale_diagnostics <- function(fit, truth) {
  S0 <- .true_shape(truth)
  A <- .metric_matrix(fit$shape, "estimated shape")
  B <- .metric_matrix(fit$covariance, "estimated covariance")
  s <- if (is.null(truth$scale)) 1 else truth$scale
  shat <- sum(diag(B)) / sum(diag(A))
  if (!is.finite(shat) || shat <= 0) stop("Nonpositive fitted covariance scale")
  reconstruction <- max(abs(B - shat * A)) / max(1, max(abs(B)))
  if (reconstruction > 1e-7)
    stop("Covariance is not a scalar multiple of the returned shape")
  target <- s * S0
  actual <- matrix_errors(B, target, relative = TRUE)
  true_scale <- matrix_errors(s * A, target, relative = TRUE)
  scale_only <- matrix_errors(shat * S0, target, relative = TRUE)
  shape_term <- shat * (A - S0)
  scale_term <- (shat - s) * S0
  total <- B - target
  decomp_error <- max(abs(total - shape_term - scale_term))
  e <- eigen(.metric_sym(total), symmetric = TRUE)
  v <- e$vectors[, which.max(abs(e$values))]
  worst_total <- as.numeric(crossprod(v, total %*% v))
  worst_shape <- as.numeric(crossprod(v, shape_term %*% v))
  worst_scale <- as.numeric(crossprod(v, scale_term %*% v))
  G <- truth$vectors[, seq_len(truth$m), drop = FALSE]
  cross_cancel <- sum(shape_term * scale_term)
  rbind(.metric_rows(actual, "estimated_shape_estimated_scale"),
        .metric_rows(true_scale, "estimated_shape_true_scale"),
        .metric_rows(scale_only, "true_shape_estimated_scale"),
        .metric_rows(c(estimated_scale = shat, true_scale = s,
                       decomposition_max_error = decomp_error,
                       covariance_reconstruction_relative_error = reconstruction,
                       frobenius_cross_term = 2 * cross_cancel,
                       worst_direction_total = worst_total,
                       worst_direction_shape = worst_shape,
                       worst_direction_scale = worst_scale,
                       worst_direction_factor_energy = sum(crossprod(G, v)^2)),
                     "scale_decomposition"))
}

summarize_simulation_metrics <- function(rows) {
  if (is.null(rows) || nrow(rows) == 0L) return(data.frame())
  required <- c("experiment", "task", "scenario", "method", "target", "metric",
                "n", "d", "m", "replication", "value")
  if (!all(required %in% names(rows))) stop("Incomplete long-form metric schema")
  if (any(!is.finite(rows$value))) stop("Nonfinite losses cannot enter reported summaries")
  groups <- c("experiment", "task", "scenario", "method", "target", "metric", "n", "d", "m")
  # Fixed-penalty sensitivity curves must retain their parameter value as a group.
  if ("parameter_setting" %in% names(rows)) groups <- c(groups, "parameter_setting")
  key <- do.call(paste, c(rows[groups], sep = "\034"))
  out <- lapply(split(seq_len(nrow(rows)), key), function(ii) {
    x <- rows$value[ii]
    meta <- rows[ii[1L], groups, drop = FALSE]
    sd_x <- if (length(x) > 1L) stats::sd(x) else NA_real_
    cbind(meta, data.frame(replications = length(unique(rows$replication[ii])),
                           observations = length(x), mean = mean(x), sd = sd_x,
                           mcse = sd_x / sqrt(length(x)), median = median(x),
                           minimum = min(x), maximum = max(x)))
  })
  rownames_result <- do.call(rbind, out)
  rownames(rownames_result) <- NULL
  rownames_result
}


# ----- simulation.R -----

# Independent simulation orchestration. No generating truth is passed to fit_model
# or fit_tuned. All raw samples, seeds, targets, CV scores and failures are auditable.
# The common-file location initializes .simulation_module_root.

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
  files <- file.path(root, "common.R")
  if (!file.exists(files)) stop("Missing common.R for simulation source identity.")
  hashes <- tools::md5sum(files)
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

.sim_covariance_outer_context <- function(dataset, cfg, splits = NULL) {
  z <- dataset$metadata
  seed <- simulation_seed(.sim_get(cfg, c("simulation", "master_seed"), 20261123L),
    "fit", "covariance", "covariance", z$n, z$d, z$replication, z$scenario)
  if (is.null(splits))
    splits <- cv_splits(nrow(dataset$X), cfg$cv$folds, cfg$cv$repeats, seed,
      time_order = FALSE, gap = cfg$cv$portfolio_gap)
  splits <- .cv_validate_supplied_splits(splits, nrow(dataset$X), time_order = FALSE)
  if (length(splits) != min(as.integer(cfg$cv$folds), nrow(dataset$X)-2L) * as.integer(cfg$cv$repeats))
    stop("Common covariance CV must contain every declared fold and repetition")
  list(protocol = "common_covariance_outer_folds", seed = seed, splits = splits,
    splits_sha256 = digest::digest(splits, algo = "sha256"),
    input_matrix_sha256 = z$input_matrix_sha256)
}

.sim_validate_covariance_outer <- function(cv, context) {
  splits <- if (!is.null(cv$shape)) cv$shape$splits else cv$splits
  if (!identical(splits, context$splits) ||
      !identical(digest::digest(splits, algo = "sha256"), context$splits_sha256))
    stop("Covariance method changed the common outer CV partitions")
  if (!is.null(cv$shape) &&
      (!identical(cv$scale$splits, context$splits) ||
       length(cv$shape_seed) != 1L || cv$shape_seed != context$seed ||
       length(cv$scale_seed) != 1L || cv$scale_seed != context$seed ||
       length(cv$covariance_seed) != 1L || cv$covariance_seed != context$seed))
    stop("Covariance shape and scale must use the common outer partitions and seed")
  invisible(TRUE)
}

.sim_fit <- function(dataset, method, task, cfg, out_dir, fingerprint,
                      experiment, fixed_C = NULL, time_order = FALSE,
                      fitted_checkpoint = NULL, outer_splits = NULL) {
  z <- dataset$metadata
  input_hash <- digest::digest(dataset$X, algo = "sha256")
  if (!identical(input_hash, z$input_matrix_sha256)) stop("A method received altered observations")
  common_covariance <- is.null(fixed_C) && experiment == "covariance" && task == "covariance"
  outer_context <- if (common_covariance)
    .sim_covariance_outer_context(dataset, cfg, splits = outer_splits) else NULL
  if (!common_covariance && !is.null(outer_splits))
    stop("Explicit simulation outer splits belong to the data-driven covariance comparison")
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
      if (common_covariance) {
        if (!identical(checkpoint$outer_cv_hash, outer_context$splits_sha256) ||
            length(checkpoint$outer_cv_seed) != 1L || checkpoint$outer_cv_seed != outer_context$seed)
          stop("Completed covariance fit belongs to a different outer CV protocol")
        .sim_validate_covariance_outer(checkpoint$cv, outer_context)
      }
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
    if (common_covariance) {
      if (seed != outer_context$seed) stop("Covariance fitting seed differs from its common outer CV seed")
      args$splits <- outer_context$splits
      if (.separate_covariance_enabled(cfg, method)) args$shape_seed <- outer_context$seed
    }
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
    if (common_covariance) .sim_validate_covariance_outer(fit$cv, outer_context)
    selected <- if (is.null(fixed_C)) fit$C else fixed_C
    rows <- evaluate_simulation_fit(fit, dataset$truth, task)
    rows <- .sim_metadata_columns(rows, experiment, task, z$scenario, method, dataset,
                                   selected, parameter_setting)
    diagnostic_rows <- if (task == "covariance") shape_scale_diagnostics(fit, dataset$truth) else data.frame()
    list(status = "complete", key = key, config_fingerprint = fingerprint,
         checkpoint_file = path,
         seed = seed, data_file = z$data_file, data_fingerprint = z$data_fingerprint,
         sample_hash = z$sample_hash, input_matrix_sha256 = input_hash,
         outer_cv_seed = if (common_covariance) outer_context$seed else NULL,
         outer_cv_hash = if (common_covariance) outer_context$splits_sha256 else NULL,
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
  covariance_outer_contexts <- new.env(parent = emptyenv())
  covariance_outer_context <- function(dataset) {
    z <- dataset$metadata
    key <- paste(z$scenario, z$replication, z$n, z$d, z$input_matrix_sha256, sep = ":")
    if (!exists(key, envir = covariance_outer_contexts, inherits = FALSE)) {
      context <- .sim_covariance_outer_context(dataset, cfg)
      assign(key, context, envir = covariance_outer_contexts)
      # Save the single native row partition object shared by all four methods.
      # This is a newly generated protocol artifact, separate from observations.
      .sim_write_rds(context, file.path(out_dir, "data", "outer_cv", "covariance",
        sprintf("n%d_d%d", z$n, z$d), sprintf("rep%04d_%s_%s.rds", z$replication,
          .sim_safe(z$scenario), substr(context$splits_sha256, 1L, 12L))))
    }
    get(key, envir = covariance_outer_contexts, inherits = FALSE)
  }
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
      outer_cv_seed = if (is.null(checkpoint$outer_cv_seed)) NA_real_ else checkpoint$outer_cv_seed,
      outer_cv_hash = if (is.null(checkpoint$outer_cv_hash)) NA_character_ else checkpoint$outer_cv_hash,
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
        shared_outer <- if (experiment == "covariance") covariance_outer_context(data) else NULL
        for (method in methods) {
          ans <- .sim_fit(data, method, experiment, cfg, out_dir, fingerprint, experiment,
            outer_splits = if (is.null(shared_outer)) NULL else shared_outer$splits)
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
        shared_outer <- covariance_outer_context(data)
        for (method in intersect(c("TME", "IPSN"), .sim_get(cfg, c("methods"), c("TME", "IPSN")))) {
          ans <- .sim_fit(data, method, "covariance", cfg, out_dir, fingerprint, "covariance",
            outer_splits = shared_outer$splits)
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


# ----- portfolio.R -----

# Independent portfolio/data implementation. No previous implementation is used.

portfolio_defaults <- function(cfg = list()) {
  defaults <- list(train_months = 120L, start = "2005-01-01",
                   end = "2023-12-31", factor_settings = c("GR", "1", "2", "3"),
                   missing_policy = "error", weight_policy = "constant",
                   hac_kernel = "Bartlett", hac_bandwidth = NULL,
                   methods = c("SS", "TME", "IPSN", "FLW", "SAMPLE", "RegTME"),
                   return_type = "unspecified", save_fits = FALSE,
                   source_contract = "wide_csv", contract_dir = NULL)
  if (!is.null(cfg$methods)) defaults$methods <- cfg$methods
  if (!is.null(cfg$portfolio)) defaults <- modifyList(defaults, cfg$portfolio)
  defaults
}

portfolio_file_provenance <- function(files, roles = names(files)) {
  if (is.null(roles)) roles <- rep("input", length(files))
  info <- file.info(files)
  if (anyNA(info$size)) stop("A required input file does not exist.")
  data.frame(role = roles,
             path = normalizePath(files, winslash = "/", mustWork = TRUE),
             bytes = unname(info$size), md5 = unname(tools::md5sum(files)),
             modified_utc = format(info$mtime, tz = "UTC", usetz = TRUE),
             stringsAsFactors = FALSE)
}

portfolio_read_returns <- function(path) {
  tab <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                  na.strings = c("", "NA", "NaN"))
  if (ncol(tab) < 2L || nrow(tab) < 2L) stop("Return input needs dates and at least one asset.")
  if (anyDuplicated(names(tab))) stop("Duplicate input column names: ", path)
  date_text <- as.character(tab[[1L]])
  dates <- if (all(grepl("^[0-9]{8}$", date_text))) {
    as.Date(date_text, format = "%Y%m%d")
  } else as.Date(date_text)
  if (anyNA(dates) || anyDuplicated(dates) || is.unsorted(dates, strictly = TRUE)) {
    stop("Input dates must be valid, unique, and strictly increasing: ", path)
  }
  # read.csv represents an entirely empty asset column as logical NA.
  for (j in seq.int(2L, ncol(tab))) {
    if (is.logical(tab[[j]]) && all(is.na(tab[[j]]))) tab[[j]] <- as.numeric(tab[[j]])
  }
  if (!all(vapply(tab[-1L], is.numeric, logical(1L)))) {
    stop("All asset columns must be numeric; invalid strings must be resolved: ", path)
  }
  x <- as.matrix(tab[-1L])
  if (any(is.infinite(x))) stop("Infinite asset return in ", path)
  list(dates = dates, returns = x, assets = colnames(x), file = path)
}

portfolio_months <- function(start, end) {
  first <- as.Date(format(as.Date(start), "%Y-%m-01"))
  last <- as.Date(format(as.Date(end), "%Y-%m-01"))
  if (is.na(first) || is.na(last) || last < first) stop("Invalid evaluation dates.")
  seq(first, last, by = "month")
}

portfolio_csv <- function(x, path) {
  write.csv(x, path, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}

portfolio_atomic_rds <- function(object, path, overwrite = TRUE) {
  if (!overwrite && file.exists(path)) stop("Refusing to overwrite an existing checkpoint: ", path)
  tmp <- tempfile(pattern = paste0(basename(path), ".tmp_"), tmpdir = dirname(path))
  saveRDS(object, tmp)
  if (!overwrite && file.exists(path)) stop("Checkpoint appeared while writing; retained temporary file: ", tmp)
  if (!file.rename(tmp, path)) stop("Atomic RDS rename failed; temporary file retained: ", tmp)
  invisible(path)
}

audit_empirical_data <- function(train_file, test_file, out_dir, cfg = list(),
                                 months = NULL) {
  if (identical(portfolio_defaults(cfg)$source_contract, "wrds_documented_daily_v2")) {
    if (!exists("audit_wrds_documented_data", mode = "function")) {
      stop("Load the documented empirical data module before using this contract.")
    }
    return(audit_wrds_documented_data(train_file, test_file, out_dir, cfg, months))
  }
  if (identical(portfolio_defaults(cfg)$source_contract, "wrds_ciz_v1")) {
    if (!exists("audit_wrds_empirical_data", mode = "function")) {
      stop("Load wrds_empirical.R before using the WRDS data contract.")
    }
    return(audit_wrds_empirical_data(train_file, test_file, out_dir, cfg, months))
  }
  if (!identical(portfolio_defaults(cfg)$source_contract, "wide_csv")) {
    stop("Unknown portfolio source_contract.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pc <- portfolio_defaults(cfg)
  train <- portfolio_read_returns(train_file)
  test <- portfolio_read_returns(test_file)
  missing_columns <- setdiff(train$assets, test$assets)
  if (length(missing_columns)) stop("Test file lacks training assets: ", paste(missing_columns, collapse = ", "))
  test$returns <- test$returns[, match(train$assets, test$assets), drop = FALSE]
  test$assets <- train$assets
  if (is.null(months)) months <- portfolio_months(pc$start, pc$end)
  months <- as.Date(months)
  if (anyNA(months) || any(format(months, "%d") != "01") || anyDuplicated(months)) {
    stop("months must contain unique first-of-month dates.")
  }
  months <- sort(months)
  coverage <- vector("list", length(months))
  missing <- vector("list", length(months))
  universes <- vector("list", length(months))
  universe_rows <- vector("list", length(months))
  for (i in seq_along(months)) {
    month <- months[i]
    train_start <- seq(month, by = "-1 month", length.out = pc$train_months + 1L)[pc$train_months + 1L]
    next_month <- seq(month, by = "month", length.out = 2L)[2L]
    ti <- which(train$dates >= train_start & train$dates < month)
    vi <- which(test$dates >= month & test$dates < next_month &
                  test$dates >= as.Date(pc$start) & test$dates <= as.Date(pc$end))
    known_test_dates <- train$dates[train$dates >= month & train$dates < next_month &
                                    train$dates >= as.Date(pc$start) & train$dates <= as.Date(pc$end)]
    missing_test_dates <- setdiff(known_test_dates, test$dates[vi])
    # Endpoint checks alone cannot detect an entirely absent interior month.
    # This verifies monthly coverage, not every expected exchange trading day:
    # the input contract supplies no authoritative trading calendar.
    expected_training_months <- format(seq(train_start, by = "month",
                                          length.out = pc$train_months), "%Y-%m")
    observed_training_months <- unique(format(train$dates[ti], "%Y-%m"))
    missing_training_months <- setdiff(expected_training_months, observed_training_months)
    complete_window <- length(ti) > 1L &&
      !length(missing_training_months) &&
      format(min(train$dates[ti]), "%Y-%m") == format(train_start, "%Y-%m") &&
      format(max(train$dates[ti]), "%Y-%m") == format(month - 1L, "%Y-%m")
    # Only training observations determine this universe. Test completeness never does.
    good <- if (length(ti)) colSums(!is.finite(train$returns[ti, , drop = FALSE])) == 0L else rep(FALSE, length(train$assets))
    assets <- train$assets[good]
    rr <- test$returns[vi, good, drop = FALSE]
    bad <- which(!is.finite(rr), arr.ind = TRUE)
    missing[[i]] <- if (nrow(bad)) {
      data.frame(month = as.character(month), date = as.character(test$dates[vi][bad[, 1L]]),
                 asset = assets[bad[, 2L]], issue = "missing_out_of_sample_return",
                 stringsAsFactors = FALSE)
    } else data.frame(month = character(), date = character(), asset = character(), issue = character())
    status <- if (!complete_window) "incomplete_training_window" else if (length(assets) < 2L) {
      "empty_universe"
    } else if (!length(vi)) "no_evaluation_dates" else if (length(missing_test_dates)) {
      "missing_evaluation_dates"
    } else if (nrow(bad)) "missing_test_returns" else "ok"
    coverage[[i]] <- data.frame(month = as.character(month), train_start = as.character(train_start),
                               train_end_exclusive = as.character(month), train_rows = length(ti),
                               missing_training_months = length(missing_training_months),
                               missing_training_month_labels = paste(missing_training_months, collapse = ";"),
                               selected_assets = length(assets), evaluation_rows = length(vi),
                               missing_evaluation_dates = length(missing_test_dates),
                               missing_test_cells = nrow(bad),
                               assets_with_missing_test = if (nrow(bad)) length(unique(bad[, 2L])) else 0L,
                               status = status, stringsAsFactors = FALSE)
    universes[[i]] <- list(month = month, train_rows = ti, test_rows = vi,
                           asset_columns = which(good), assets = assets)
    universe_rows[[i]] <- data.frame(month = rep(as.character(month), length(assets)),
                                    asset = assets, stringsAsFactors = FALSE)
  }
  coverage <- do.call(rbind, coverage)
  missing <- do.call(rbind, missing)
  universe_rows <- do.call(rbind, universe_rows)
  names(universes) <- as.character(months)
  provenance <- portfolio_file_provenance(c(train = train_file, test = test_file))
  provenance$return_type <- pc$return_type
  portfolio_csv(coverage, file.path(out_dir, "month_coverage.csv"))
  portfolio_csv(missing, file.path(out_dir, "missing_test_returns.csv"))
  portfolio_csv(universe_rows, file.path(out_dir, "selected_universe.csv"))
  portfolio_csv(provenance, file.path(out_dir, "data_provenance.csv"))
  summary <- list(ok = all(coverage$status == "ok"),
                  evaluation_months = nrow(coverage), missing_test_cells = nrow(missing),
                  months_with_missing = sum(coverage$missing_test_cells > 0L),
                  train_shape = dim(train$returns), test_shape = dim(test$returns),
                  train_date_range = range(train$dates), test_date_range = range(test$dates),
                  return_type = pc$return_type,
                  universe_rule = "Finite training returns on every observed day in the preceding calendar window; membership semantics require source confirmation.",
                  training_calendar_rule = "At least two training rows, required endpoint months, and observations in every requested training month.",
                  daily_calendar_limit = "No authoritative exchange calendar is supplied; shared missing trading days within observed months cannot be certified absent.",
                  no_future_universe_screening = TRUE, missing_policy = pc$missing_policy)
  portfolio_atomic_rds(summary, file.path(out_dir, "audit_summary.rds"))
  list(ok = summary$ok, summary = summary, coverage = coverage, missing = missing,
       universes = universes, provenance = provenance, train = train, test = test)
}

# Ledoit-Wolf log-variance-ratio delta method, with an explicitly chosen Bartlett HAC.
# Inference requires the relevant moment, weak-dependence, and stability assumptions.
portfolio_hac_test <- function(reference, competitor, bandwidth = NULL, kernel = "Bartlett") {
  if (length(reference) != length(competitor) || length(reference) < 3L ||
      any(!is.finite(reference)) || any(!is.finite(competitor))) {
    stop("HAC input must contain aligned finite return pairs.")
  }
  if (!identical(tolower(kernel), "bartlett")) {
    stop("Implemented HAC kernel is Bartlett; do not label it as the original QS/Andrews implementation.")
  }
  n <- length(reference)
  a <- reference - mean(reference)
  b <- competitor - mean(competitor)
  va <- mean(a^2)
  vb <- mean(b^2)
  if (va <= 0 || vb <= 0) stop("HAC variance comparison requires positive return variances.")
  delta <- log(va) - log(vb)
  influence <- a^2 / va - b^2 / vb
  automatic <- is.null(bandwidth)
  lag <- if (automatic) floor(4 * (n / 100)^(2 / 9)) else as.integer(bandwidth)
  if (length(lag) != 1L || is.na(lag) || lag < 0L) stop("Invalid HAC bandwidth.")
  lag <- min(lag, n - 1L)
  lrv <- sum(influence^2) / n
  if (lag > 0L) for (k in seq_len(lag)) {
    gamma <- sum(influence[(k + 1L):n] * influence[seq_len(n - k)]) / n
    lrv <- lrv + 2 * (1 - k / (lag + 1)) * gamma
  }
  if (lrv < -1e-10) stop("Negative HAC long-run variance; numerical/data issue.")
  se <- sqrt(max(lrv, 0) / n)
  z <- if (se > sqrt(.Machine$double.eps)) delta / se else NA_real_
  # H0: reference risk >= competitor risk, H1: reference risk < competitor risk.
  p <- if (is.finite(z)) pnorm(z) else NA_real_
  stars <- if (is.na(p)) "" else if (p < .001) "***" else if (p < .01) "**" else if (p < .05) "*" else ""
  data.frame(n = n, log_variance_ratio = delta, standard_error = se,
             statistic = z, p_one_sided = p, stars = stars,
             hac_kernel = "Bartlett", hac_lag = lag,
             bandwidth_rule = if (automatic) "floor(4*(n/100)^(2/9))" else "user supplied",
             stringsAsFactors = FALSE)
}

portfolio_period_results <- function(dates, returns, setting, pc) {
  if (any(!is.finite(returns))) stop("Missing returns may not enter portfolio summaries.")
  years <- sort(unique(format(dates, "%Y")))
  groups <- c(as.list(years), list("2005-2023"))
  risk <- list()
  tests <- list()
  ri <- 0L
  hi <- 0L
  for (period in groups) {
    is_full <- identical(period, "2005-2023")
    ii <- if (is_full) seq_along(dates) else which(format(dates, "%Y") == period)
    if (length(ii) < 3L) next
    annualizer <- if (is_full) 252 else length(ii)
    label <- if (is_full) paste0(format(min(dates), "%Y-%m-%d"), "_", format(max(dates), "%Y-%m-%d")) else period
    for (method in colnames(returns)) {
      ri <- ri + 1L
      risk[[ri]] <- data.frame(factor_setting = setting, period = label, pooled = is_full,
                               method = method, n_days = length(ii), annualizer = annualizer,
                               annualized_risk = sd(returns[ii, method]) * sqrt(annualizer),
                               stringsAsFactors = FALSE)
      if (method != "TME") {
        hi <- hi + 1L
        h <- portfolio_hac_test(returns[ii, "TME"], returns[ii, method],
                                bandwidth = pc$hac_bandwidth, kernel = pc$hac_kernel)
        tests[[hi]] <- cbind(data.frame(factor_setting = setting, period = label,
                                        pooled = is_full, reference = "TME", competitor = method,
                                        stringsAsFactors = FALSE), h)
      }
    }
  }
  list(risk = do.call(rbind, risk), tests = do.call(rbind, tests))
}

run_portfolio_suite <- function(cfg, train_file, test_file, out_dir,
                                 months = NULL, settings = NULL) {
  pc <- portfolio_defaults(cfg)
  if (!pc$missing_policy %in% c("error", "zero_excess_sensitivity")) {
    stop("Allowed missing policies: error, zero_excess_sensitivity.")
  }
  legacy_assumption <- pc$missing_policy == "zero_excess_sensitivity"
  if (pc$source_contract %in% c("wrds_ciz_v1", "wrds_documented_daily_v2") && legacy_assumption) {
    stop("The audited WRDS contract prohibits zero_excess_sensitivity.")
  }
  if (legacy_assumption) {
    names_indicate_excess <- all(grepl("excess", basename(c(train_file, test_file)), ignore.case = TRUE))
    if (!identical(pc$return_type, "excess") && !names_indicate_excess) {
      stop("zero_excess_sensitivity requires explicit return_type='excess' or two excess-named inputs; it is prohibited for raw returns.")
    }
    pc$return_type <- "excess"
    cfg$portfolio <- modifyList(if (is.null(cfg$portfolio)) list() else cfg$portfolio,
                                list(return_type = "excess"))
  }
  if (pc$weight_policy != "constant") stop("Only constant daily target weights are implemented; the manuscript does not specify within-month drift.")
  if (!"TME" %in% pc$methods) stop("Portfolio risk tests require TME in methods.")
  if ("FLW" %in% pc$methods) {
    # Preserve the compact m-independent FLW basis across this month's TME
    # inner folds. The same byte/cap limits still apply; this changes eviction
    # order only, and the caller's cache options are restored on every exit.
    old_cache_options <- options(poet.cache.priority_kinds =
      unique(c("flw_factor_base", "flw_psd", getOption("poet.cache.priority_kinds", character()))))
    on.exit(options(old_cache_options), add = TRUE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  audit <- audit_empirical_data(train_file, test_file, file.path(out_dir, "coverage_audit"), cfg, months)
  # Audit every requested month before fitting anything. Partial clean periods cannot
  # silently become a supposedly full-period risk comparison.
  acceptable <- if (legacy_assumption) all(audit$coverage$status %in% c("ok", "missing_test_returns")) else audit$ok
  if (!acceptable) {
    stop("Empirical preflight failed. No portfolio fits or risk summaries were computed. Resolve issues recorded in ",
         file.path(out_dir, "coverage_audit", "month_coverage.csv"), " and missing_test_returns.csv.")
  }
  if (legacy_assumption) {
    portfolio_csv(audit$missing, file.path(out_dir, "zero_excess_assumption_cells.csv"))
    writeLines(c("LEGACY SENSITIVITY ASSUMPTION: missing out-of-sample excess returns are set to zero.",
                 "This does not establish or reconstruct actual delisting proceeds, merger consideration, or stock returns.",
                 paste("Affected return cells:", nrow(audit$missing))),
               file.path(out_dir, "ZERO_EXCESS_SENSITIVITY_NOTICE.txt"), useBytes = TRUE)
    message("Running explicitly labelled zero-excess sensitivity; assumed cells: ", nrow(audit$missing))
  }
  if (!exists("fit_tuned", mode = "function")) stop("Source the independent estimator/tuning modules before running portfolios.")
  if (is.null(settings)) settings <- pc$factor_settings
  settings <- as.character(settings)
  if (!length(settings) || any(!settings %in% c("GR", as.character(1:10))) || anyDuplicated(settings)) stop("Factor settings must be unique values GR or integers 1 through 10.")
  months <- as.Date(names(audit$universes))
  all_test_rows <- sort(unique(unlist(lapply(audit$universes, `[[`, "test_rows"))))
  dates <- audit$test$dates[all_test_rows]
  seed0 <- if (!is.null(cfg$seed)) as.integer(cfg$seed) else if (!is.null(cfg$simulation$master_seed)) {
    as.integer(cfg$simulation$master_seed)
  } else 20261123L
  all_risk <- list()
  all_tests <- list()
  all_weights <- list()
  all_choices <- list()
  wi <- 0L
  ci <- 0L
  fits_dir <- file.path(out_dir, "monthly_fit_audit")
  dir.create(fits_dir, showWarnings = FALSE)
  if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest for verifiable portfolio checkpoints.")
  implementation_hash <- cfg$implementation_hash
  if (is.null(implementation_hash)) {
    implementation_hash <- if (exists("implementation_fingerprint", mode = "function")) {
      implementation_fingerprint()
    } else digest::digest(list(body(fit_tuned), body(run_portfolio_suite)), algo = "sha256")
  }
  input_md5 <- setNames(audit$provenance$md5, audit$provenance$role)
  common_spec <- list(schema = "portfolio_checkpoint_v1", cfg = cfg,
                      implementation_hash = implementation_hash, input_md5 = input_md5,
                      requested_months = as.character(months), requested_settings = settings)
  run_key <- digest::digest(common_spec, algo = "sha256")
  manifest_file <- file.path(out_dir, "portfolio_checkpoint_manifest.rds")
  if (file.exists(manifest_file)) {
    old_manifest <- tryCatch(readRDS(manifest_file), error = function(e) stop("Unreadable portfolio manifest; choose a new output folder: ", conditionMessage(e)))
    if (!identical(old_manifest$key, run_key)) {
      stop("Existing portfolio output has a different configuration, implementation, input hash, month set, or factor set. Choose a new output folder; nothing was silently reused.")
    }
  } else portfolio_atomic_rds(list(key = run_key, specification = common_spec), manifest_file, overwrite = FALSE)
  daily_by_setting <- lapply(settings, function(setting)
    matrix(NA_real_, length(dates), length(pc$methods) + 1L,
           dimnames = list(NULL, c(pc$methods, "EW"))))
  # Finish all factor settings while this month's deterministic training-only
  # inputs are still in the bounded process cache. The seed, checkpoint keys,
  # and canonical setting/month/method output order do not depend on this order.
  for (j in seq_along(months)) {
    u <- audit$universes[[j]]
    x <- audit$train$returns[u$train_rows, u$asset_columns, drop = FALSE]
    future <- audit$test$returns[u$test_rows, u$asset_columns, drop = FALSE]
    if (legacy_assumption) future[is.na(future)] <- 0
    out_rows <- match(audit$test$dates[u$test_rows], dates)
    # Every method/factor setting in this month receives the same fold seed.
    month_seed <- as.integer(seed0 + as.integer(format(months[j], "%Y%m")))
    for (si in seq_along(settings)) {
      setting <- settings[si]
      m <- if (setting == "GR") "GR" else as.integer(setting)
      daily <- daily_by_setting[[si]]
      daily[out_rows, "EW"] <- rowMeans(future)
      for (method in pc$methods) {
        message("Portfolio ", format(months[j], "%Y-%m"), "; factors=", setting, "; method=", method)
        name <- paste(format(months[j], "%Y%m"), setting, method, sep = "_")
        checkpoint_file <- file.path(fits_dir, paste0(name, ".rds"))
        checkpoint_spec <- list(common = common_spec, month = as.character(months[j]),
                                assets = u$assets, training_dates = as.character(audit$train$dates[u$train_rows]),
                                seed = month_seed, method = method, factor_setting = setting,
                                time_order = TRUE)
        checkpoint_key <- digest::digest(checkpoint_spec, algo = "sha256")
        resumed <- file.exists(checkpoint_file)
        if (resumed) {
          details <- tryCatch(readRDS(checkpoint_file), error = function(e) stop("Unreadable monthly checkpoint; choose a new output folder: ", checkpoint_file))
          if (!identical(details$checkpoint_key, checkpoint_key) ||
              !identical(details$checkpoint_specification, checkpoint_spec)) {
            stop("Monthly checkpoint does not match configuration/input/implementation/assets/seed: ", checkpoint_file,
                 ". Choose a new output folder.")
          }
          if (!identical(names(details$weights), u$assets)) stop("Cached weights have the wrong ordered asset names.")
          weights <- as.numeric(details$weights)
          message("  Reused verified monthly checkpoint.")
        } else {
          fit <- fit_tuned(x, method = method, task = "portfolio", m = m,
                           cfg = cfg, seed = month_seed, time_order = TRUE)
          precision <- fit$precision
          if (is.null(precision) || !all(dim(precision) == c(ncol(x), ncol(x))) ||
              any(!is.finite(precision))) stop("Invalid fitted precision matrix for ", method)
          if (max(abs(precision - t(precision))) > 1e-7 * max(1, max(abs(precision)))) {
            stop("Non-symmetric fitted precision matrix for ", method)
          }
          chol((precision + t(precision)) / 2)
          v <- rowSums(precision)
          denominator <- sum(v)
          if (!is.finite(denominator) || denominator <= 0) stop("Invalid MVP denominator.")
          weights <- v / denominator
          if (any(!is.finite(weights)) || abs(sum(weights) - 1) > 1e-9) stop("MVP weights violate finiteness or budget constraints.")
          selected_m <- if (!is.null(fit$m)) fit$m else if (!is.null(fit$diagnostics$m)) fit$diagnostics$m else NA_integer_
          details <- list(month = months[j], factor_setting = setting, method = method,
                          selected_m = selected_m, C = fit$C, cv = fit$cv,
                          diagnostics = fit$diagnostics, weights = setNames(weights, u$assets),
                          seed = month_seed, return_type = pc$return_type,
                          checkpoint_key = checkpoint_key, checkpoint_specification = checkpoint_spec)
          if (isTRUE(pc$save_fits)) details$fit <- fit
          portfolio_atomic_rds(details, checkpoint_file, overwrite = FALSE)
        }
        if (length(weights) != length(u$assets) || any(!is.finite(weights)) || abs(sum(weights) - 1) > 1e-9) {
          stop("New/cached MVP weights violate finiteness, dimension, or budget constraints.")
        }
        daily[out_rows, method] <- drop(future %*% weights)
        wi <- ((si - 1L) * length(months) + j - 1L) * length(pc$methods) +
          match(method, pc$methods)
        all_weights[[wi]] <- data.frame(month = as.character(months[j]), factor_setting = setting,
                                        method = method, asset = u$assets, weight = weights,
                                        stringsAsFactors = FALSE)
        selected_m <- details$selected_m
        ci <- wi
        all_choices[[ci]] <- data.frame(month = as.character(months[j]), factor_setting = setting,
                                        method = method, selected_m = as.integer(selected_m),
                                        C = if (is.null(details$C)) NA_real_ else as.numeric(details$C),
                                        mu_multiplier = if (is.null(details$cv$selected_mu_multiplier)) NA_real_ else details$cv$selected_mu_multiplier,
                                        smoothing_multiplier = if (!is.null(details$cv$smoothing_multiplier)) details$cv$smoothing_multiplier else if (!is.null(details$diagnostics$psd_projection$certificate$smoothing_rule$multiplier)) details$diagnostics$psd_projection$certificate$smoothing_rule$multiplier else NA_real_,
                                        mu_selection_rule = if (is.null(details$cv$mu_selection)) NA_character_ else as.character(details$cv$mu_selection),
                                        smoothing_mu = if (is.null(details$diagnostics$psd_projection$certificate$smoothing_mu)) NA_real_ else details$diagnostics$psd_projection$certificate$smoothing_mu,
                                        mu_boundary = if (is.null(details$cv$mu_boundary)) NA else details$cv$mu_boundary,
                                        n_train = nrow(x), n_assets = ncol(x),
                                        gross_exposure = sum(abs(weights)), fold_seed = month_seed,
                                        resumed_checkpoint = resumed,
                                        stringsAsFactors = FALSE)
      }
      daily_by_setting[[si]] <- daily
    }
  }
  for (si in seq_along(settings)) {
    setting <- settings[si]
    daily <- daily_by_setting[[si]]
    if (any(!is.finite(daily))) stop("Incomplete portfolio daily returns; summaries suppressed.")
    # Smoke/subset runs are explicitly identified by dates and completeness below.
    portfolio_csv(data.frame(date = as.character(dates), daily, check.names = FALSE),
                  file.path(out_dir, paste0("daily_returns_", setting, ".csv")))
    sr <- portfolio_period_results(dates, daily, setting, pc)
    all_risk[[si]] <- sr$risk
    all_tests[[si]] <- sr$tests
  }
  risk <- do.call(rbind, all_risk)
  tests <- do.call(rbind, all_tests)
  weights <- do.call(rbind, all_weights)
  choices <- do.call(rbind, all_choices)
  risk$return_type <- tests$return_type <- choices$return_type <- pc$return_type
  risk$return_assumption <- tests$return_assumption <- choices$return_assumption <- pc$missing_policy
  portfolio_csv(risk, file.path(out_dir, "annualized_risk.csv"))
  portfolio_csv(tests, file.path(out_dir, "hac_tests.csv"))
  portfolio_csv(weights, file.path(out_dir, "monthly_weights.csv"))
  portfolio_csv(choices, file.path(out_dir, "monthly_tuning_and_factors.csv"))
  metadata <- list(cfg = cfg, dates = range(dates), months = as.character(months),
                   complete_manuscript_period = identical(as.character(months), as.character(portfolio_months(pc$start, pc$end))),
                   return_type = pc$return_type, missing_policy = pc$missing_policy,
                   zero_excess_assumed_cells = if (legacy_assumption) nrow(audit$missing) else 0L,
                   legacy_sensitivity_only = legacy_assumption,
                   source_contract = pc$source_contract,
                   data_contract_summary = audit$summary,
                   implementation_hash = implementation_hash,
                   checkpoint_run_key = run_key,
                   weight_policy = "Fixed target weights used in each daily dot product; no price-drift model.",
                   costs = "No transaction costs or turnover constraints.",
                   inference = "One-sided log-variance-ratio delta method; Bartlett HAC, not QS/Andrews or a bootstrap.",
                   data_provenance = audit$provenance, session_info = sessionInfo())
  portfolio_atomic_rds(metadata, file.path(out_dir, "portfolio_metadata.rds"))
  invisible(list(risk = risk, tests = tests, weights = weights, choices = choices,
                 metadata = metadata))
}


# ----- wrds_empirical.R -----

# Pure R adapters for audited WRDS records. These do not query a database, guess
# missing outcomes, or modify an input file. Source-to-contract mapping is explicit.

.wrds_require_columns <- function(x, columns, label) {
  if (!is.data.frame(x) || length(setdiff(columns, names(x)))) {
    stop(label, " must contain: ", paste(columns, collapse = ", "))
  }
}

.wrds_dates <- function(x, label, allow_na = FALSE) {
  if (!length(x)) return(as.Date(character()))
  out <- as.Date(x)
  if (!allow_na && anyNA(out)) stop(label, " contains invalid/missing dates.")
  out
}

wrds_continuous_membership <- function(assets, membership, start, end) {
  # Intervals are inclusive calendar-date membership intervals. Missing ending
  # means currently open, not that a known historical exit should be ignored.
  .wrds_require_columns(membership, c("asset", "start", "ending"), "membership")
  first <- .wrds_dates(start, "start")
  last <- .wrds_dates(end, "end")
  if (length(first) != 1L || length(last) != 1L || last < first) stop("Invalid membership window.")
  membership$start <- .wrds_dates(membership$start, "membership start")
  membership$ending <- .wrds_dates(membership$ending, "membership ending", TRUE)
  if (any(!is.na(membership$ending) & membership$ending < membership$start)) {
    stop("Membership ending precedes its start.")
  }
  vapply(as.character(assets), function(asset) {
    rows <- membership[as.character(membership$asset) == asset, , drop = FALSE]
    if (!nrow(rows)) return(FALSE)
    lo <- as.numeric(rows$start)
    hi <- as.numeric(rows$ending)
    hi[is.na(hi)] <- Inf
    o <- order(lo, hi)
    covered <- as.numeric(first) - 1
    for (i in o) {
      if (hi[i] < as.numeric(first)) next
      if (lo[i] > covered + 1) break
      covered <- max(covered, hi[i])
      if (covered >= as.numeric(last)) return(TRUE)
    }
    FALSE
  }, logical(1L))
}

wrds_month_universe <- function(train, training_dates, membership, calendar,
                                month, train_months = 120L,
                                known_inactive = NULL) {
  train <- as.matrix(train)
  if (!is.numeric(train) || is.null(colnames(train)) || anyDuplicated(colnames(train))) {
    stop("train must be a numeric matrix with unique asset names.")
  }
  training_dates <- .wrds_dates(training_dates, "training_dates")
  calendar <- .wrds_dates(calendar, "calendar")
  month <- .wrds_dates(month, "month")
  if (length(month) != 1L || format(month, "%d") != "01" ||
      length(train_months) != 1L || !is.finite(train_months) || train_months < 1L ||
      train_months != as.integer(train_months)) stop("Invalid month/window.")
  if (nrow(train) != length(training_dates) || anyDuplicated(training_dates) ||
      anyDuplicated(calendar) || is.unsorted(training_dates, strictly = TRUE) ||
      is.unsorted(calendar, strictly = TRUE)) stop("Date alignment/order failure.")
  start <- seq(month, by = "-1 month", length.out = train_months + 1L)[train_months + 1L]
  expected <- calendar[calendar >= start & calendar < month]
  expected_months <- format(seq(start, by = "month", length.out = train_months), "%Y-%m")
  if (length(setdiff(expected_months, unique(format(expected, "%Y-%m"))))) {
    stop("Independent market calendar lacks at least one full training month.")
  }
  ii <- which(training_dates >= start & training_dates < month)
  if (length(expected) < 2L || !identical(training_dates[ii], expected)) {
    stop("Training dates do not exactly match the independent market calendar.")
  }
  continuous <- wrds_continuous_membership(colnames(train), membership, start, month - 1L)
  observed <- colSums(!is.finite(train[ii, , drop = FALSE])) == 0L
  inactive <- rep(FALSE, ncol(train))
  # This input contains PERMANENT cessation only; never map temporary halts or
  # finite-ended inactive status intervals here. Temporary missing observations
  # remain unresolved in the return flags. 'known_date' is a documented as-of
  # date, not retrospectively inferred from the last nonmissing return. Future
  # terminal event values cannot screen the prior monthly universe.
  if (!is.null(known_inactive)) {
    .wrds_require_columns(known_inactive, c("asset", "inactive_from", "known_date", "evidence_id"), "known_inactive")
    kd <- .wrds_dates(known_inactive$known_date, "known_date")
    active_end <- .wrds_dates(known_inactive$inactive_from, "inactive_from")
    if (anyNA(known_inactive$evidence_id) || any(!nzchar(known_inactive$evidence_id))) {
      stop("Inactive statuses need an evidence_id.")
    }
    ended <- as.character(known_inactive$asset[kd <= max(expected) & active_end <= month])
    inactive <- colnames(train) %in% ended
  }
  chosen <- continuous & observed & !inactive
  list(assets = colnames(train)[chosen], columns = which(chosen), train_rows = ii,
       selection_audit = data.frame(asset = colnames(train), continuous_membership = continuous,
                                    finite_training_returns = observed,
                                    known_inactive_at_rebalance = inactive, selected = chosen,
                                    stringsAsFactors = FALSE),
       training_start = start, decision_close = max(expected))
}

wrds_apply_terminal_cash <- function(raw_returns, dates, rf, terminal_events,
                                      return_type = c("excess", "raw")) {
  # This deliberately requires an already-reviewed event ledger. CIZ DlyDelFlg
  # alone does not establish a final payment. The caller must map source status
  # and valuation records into this contract and preserve that evidence.
  return_type <- match.arg(return_type)
  rr <- as.matrix(raw_returns)
  dates <- .wrds_dates(dates, "evaluation dates")
  if (!is.numeric(rr) || nrow(rr) != length(dates) || !length(dates) ||
      is.null(colnames(rr)) || anyDuplicated(colnames(rr)) || anyDuplicated(dates) ||
      is.unsorted(dates, strictly = TRUE)) stop("Invalid evaluation matrix/date alignment.")
  if (!is.numeric(rf) || length(rf) != length(dates) || any(!is.finite(rf)) || any(rf < -1)) {
    stop("rf must be aligned finite decimal simple daily returns.")
  }
  if (any(is.infinite(rr)) || any(rr[is.finite(rr)] < -1)) {
    stop("Invalid raw simple returns (possibly unconverted CRSP missing codes).")
  }
  .wrds_require_columns(terminal_events,
                        c("asset", "payoff_date", "payoff_return", "terminal_verified",
                          "source_id", "liquidation_convention"), "terminal_events")
  terminal_events$payoff_date <- .wrds_dates(terminal_events$payoff_date, "payoff_date")
  ledger <- list()
  li <- 0L
  for (asset in colnames(rr)) {
    ev <- terminal_events[as.character(terminal_events$asset) == asset &
                           terminal_events$payoff_date <= max(dates), , drop = FALSE]
    if (!nrow(ev)) next
    if (nrow(ev) != 1L) stop("Multiple terminal events for one selected sleeve: ", asset)
    if (!isTRUE(ev$terminal_verified) || !is.finite(ev$payoff_return) ||
        ev$payoff_return < -1 || is.na(ev$source_id) || !nzchar(ev$source_id) ||
        is.na(ev$liquidation_convention) || !nzchar(ev$liquidation_convention)) {
      stop("Unverified/incomplete terminal event for ", asset)
    }
    payoff <- match(ev$payoff_date, dates)
    if (is.na(payoff)) {
      stop("Terminal payoff is outside the selected month's observed evaluation dates for ", asset,
           "; review rebalance eligibility/calendar rather than create a whole-month cash investment.")
    }
    j <- match(asset, colnames(rr))
    if (!is.finite(rr[payoff, j]) ||
        abs(rr[payoff, j] - ev$payoff_return) > 1e-12 * max(1, abs(ev$payoff_return))) {
      stop("Terminal payoff must already appear once, exactly in the raw CIZ return panel: ", asset)
    }
    after <- which(dates > ev$payoff_date)
    if (length(after) && any(is.finite(rr[after, j]))) {
      stop("Post-terminal source returns conflict with cash continuation for ", asset)
    }
    if (length(after)) {
      rr[after, j] <- rf[after]
      li <- li + 1L
      ledger[[li]] <- data.frame(date = as.character(dates[after]), asset = asset,
                                 resolution = "verified_terminal_sleeve_to_cash",
                                 raw_return = rf[after], excess_return = 0,
                                 payoff_date = as.character(ev$payoff_date),
                                 source_id = as.character(ev$source_id),
                                 liquidation_convention = as.character(ev$liquidation_convention),
                                 stringsAsFactors = FALSE)
    }
  }
  missing <- which(!is.finite(rr), arr.ind = TRUE)
  unresolved <- if (nrow(missing)) {
    data.frame(date = as.character(dates[missing[, 1L]]), asset = colnames(rr)[missing[, 2L]],
               issue = "unresolved_out_of_sample_return", stringsAsFactors = FALSE)
  } else data.frame(date = character(), asset = character(), issue = character())
  excess <- sweep(rr, 1L, rf, `-`)
  list(ok = nrow(unresolved) == 0L, raw_returns = rr, excess_returns = excess,
       returns = if (return_type == "excess") excess else rr,
       resolutions = if (length(ledger)) do.call(rbind, ledger) else data.frame(
         date = character(), asset = character(), resolution = character(), raw_return = numeric(),
         excess_return = numeric(), payoff_date = character(), source_id = character(),
         liquidation_convention = character()), unresolved = unresolved)
}

wrds_daily_target_returns <- function(raw_returns, rf, weights) {
  rr <- as.matrix(raw_returns)
  if (!is.numeric(rr) || ncol(rr) != length(weights) || any(!is.finite(rr)) ||
      any(!is.finite(weights)) || abs(sum(weights) - 1) > 1e-10 ||
      length(rf) != nrow(rr) || any(!is.finite(rf))) stop("Invalid complete daily target inputs.")
  raw <- drop(rr %*% weights)
  excess <- drop(sweep(rr, 1L, rf, `-`) %*% weights)
  if (max(abs(raw - excess - rf)) > 1e-12 * max(1, max(abs(raw)))) {
    stop("Self-financing raw/excess identity failed.")
  }
  list(raw = raw, excess = excess, gross_wealth_factor = 1 + raw,
       insolvent = any(1 + raw <= 0))
}

.wrds_align_panel <- function(panel, calendar, assets, label) {
  if (length(setdiff(panel$assets, assets)) || length(setdiff(assets, panel$assets)) ||
      length(setdiff(panel$dates, calendar))) stop(label, " assets/calendar do not match the contract.")
  result <- matrix(NA_real_, length(calendar), length(assets), dimnames = list(NULL, assets))
  result[match(panel$dates, calendar), ] <- panel$returns[, match(assets, panel$assets), drop = FALSE]
  panel$dates <- calendar
  panel$returns <- result
  panel$assets <- assets
  panel
}

wrds_validate_valuation_ledger <- function(ledger, raw, quality, dates, assets) {
  # A documented valuation benchmark may carry the last available mark during a
  # halt, then retain the entire source cumulative return on resumption. These
  # are valuation observations, not an assertion that a halted asset was tradable.
  .wrds_require_columns(ledger, c("group_id", "asset", "date", "action", "source_raw_return",
    "valuation_raw_return", "source_quality", "valuation_quality", "previous_price_date",
    "source_duration_flag", "evidence_id", "evidence_url", "evidence_date", "rule_known_date"),
    "valuation adjustment ledger")
  if (!nrow(ledger)) stop("Adjusted valuation convention requires a nonempty ledger.")
  ledger$date <- .wrds_dates(ledger$date, "valuation ledger dates")
  ledger$previous_price_date <- .wrds_dates(ledger$previous_price_date, "previous price dates")
  evidence_date <- .wrds_dates(ledger$evidence_date, "evidence dates")
  known <- .wrds_dates(ledger$rule_known_date, "valuation rule known dates")
  if (any(evidence_date > ledger$date) || any(known > ledger$date) ||
      anyNA(ledger$asset) || anyDuplicated(paste(ledger$asset, ledger$date)) ||
      anyNA(ledger$group_id) || any(!nzchar(ledger$group_id)) ||
      anyNA(ledger$evidence_id) || any(!nzchar(ledger$evidence_id)) ||
      anyNA(ledger$evidence_url) || any(!grepl("^https://", ledger$evidence_url))) {
    stop("Invalid, duplicate or future-known valuation evidence.")
  }
  idx <- cbind(match(ledger$date, dates), match(ledger$asset, assets))
  if (anyNA(idx) || any(!is.finite(ledger$valuation_raw_return)) ||
      any(ledger$valuation_raw_return < -1) || any(ledger$valuation_quality != 1L) ||
      anyNA(ledger$valuation_quality) || anyNA(ledger$source_quality) ||
      any(ledger$source_quality != 0L) || any(!is.finite(raw[idx])) ||
      any(abs(raw[idx] - ledger$valuation_raw_return) > 1e-12) ||
      anyNA(quality[idx]) || any(quality[idx] != 1L)) stop("Valuation ledger does not match its panel/quality.")
  for (group in unique(ledger$group_id)) {
    block <- ledger[ledger$group_id == group, , drop = FALSE]
    block <- block[order(block$date), , drop = FALSE]
    halted <- block$action == "documented_halt_last_mark"
    resumed <- block$action == "resume_cumulative_source_return"
    if (length(unique(block$asset)) != 1L || length(unique(block$previous_price_date)) != 1L ||
        anyNA(halted) || anyNA(resumed) || any(!(halted | resumed)) || sum(resumed) != 1L ||
        !tail(resumed, 1L) || !any(halted) || any(!is.na(block$source_raw_return[halted])) ||
        any(block$valuation_raw_return[halted] != 0) ||
        !is.finite(block$source_raw_return[resumed]) ||
        !block$source_duration_flag[resumed] %in% paste0("P", 1:9)) {
      stop("Invalid documented halt/resumption group: ", group)
    }
    expected <- dates[dates > block$previous_price_date[1L] & dates <= max(block$date)]
    source_periods <- as.integer(sub("^P", "", block$source_duration_flag[resumed])) + 1L
    if (!identical(block$date, expected) || length(expected) != source_periods ||
        abs(prod(1 + block$valuation_raw_return) - (1 + block$source_raw_return[resumed])) > 1e-12) {
      stop("Valuation adjustment must cover the whole price gap and preserve its compounded source return.")
    }
  }
  invisible(TRUE)
}

audit_wrds_empirical_data <- function(train_file, test_file, out_dir, cfg = list(), months = NULL) {
  pc <- portfolio_defaults(cfg)
  if (!identical(pc$missing_policy, "error") || !pc$return_type %in% c("raw", "excess")) {
    stop("WRDS contract requires missing_policy='error' and return_type raw or excess.")
  }
  folder <- pc$contract_dir
  if (!is.character(folder) || length(folder) != 1L || is.na(folder) || !nzchar(folder)) {
    stop("WRDS contract_dir must name the completed source-contract directory.")
  }
  if (!grepl("^([A-Za-z]:[/\\\\]|/|\\\\\\\\)", folder) && exists(".code2_root", inherits = TRUE)) {
    folder <- file.path(get(".code2_root", inherits = TRUE), folder)
  }
  names_required <- c("source_manifest.json", "membership.csv", "calendar.csv", "risk_free.csv",
                      "known_inactive.csv", "terminal_events.csv", "daily_return_validity.csv")
  files <- setNames(file.path(folder, names_required), sub("[.][^.]*$", "", names_required))
  if (any(!file.exists(files))) stop("WRDS contract incomplete; missing: ", paste(names_required[!file.exists(files)], collapse = ", "))
  manifest <- jsonlite::fromJSON(files[["source_manifest"]])
  required_values <- c(schema = "wrds_ciz_daily_v1", return_units = "decimal", rf_units = "decimal",
                       terminal_policy = "verified_final_valuation_then_cash")
  for (nm in names(required_values)) if (!identical(manifest[[nm]], unname(required_values[[nm]]))) {
    stop("WRDS source manifest must declare ", nm, "='", required_values[[nm]], "'.")
  }
  if (length(manifest$return_convention) != 1L ||
      !manifest$return_convention %in% c("CIZ_source_date", "CIZ_source_date_with_documented_valuation")) {
    stop("Unsupported WRDS return valuation convention.")
  }
  if (is.null(manifest$extraction_utc) || is.null(manifest$source_tables) ||
      !length(manifest$source_tables) || any(!nzchar(manifest$source_tables))) {
    stop("WRDS source manifest needs extraction_utc and source_tables provenance.")
  }
  read_tab <- function(role) read.csv(files[[role]], stringsAsFactors = FALSE, check.names = FALSE,
                                     na.strings = c("", "NA", "NaN"))
  membership <- read_tab("membership")
  inactive <- read_tab("known_inactive")
  events <- read_tab("terminal_events")
  .wrds_require_columns(membership, c("asset", "start", "ending"), "membership")
  .wrds_require_columns(inactive, c("asset", "inactive_from", "known_date", "evidence_id"), "known_inactive")
  .wrds_require_columns(events, c("asset", "payoff_date", "payoff_return", "terminal_verified",
                                 "source_id", "liquidation_convention"), "terminal_events")
  if (!is.logical(events$terminal_verified)) stop("terminal_verified must be literal TRUE/FALSE, not a numeric flag.")
  events$payoff_date <- .wrds_dates(events$payoff_date, "payoff_date")
  cal <- read_tab("calendar")
  .wrds_require_columns(cal, "date", "calendar")
  calendar <- .wrds_dates(cal$date, "calendar")
  if (!length(calendar) || anyDuplicated(calendar) || is.unsorted(calendar, strictly = TRUE)) {
    stop("Independent market calendar must have unique increasing dates.")
  }
  risk_free <- read_tab("risk_free")
  .wrds_require_columns(risk_free, c("date", "rf"), "risk_free")
  rf_dates <- .wrds_dates(risk_free$date, "rf dates")
  if (anyDuplicated(rf_dates) || !is.numeric(risk_free$rf) ||
      !setequal(rf_dates, calendar)) stop("Risk-free dates must exactly cover the independent calendar.")
  rf <- risk_free$rf[match(calendar, rf_dates)]
  if (any(!is.finite(rf)) || any(rf < -1)) stop("Invalid daily decimal risk-free return.")
  train <- portfolio_read_returns(train_file)
  test <- portfolio_read_returns(test_file)
  assets <- train$assets
  train <- .wrds_align_panel(train, calendar, assets, "train")
  test <- .wrds_align_panel(test, calendar, assets, "test")
  quality <- .wrds_align_panel(portfolio_read_returns(files[["daily_return_validity"]]), calendar, assets, "daily_return_validity")$returns
  if (any(!is.na(quality) & !quality %in% c(0, 1, 2))) {
    stop("Return validity codes must be 0=unusable, 1=verified one-day, 2=source delist convention, or NA=no observation.")
  }
  if (any(is.finite(train$returns) & is.na(quality)) || any(is.finite(test$returns) & is.na(quality))) {
    stop("Finite source returns lack reviewed duration/validity flags.")
  }
  for (panel in list(train, test)) if (any(panel$returns[is.finite(panel$returns)] < -1)) {
    stop("Raw source simple return below -1; convert CRSP missing codes before import.")
  }
  valuation_rows <- 0L
  if (identical(manifest$return_convention, "CIZ_source_date_with_documented_valuation")) {
    ledger_file <- file.path(folder, "valuation_adjustments.csv")
    if (!file.exists(ledger_file)) stop("Adjusted valuation source requires valuation_adjustments.csv.")
    valuation_ledger <- read.csv(ledger_file, stringsAsFactors = FALSE, check.names = FALSE,
                                 na.strings = c("", "NA", "NaN"))
    wrds_validate_valuation_ledger(valuation_ledger, train$returns, quality, calendar, assets)
    wrds_validate_valuation_ledger(valuation_ledger, test$returns, quality, calendar, assets)
    valuation_rows <- nrow(valuation_ledger)
    files <- c(files, valuation_adjustments = ledger_file)
  }
  unusable <- !is.na(quality) & quality == 0
  source_unusable_cells <- sum(is.finite(test$returns) & unusable)
  train$returns[unusable] <- NA_real_
  test$returns[unusable] <- NA_real_
  # Inputs are raw (before rf subtraction) source-date returns, with any explicitly
  # declared/documented valuation ledger already applied, even for excess output.
  if (pc$return_type == "excess") train$returns <- sweep(train$returns, 1L, rf, `-`)
  if (is.null(months)) months <- portfolio_months(pc$start, pc$end)
  months <- .wrds_dates(months, "months")
  if (!length(months) || any(format(months, "%d") != "01") || anyDuplicated(months)) stop("Invalid requested months.")
  months <- sort(months)
  first_needed <- seq(min(months), by = "-1 month", length.out = pc$train_months + 1L)[pc$train_months + 1L]
  expected_months <- format(seq(first_needed, max(months), by = "month"), "%Y-%m")
  if (length(setdiff(expected_months, unique(format(calendar, "%Y-%m"))))) {
    stop("Independent market calendar lacks a requested training/evaluation month.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  coverage <- missing <- universes <- universe_rows <- selections <- resolutions <- errors <- vector("list", length(months))
  test_raw <- test$returns
  # Store the actual evaluation return convention in the existing portfolio interface.
  if (pc$return_type == "excess") test$returns <- sweep(test$returns, 1L, rf, `-`)
  for (i in seq_along(months)) {
    month <- months[i]
    next_month <- seq(month, by = "month", length.out = 2L)[2L]
    u <- wrds_month_universe(train$returns, calendar, membership, calendar, month,
                             pc$train_months, inactive)
    vi <- which(calendar >= month & calendar < next_month & calendar >= as.Date(pc$start) & calendar <= as.Date(pc$end))
    selected <- u$assets
    before <- test_raw[vi, u$columns, drop = FALSE]
    terminal_error <- ""
    filled <- NULL
    if (length(vi) && length(selected)) {
      # A payoff row must be the explicitly marked CIZ terminal convention row.
      ev_month <- events[events$asset %in% selected & as.Date(events$payoff_date) >= min(calendar[vi]) &
                           as.Date(events$payoff_date) <= max(calendar[vi]), , drop = FALSE]
      if (nrow(ev_month)) {
        idx <- cbind(match(as.Date(ev_month$payoff_date), calendar), match(ev_month$asset, assets))
        if (anyNA(idx) || any(is.na(quality[idx]) | quality[idx] != 2)) {
          terminal_error <- "Reviewed terminal event is not on a CIZ terminal-convention source row."
        }
      }
      if (!nzchar(terminal_error)) {
        got <- tryCatch(wrds_apply_terminal_cash(before, calendar[vi], rf[vi], events,
                                                 return_type = pc$return_type), error = identity)
        if (inherits(got, "error")) terminal_error <- conditionMessage(got) else filled <- got
      }
    }
    if (!is.null(filled)) {
      test$returns[vi, u$columns] <- filled$returns
      missing[[i]] <- filled$unresolved
      missing[[i]]$month <- rep(as.character(month), nrow(missing[[i]]))
      resolutions[[i]] <- filled$resolutions
      resolutions[[i]]$month <- rep(as.character(month), nrow(resolutions[[i]]))
    } else {
      bad <- which(!is.finite(before), arr.ind = TRUE)
      missing[[i]] <- data.frame(date = as.character(calendar[vi][bad[, 1L]]),
                                  asset = selected[bad[, 2L]], issue = rep("unresolved_out_of_sample_return", nrow(bad)),
                                  month = rep(as.character(month), nrow(bad)))
      resolutions[[i]] <- NULL
    }
    status <- if (length(selected) < 2L) "empty_universe" else if (!length(vi)) "no_evaluation_dates" else
      if (nzchar(terminal_error)) "event_validation_error" else if (nrow(missing[[i]])) "missing_test_returns" else "ok"
    coverage[[i]] <- data.frame(month = as.character(month), train_start = as.character(u$training_start),
                                train_end_exclusive = as.character(month), train_rows = length(u$train_rows),
                                missing_training_months = 0L, missing_training_month_labels = "",
                                selected_assets = length(selected), evaluation_rows = length(vi),
                                missing_evaluation_dates = 0L, original_missing_test_cells = sum(!is.finite(before)),
                                resolved_cash_cells = if (is.null(filled)) 0L else nrow(filled$resolutions),
                                missing_test_cells = nrow(missing[[i]]),
                                assets_with_missing_test = length(unique(missing[[i]]$asset)), status = status)
    universes[[i]] <- list(month = month, train_rows = u$train_rows, test_rows = vi,
                            asset_columns = u$columns, assets = selected)
    universe_rows[[i]] <- data.frame(month = rep(as.character(month), length(selected)), asset = selected)
    selections[[i]] <- cbind(month = as.character(month), u$selection_audit)
    errors[[i]] <- if (nzchar(terminal_error)) data.frame(month = as.character(month), error = terminal_error) else NULL
  }
  names(universes) <- as.character(months)
  coverage <- do.call(rbind, coverage)
  missing <- do.call(rbind, missing)
  universe_rows <- do.call(rbind, universe_rows)
  resolved <- do.call(rbind, resolutions)
  event_errors <- do.call(rbind, errors)
  if (is.null(resolved)) resolved <- data.frame(month = character(), date = character(), asset = character(), resolution = character())
  if (is.null(event_errors)) event_errors <- data.frame(month = character(), error = character())
  provenance <- portfolio_file_provenance(c(train = train_file, test = test_file, files))
  provenance$return_type <- pc$return_type
  portfolio_csv(coverage, file.path(out_dir, "month_coverage.csv"))
  portfolio_csv(missing, file.path(out_dir, "missing_test_returns.csv"))
  portfolio_csv(universe_rows, file.path(out_dir, "selected_universe.csv"))
  portfolio_csv(do.call(rbind, selections), file.path(out_dir, "universe_selection_reasons.csv"))
  portfolio_csv(resolved, file.path(out_dir, "terminal_cash_resolutions.csv"))
  portfolio_csv(event_errors, file.path(out_dir, "event_validation_errors.csv"))
  portfolio_csv(provenance, file.path(out_dir, "data_provenance.csv"))
  summary <- list(ok = all(coverage$status == "ok"), evaluation_months = nrow(coverage),
                   missing_test_cells = nrow(missing), months_with_missing = sum(coverage$missing_test_cells > 0L),
                   original_missing_test_cells = sum(coverage$original_missing_test_cells),
                   resolved_terminal_cash_cells = nrow(resolved), source_unusable_cells = source_unusable_cells,
                   documented_valuation_adjustment_rows = valuation_rows,
                   train_shape = dim(train$returns), test_shape = dim(test$returns),
                   return_type = pc$return_type, source_contract = "wrds_ciz_v1", source_manifest = manifest,
                   universe_rule = "Continuous prior calendar-window membership, finite verified training returns, known-status at rebalance; no future screen.",
                   training_calendar_rule = "Independent CRSP calendar, exact daily alignment.",
                   cash_rule = "After verified CIZ final valuation, same target sleeve holds cash; original terminal return counted once.",
                   no_future_universe_screening = TRUE, missing_policy = "error")
  portfolio_atomic_rds(summary, file.path(out_dir, "audit_summary.rds"))
  list(ok = summary$ok, summary = summary, coverage = coverage, missing = missing,
       universes = universes, provenance = provenance, train = train, test = test)
}


# ----- reporting.R -----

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


# ----- documented_supplements.R -----

# Narrow, independently versioned empirical supplement. No simulated estimator
# or tuning code is changed. The only supported external cells are the reviewed
# WAMU OTC transition and Safeway's disclosed merger-date CVR fair values.
supplement_read <- function(path) {
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "",
           colClasses = "character")
}
supplement_number <- function(x) suppressWarnings(as.numeric(x))
supplement_assert <- function(ok, message) {
  if (length(ok) != 1L || is.na(ok) || !ok) stop(message, call. = FALSE)
}
supplement_close <- function(x, y, tol = 1e-12) {
  length(x) == length(y) && all(is.finite(x)) && all(is.finite(y)) &&
    all(abs(x - y) <= tol * pmax(1, abs(x), abs(y)))
}
supplement_inputs <- function(folder) {
  source_dir <- file.path(folder, "supplement_sources")
  index_file <- file.path(source_dir, "FILES_SHA256.csv")
  index <- supplement_read(index_file)
  supplement_assert(all(c("path", "bytes", "sha256") %in% names(index)) &&
    nrow(index) > 0L && !anyDuplicated(index$path) &&
    !any(grepl("(^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)|\\\\)", index$path)), "Invalid supplement source index.")
  paths <- file.path(source_dir, index$path)
  supplement_assert(all(file.exists(paths)), "Missing supplement source evidence.")
  for (i in seq_along(paths)) supplement_assert(
    file.info(paths[i])$size == as.numeric(index$bytes[i]) &&
    identical(digest::digest(paths[i], file = TRUE, algo = "sha256"), index$sha256[i]),
    paste("Supplement source identity mismatch:", index$path[i]))
  get <- function(path) {
    supplement_assert(path %in% index$path, paste("Unindexed evidence:", path))
    supplement_read(file.path(source_dir, path))
  }
  list(get = get, paths = c(source_index = index_file, setNames(paths, paste0("supplement_", index$path))))
}

supplement_expected <- function(folder) {
  inputs <- supplement_inputs(folder)
  daily <- inputs$get("wamu_compustat/comp_daily.csv")
  issue <- daily[daily$gvkey == "016243" & daily$iid == "01", , drop = FALSE]
  issue <- issue[order(issue$datadate), , drop = FALSE]
  expected_dates <- c("2008-09-22", "2008-09-23", "2008-09-24", "2008-09-25", "2008-09-26",
                      "2008-09-29", "2008-09-30", "2008-10-01", "2008-10-02", "2008-10-03")
  supplement_assert(identical(issue$datadate, expected_dates) &&
    all(issue$cusip == "939322103") && all(issue$curcdd == "USD") &&
    all(issue$prcstd == "3") && all(supplement_number(issue$cshtrd) > 0),
    "WAMU same-issue dates/currency/price-status/volume evidence failed.")
  lookup <- inputs$get("wamu_lookups/price_status_lookup.csv")
  supplement_assert(identical(lookup$prcstddesc[lookup$prcstdcd == "3"], "High, Low, Close"),
                    "Price status 3 lacks the archived vendor close definition.")
  links <- inputs$get("wamu_compustat/ccm_links.csv")
  link <- links[links$gvkey == "016243" & links$liid == "01" & links$lpermno == "81593", , drop = FALSE]
  supplement_assert(nrow(link) == 1L && link$linktype == "LC" && link$linkprim == "P" &&
    link$linkdt <= "2008-09-22" && link$linkenddt == "2008-09-26", "WAMU dated CCM bridge failed.")
  names <- inputs$get("wamu_followup/legacy_dsenames.csv")
  after <- names[names$namedt == "2008-09-29", , drop = FALSE]
  supplement_assert(nrow(after) == 1L && after$permno == "81593" && after$ncusip == "93932210" &&
    after$shrcd == "11" && after$nameendt >= "2008-09-30", "WAMU post-exchange common issue identity failed.")
  legacy <- inputs$get("wamu_followup/legacy_dsf.csv")
  pre <- match(expected_dates[1:5], legacy$date)
  prices <- supplement_number(issue$prccd)
  adjustment <- supplement_number(issue$ajexdi)
  total_factor <- supplement_number(issue$trfd)
  supplement_assert(!anyNA(pre) && supplement_close(prices[1:5], abs(supplement_number(legacy$prc[pre]))),
                    "Compustat/CRSP overlapping price basis differs.")
  supplement_assert(all(is.finite(prices) & prices > 0) && all(adjustment == 1) &&
    all(total_factor == total_factor[1]) && all(is.finite(total_factor) & total_factor > 0),
    "WAMU price/adjustment/total-return factors need further corporate-action review.")
  index <- (prices / adjustment) * total_factor
  computed <- index[-1L] / index[-length(index)] - 1
  supplement_assert(supplement_close(computed[1:4], supplement_number(legacy$ret[pre[2:5]]), 5.1e-7),
                    "Compustat/CRSP overlapping returns differ beyond six-decimal source precision.")
  wamu_returns <- computed[match(c("2008-09-29", "2008-09-30"), issue$datadate[-1L])]
  supplement_assert(supplement_close(prod(1 + wamu_returns), index[7] / index[5]),
                    "WAMU two-day total-return compounding failed.")

  values <- inputs$get("safeway/merger_date_fair_values.csv")
  supplement_assert(identical(values$component, c("cash", "PDC_CVR", "Casa_Ley_CVR")) &&
    identical(values$valuation_date, rep("2015-01-30", 3)) && all(values$currency == "USD") &&
    supplement_close(supplement_number(values$value_per_share), c(34.92, .0488, 1.0149)),
    "Safeway contemporaneous disclosed fair-value components differ from reviewed evidence.")
  original <- inputs$get("focused_76149/focused_76149.csv")
  payoff <- original[original$permno == "76149" & original$dlycaldt == "2015-01-30", , drop = FALSE]
  supplement_assert(nrow(payoff) == 1 && payoff$dlydelflg == "Y" && payoff$dlyretmissflg == "MV" &&
    payoff$dlyprevdt == "2015-01-29" && supplement_close(supplement_number(payoff$dlyprevprc), 35.1) &&
    supplement_close(supplement_number(payoff$dlynonorddivamt), 34.92) &&
    supplement_close(supplement_number(payoff$dlyorddivamt), 0) &&
    supplement_close(supplement_number(payoff$dlyprc), 0) &&
    supplement_close(supplement_number(payoff$dlyret), 34.92 / 35.1 - 1, 5.1e-7),
    "Safeway source cash/previous price/MV evidence mismatch.")
  final_value <- sum(supplement_number(values$value_per_share))
  safeway_return <- final_value / supplement_number(payoff$dlyprevprc) - 1
  ledger <- data.frame(asset = c("perm_81593", "perm_81593", "perm_76149"),
    date = c("2008-09-29", "2008-09-30", "2015-01-30"),
    action = c("external_observed_total_return", "external_observed_total_return", "disclosed_terminal_fair_value"),
    source_raw_return = c(NA_real_, NA_real_, supplement_number(payoff$dlyret)),
    supplement_raw_return = c(wamu_returns, safeway_return),
    source_quality = 0L, supplement_quality = c(1L, 1L, 2L),
    evidence_date = c("2008-09-29", "2008-09-30", "2015-01-30"),
    information_basis = c(rep("Historical observation date; current 2026-11-24 WRDS vendor vintage, not a 2008 publication snapshot", 2),
      "Issuer merger-date announcement published 2015-01-30 at 08:35 ET; before the valuation close"),
    source_id = c("comp.secd:016243:01:2008-09-29", "comp.secd:016243:01:2008-09-30",
                  "SEC:86144:000119312515027415:EX99.1:2015-01-30"),
    interpretation = c(rep("Observed OTC total return; preserved issue identity and original CRSP missing flags", 2),
      "Nontransferable CVR disclosed tax fair value; valuation benchmark, not tradable cash or actual later payout"),
    stringsAsFactors = FALSE)
  list(ledger = ledger, source_files = inputs$paths,
       wamu_two_day_return = prod(1 + wamu_returns) - 1,
       safeway_final_fair_value = final_value)
}

validate_documented_supplements <- function(folder, raw, quality, dates, assets, events) {
  source_manifest <- jsonlite::fromJSON(file.path(folder, "source_manifest.json"))
  supplement_assert(identical(source_manifest$schema, "wrds_documented_daily_v2") &&
    identical(source_manifest$external_source_index_sha256,
      digest::digest(file.path(folder, "supplement_sources", "FILES_SHA256.csv"), file = TRUE, algo = "sha256")),
    "Supplement source index differs from the contract manifest anchor.")
  expected <- supplement_expected(folder)
  ledger_file <- file.path(folder, "external_supplements.csv")
  ledger <- read.csv(ledger_file, stringsAsFactors = FALSE, na.strings = "")
  target <- expected$ledger
  supplement_assert(identical(names(ledger), names(target)) && nrow(ledger) == 3L,
                    "Unsupported external supplement ledger structure.")
  for (name in setdiff(names(target), c("source_raw_return", "supplement_raw_return"))) {
    supplement_assert(identical(as.character(ledger[[name]]), as.character(target[[name]])),
                      paste("Supplement ledger differs:", name))
  }
  supplement_assert(identical(is.na(ledger$source_raw_return), is.na(target$source_raw_return)) &&
    supplement_close(ledger$source_raw_return[!is.na(target$source_raw_return)],
                     target$source_raw_return[!is.na(target$source_raw_return)]) &&
    supplement_close(ledger$supplement_raw_return, target$supplement_raw_return),
    "Supplement returns do not follow their archived source formula.")
  idx <- cbind(match(as.Date(target$date), dates), match(target$asset, assets))
  supplement_assert(!anyNA(idx) && supplement_close(raw[idx], target$supplement_raw_return) &&
    identical(as.integer(quality[idx]), as.integer(target$supplement_quality)), "Supplement panel/quality mismatch.")
  original <- .wrds_align_panel(portfolio_read_returns(file.path(folder, "raw_ciz_unadjusted_returns.csv")),
                                 dates, assets, "original CIZ")$returns
  supplement_assert(identical(is.na(original[idx]), is.na(target$source_raw_return)) &&
    supplement_close(original[idx][!is.na(target$source_raw_return)],
                     target$source_raw_return[!is.na(target$source_raw_return)]), "Original CIZ cells were not preserved.")
  halt <- read.csv(file.path(folder, "valuation_adjustments.csv"), stringsAsFactors = FALSE)
  supplement_assert(nrow(halt) == 2L && identical(sort(paste(halt$date, halt$asset)),
    c("2020-11-06 perm_76841", "2020-11-09 perm_76841")), "Only the reviewed BIIB halt cells are supported.")
  halt_idx <- cbind(match(as.Date(halt$date), dates), match(halt$asset, assets))
  supplement_assert(!anyNA(halt_idx) && identical(is.na(original[halt_idx]), is.na(halt$source_raw_return)) &&
    supplement_close(original[halt_idx][!is.na(halt$source_raw_return)],
                     halt$source_raw_return[!is.na(halt$source_raw_return)]),
    "Halt source return differs from the preserved original CIZ panel.")
  allowed <- c(paste(target$date, target$asset), paste(halt$date, halt$asset))
  changed <- which(xor(is.na(original), is.na(raw)) |
    (!is.na(original) & !is.na(raw) & abs(original - raw) > 1e-12), arr.ind = TRUE)
  supplement_assert(all(paste(as.character(dates[changed[, 1L]]), assets[changed[, 2L]]) %in% allowed),
                    "Unrecorded changes outside the two reviewed halt cells and three supplement cells.")
  original_quality_file <- file.path(folder, "original_ciz_return_validity.csv")
  original_quality <- .wrds_align_panel(portfolio_read_returns(original_quality_file),
                                         dates, assets, "original CIZ validity")$returns
  quality_changed <- which(xor(is.na(original_quality), is.na(quality)) |
    (!is.na(original_quality) & !is.na(quality) & original_quality != quality), arr.ind = TRUE)
  supplement_assert(all(paste(as.character(dates[quality_changed[, 1L]]), assets[quality_changed[, 2L]]) %in% allowed) &&
    identical(as.integer(original_quality[idx]), as.integer(target$source_quality)) &&
    identical(as.integer(original_quality[halt_idx]), as.integer(halt$source_quality)),
    "Unrecorded original validity changes or incorrect supplement source quality.")
  safeway <- events[events$asset == "perm_76149" & events$payoff_date == as.Date("2015-01-30"), , drop = FALSE]
  supplement_assert(nrow(safeway) == 1L && isTRUE(safeway$terminal_verified) &&
    supplement_close(safeway$payoff_return, target$supplement_raw_return[3]) &&
    safeway$source_id == target$source_id[3] && grepl("nontransferable", safeway$liquidation_convention),
    "Safeway terminal event lacks its explicit nontradable fair-value convention.")
  list(rows = nrow(ledger), files = c(external_supplements = ledger_file,
       original_ciz_returns = file.path(folder, "raw_ciz_unadjusted_returns.csv"),
       original_ciz_validity = original_quality_file, expected$source_files))
}


# ----- documented_data.R -----

# Native documented WRDS data contract: source evidence, monthly universe,
# terminal valuations, cash continuation and excess-return conversion.
audit_wrds_documented_data <- function(train_file, test_file, out_dir, cfg = list(), months = NULL) {
  pc <- portfolio_defaults(cfg)
  if (!identical(pc$missing_policy, "error") || !pc$return_type %in% c("raw", "excess")) {
    stop("WRDS contract requires missing_policy='error' and return_type raw or excess.")
  }
  folder <- pc$contract_dir
  if (!is.character(folder) || length(folder) != 1L || is.na(folder) || !nzchar(folder)) {
    stop("WRDS contract_dir must name the completed source-contract directory.")
  }
  if (!grepl("^([A-Za-z]:[/\\\\]|/|\\\\\\\\)", folder) && exists(".code2_root", inherits = TRUE)) {
    folder <- file.path(get(".code2_root", inherits = TRUE), folder)
  }
  names_required <- c("source_manifest.json", "membership.csv", "calendar.csv", "risk_free.csv",
                      "known_inactive.csv", "terminal_events.csv", "daily_return_validity.csv")
  files <- setNames(file.path(folder, names_required), sub("[.][^.]*$", "", names_required))
  if (any(!file.exists(files))) stop("WRDS contract incomplete; missing: ", paste(names_required[!file.exists(files)], collapse = ", "))
  manifest <- jsonlite::fromJSON(files[["source_manifest"]])
  required_values <- c(schema = "wrds_documented_daily_v2", return_units = "decimal", rf_units = "decimal",
                       terminal_policy = "verified_final_valuation_then_cash")
  for (nm in names(required_values)) if (!identical(manifest[[nm]], unname(required_values[[nm]]))) {
    stop("WRDS source manifest must declare ", nm, "='", required_values[[nm]], "'.")
  }
  if (length(manifest$return_convention) != 1L ||
      !identical(manifest$return_convention, "CIZ_with_documented_valuation_and_external_sources")) {
    stop("Unsupported WRDS return valuation convention.")
  }
  if (is.null(manifest$extraction_utc) || is.null(manifest$source_tables) ||
      !length(manifest$source_tables) || any(!nzchar(manifest$source_tables))) {
    stop("WRDS source manifest needs extraction_utc and source_tables provenance.")
  }
  read_tab <- function(role) read.csv(files[[role]], stringsAsFactors = FALSE, check.names = FALSE,
                                     na.strings = c("", "NA", "NaN"))
  membership <- read_tab("membership")
  inactive <- read_tab("known_inactive")
  events <- read_tab("terminal_events")
  .wrds_require_columns(membership, c("asset", "start", "ending"), "membership")
  .wrds_require_columns(inactive, c("asset", "inactive_from", "known_date", "evidence_id"), "known_inactive")
  .wrds_require_columns(events, c("asset", "payoff_date", "payoff_return", "terminal_verified",
                                 "source_id", "liquidation_convention"), "terminal_events")
  if (!is.logical(events$terminal_verified)) stop("terminal_verified must be literal TRUE/FALSE, not a numeric flag.")
  events$payoff_date <- .wrds_dates(events$payoff_date, "payoff_date")
  cal <- read_tab("calendar")
  .wrds_require_columns(cal, "date", "calendar")
  calendar <- .wrds_dates(cal$date, "calendar")
  if (!length(calendar) || anyDuplicated(calendar) || is.unsorted(calendar, strictly = TRUE)) {
    stop("Independent market calendar must have unique increasing dates.")
  }
  risk_free <- read_tab("risk_free")
  .wrds_require_columns(risk_free, c("date", "rf"), "risk_free")
  rf_dates <- .wrds_dates(risk_free$date, "rf dates")
  if (anyDuplicated(rf_dates) || !is.numeric(risk_free$rf) ||
      !setequal(rf_dates, calendar)) stop("Risk-free dates must exactly cover the independent calendar.")
  rf <- risk_free$rf[match(calendar, rf_dates)]
  if (any(!is.finite(rf)) || any(rf < -1)) stop("Invalid daily decimal risk-free return.")
  train <- portfolio_read_returns(train_file)
  test <- portfolio_read_returns(test_file)
  assets <- train$assets
  train <- .wrds_align_panel(train, calendar, assets, "train")
  test <- .wrds_align_panel(test, calendar, assets, "test")
  quality <- .wrds_align_panel(portfolio_read_returns(files[["daily_return_validity"]]), calendar, assets, "daily_return_validity")$returns
  if (any(!is.na(quality) & !quality %in% c(0, 1, 2))) {
    stop("Return validity codes must be 0=unusable, 1=verified one-day, 2=source delist convention, or NA=no observation.")
  }
  if (any(is.finite(train$returns) & is.na(quality)) || any(is.finite(test$returns) & is.na(quality))) {
    stop("Finite source returns lack reviewed duration/validity flags.")
  }
  for (panel in list(train, test)) if (any(panel$returns[is.finite(panel$returns)] < -1)) {
    stop("Raw source simple return below -1; convert CRSP missing codes before import.")
  }
  valuation_rows <- 0L
  if (identical(manifest$return_convention, "CIZ_with_documented_valuation_and_external_sources")) {
    ledger_file <- file.path(folder, "valuation_adjustments.csv")
    if (!file.exists(ledger_file)) stop("Adjusted valuation source requires valuation_adjustments.csv.")
    valuation_ledger <- read.csv(ledger_file, stringsAsFactors = FALSE, check.names = FALSE,
                                 na.strings = c("", "NA", "NaN"))
    wrds_validate_valuation_ledger(valuation_ledger, train$returns, quality, calendar, assets)
    wrds_validate_valuation_ledger(valuation_ledger, test$returns, quality, calendar, assets)
    valuation_rows <- nrow(valuation_ledger)
    files <- c(files, valuation_adjustments = ledger_file)
  }
  supplement_check <- validate_documented_supplements(folder, train$returns, quality, calendar, assets, events)
  if (!identical(train$returns, test$returns)) {
    validate_documented_supplements(folder, test$returns, quality, calendar, assets, events)
  }
  files <- c(files, supplement_check$files)
  unusable <- !is.na(quality) & quality == 0
  source_unusable_cells <- sum(is.finite(test$returns) & unusable)
  train$returns[unusable] <- NA_real_
  test$returns[unusable] <- NA_real_
  # Inputs are raw (before rf subtraction) source-date returns, with any explicitly
  # declared/documented valuation ledger already applied, even for excess output.
  if (pc$return_type == "excess") train$returns <- sweep(train$returns, 1L, rf, `-`)
  if (is.null(months)) months <- portfolio_months(pc$start, pc$end)
  months <- .wrds_dates(months, "months")
  if (!length(months) || any(format(months, "%d") != "01") || anyDuplicated(months)) stop("Invalid requested months.")
  months <- sort(months)
  first_needed <- seq(min(months), by = "-1 month", length.out = pc$train_months + 1L)[pc$train_months + 1L]
  expected_months <- format(seq(first_needed, max(months), by = "month"), "%Y-%m")
  if (length(setdiff(expected_months, unique(format(calendar, "%Y-%m"))))) {
    stop("Independent market calendar lacks a requested training/evaluation month.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  coverage <- missing <- universes <- universe_rows <- selections <- resolutions <- errors <- vector("list", length(months))
  test_raw <- test$returns
  # Store the actual evaluation return convention in the existing portfolio interface.
  if (pc$return_type == "excess") test$returns <- sweep(test$returns, 1L, rf, `-`)
  for (i in seq_along(months)) {
    month <- months[i]
    next_month <- seq(month, by = "month", length.out = 2L)[2L]
    u <- wrds_month_universe(train$returns, calendar, membership, calendar, month,
                             pc$train_months, inactive)
    vi <- which(calendar >= month & calendar < next_month & calendar >= as.Date(pc$start) & calendar <= as.Date(pc$end))
    selected <- u$assets
    before <- test_raw[vi, u$columns, drop = FALSE]
    terminal_error <- ""
    filled <- NULL
    if (length(vi) && length(selected)) {
      # A payoff row must be the explicitly marked CIZ terminal convention row.
      ev_month <- events[events$asset %in% selected & as.Date(events$payoff_date) >= min(calendar[vi]) &
                           as.Date(events$payoff_date) <= max(calendar[vi]), , drop = FALSE]
      if (nrow(ev_month)) {
        idx <- cbind(match(as.Date(ev_month$payoff_date), calendar), match(ev_month$asset, assets))
        if (anyNA(idx) || any(is.na(quality[idx]) | quality[idx] != 2)) {
          terminal_error <- "Reviewed terminal event is not on a CIZ terminal-convention source row."
        }
      }
      if (!nzchar(terminal_error)) {
        got <- tryCatch(wrds_apply_terminal_cash(before, calendar[vi], rf[vi], events,
                                                 return_type = pc$return_type), error = identity)
        if (inherits(got, "error")) terminal_error <- conditionMessage(got) else filled <- got
      }
    }
    if (!is.null(filled)) {
      test$returns[vi, u$columns] <- filled$returns
      missing[[i]] <- filled$unresolved
      missing[[i]]$month <- rep(as.character(month), nrow(missing[[i]]))
      resolutions[[i]] <- filled$resolutions
      resolutions[[i]]$month <- rep(as.character(month), nrow(resolutions[[i]]))
    } else {
      bad <- which(!is.finite(before), arr.ind = TRUE)
      missing[[i]] <- data.frame(date = as.character(calendar[vi][bad[, 1L]]),
                                  asset = selected[bad[, 2L]], issue = rep("unresolved_out_of_sample_return", nrow(bad)),
                                  month = rep(as.character(month), nrow(bad)))
      resolutions[[i]] <- NULL
    }
    status <- if (length(selected) < 2L) "empty_universe" else if (!length(vi)) "no_evaluation_dates" else
      if (nzchar(terminal_error)) "event_validation_error" else if (nrow(missing[[i]])) "missing_test_returns" else "ok"
    coverage[[i]] <- data.frame(month = as.character(month), train_start = as.character(u$training_start),
                                train_end_exclusive = as.character(month), train_rows = length(u$train_rows),
                                missing_training_months = 0L, missing_training_month_labels = "",
                                selected_assets = length(selected), evaluation_rows = length(vi),
                                missing_evaluation_dates = 0L, original_missing_test_cells = sum(!is.finite(before)),
                                resolved_cash_cells = if (is.null(filled)) 0L else nrow(filled$resolutions),
                                missing_test_cells = nrow(missing[[i]]),
                                assets_with_missing_test = length(unique(missing[[i]]$asset)), status = status)
    universes[[i]] <- list(month = month, train_rows = u$train_rows, test_rows = vi,
                            asset_columns = u$columns, assets = selected)
    universe_rows[[i]] <- data.frame(month = rep(as.character(month), length(selected)), asset = selected)
    selections[[i]] <- cbind(month = as.character(month), u$selection_audit)
    errors[[i]] <- if (nzchar(terminal_error)) data.frame(month = as.character(month), error = terminal_error) else NULL
  }
  names(universes) <- as.character(months)
  coverage <- do.call(rbind, coverage)
  missing <- do.call(rbind, missing)
  universe_rows <- do.call(rbind, universe_rows)
  resolved <- do.call(rbind, resolutions)
  event_errors <- do.call(rbind, errors)
  if (is.null(resolved)) resolved <- data.frame(month = character(), date = character(), asset = character(), resolution = character())
  if (is.null(event_errors)) event_errors <- data.frame(month = character(), error = character())
  provenance <- portfolio_file_provenance(c(train = train_file, test = test_file, files))
  provenance$return_type <- pc$return_type
  portfolio_csv(coverage, file.path(out_dir, "month_coverage.csv"))
  portfolio_csv(missing, file.path(out_dir, "missing_test_returns.csv"))
  portfolio_csv(universe_rows, file.path(out_dir, "selected_universe.csv"))
  portfolio_csv(do.call(rbind, selections), file.path(out_dir, "universe_selection_reasons.csv"))
  portfolio_csv(resolved, file.path(out_dir, "terminal_cash_resolutions.csv"))
  portfolio_csv(event_errors, file.path(out_dir, "event_validation_errors.csv"))
  portfolio_csv(provenance, file.path(out_dir, "data_provenance.csv"))
  summary <- list(ok = all(coverage$status == "ok"), evaluation_months = nrow(coverage),
                   missing_test_cells = nrow(missing), months_with_missing = sum(coverage$missing_test_cells > 0L),
                   original_missing_test_cells = sum(coverage$original_missing_test_cells),
                   resolved_terminal_cash_cells = nrow(resolved), source_unusable_cells = source_unusable_cells,
                   documented_valuation_adjustment_rows = valuation_rows,
                   external_supplement_rows = supplement_check$rows,
                   train_shape = dim(train$returns), test_shape = dim(test$returns),
                   return_type = pc$return_type, source_contract = "wrds_documented_daily_v2", source_manifest = manifest,
                   universe_rule = "Continuous prior calendar-window membership, finite verified training returns, known-status at rebalance; no future screen.",
                   training_calendar_rule = "Independent CRSP calendar, exact daily alignment.",
                   cash_rule = "After documented final valuation, same target sleeve holds cash; terminal return counted once. Safeway CVR fair value occurs on its final monthly evaluation day and is not tradable cash.",
                   no_future_universe_screening = TRUE, missing_policy = "error")
  portfolio_atomic_rds(summary, file.path(out_dir, "audit_summary.rds"))
  list(ok = summary$ok, summary = summary, coverage = coverage, missing = missing,
       universes = universes, provenance = provenance, train = train, test = test)
}


# ----- Empirical entry -----

# Native empirical task entry. All estimators and inference functions are the
# same common R modules used by the other tasks; only the data contract differs.
# Documented data and evidence functions are defined above in this file.

empirical_project_path <- function(path, must_work = TRUE) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path))
    stop("Expected one nonempty empirical path.")
  if (!grepl("^([A-Za-z]:[/\\\\]|/|\\\\\\\\)", path)) path <- file.path(.code2_root, path)
  normalizePath(path, winslash = "/", mustWork = must_work)
}

empirical_implementation_identity <- function(contract) {
  evidence <- supplement_inputs(contract)$paths
  files <- c(setNames(.paper_common_file, "common.R"),
    setNames(file.path(contract, c("source_manifest.json", "external_supplements.csv",
                                  "valuation_adjustments.csv")),
             c("source_manifest", "external_supplements", "halt_valuation")), evidence)
  identity <- list(common_source = implementation_fingerprint(),
    data_module_and_evidence_sha256 = as.list(vapply(files,
      function(p) digest::digest(p, file = TRUE, algo = "sha256"), "")))
  list(details = identity, implementation_hash = digest::digest(identity, algo = "sha256"))
}

empirical_summarize_returns <- function(cfg, out_dir, input_dir = NULL) {
  if (is.null(input_dir)) input_dir <- cfg$portfolio$reference_results
  input_dir <- empirical_project_path(input_dir)
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE)))
    stop("Summary output is nonempty; choose a new output directory.")
  pc <- portfolio_defaults(cfg)
  contract <- empirical_project_path(pc$contract_dir)
  dates <- as.Date(read.csv(file.path(contract, "calendar.csv"), stringsAsFactors = FALSE)$date)
  dates <- dates[dates >= as.Date(pc$start) & dates <= as.Date(pc$end)]
  if (!length(dates) || anyNA(dates) || anyDuplicated(dates) || is.unsorted(dates))
    stop("Invalid empirical summary calendar.")
  settings <- as.character(pc$factor_settings)
  daily <- setNames(lapply(settings, function(setting) {
    x <- read.csv(file.path(input_dir, paste0("daily_returns_", setting, ".csv")),
                  stringsAsFactors = FALSE, check.names = FALSE)
    if (!identical(as.Date(x$date), dates) || !identical(names(x)[-1L], c(pc$methods, "EW")) ||
        !all(is.finite(as.matrix(x[-1L])))) stop("Incomplete empirical daily returns: ", setting)
    x
  }), settings)
  summaries <- lapply(settings, function(setting)
    portfolio_period_results(dates, as.matrix(daily[[setting]][-1L]), setting, pc))
  risk <- do.call(rbind, lapply(summaries, `[[`, "risk"))
  tests <- do.call(rbind, lapply(summaries, `[[`, "tests"))
  risk$return_type <- tests$return_type <- pc$return_type
  risk$return_assumption <- tests$return_assumption <- pc$missing_policy
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  portfolio_csv(risk, file.path(out_dir, "annualized_risk.csv"))
  portfolio_csv(tests, file.path(out_dir, "hac_tests.csv"))
  write_result_tables(out_dir)
  record <- list(status = "complete", task = "empirical_summary", estimator_calls = 0L,
    input_dir = input_dir, trading_days = length(dates), factor_settings = settings,
    risk_rows = nrow(risk), hac_rows = nrow(tests),
    rule = "Complete ordered daily series; original risk and Bartlett HAC functions; no fitted checkpoints were revalidated.")
  jsonlite::write_json(record, file.path(out_dir, "empirical_summary_manifest.json"),
                       auto_unbox = TRUE, pretty = TRUE)
  invisible(list(risk = risk, tests = tests, manifest = record))
}

run_empirical <- function(cfg, out_dir, mode = "portfolio", months = NULL, settings = NULL, input_dir = NULL) {
  if (!mode %in% c("portfolio", "audit-data", "summary"))
    stop("Empirical mode must be portfolio, audit-data, or summary.")
  if (!identical(portfolio_defaults(cfg)$source_contract, "wrds_documented_daily_v2"))
    stop("The empirical task requires the documented v2 data contract.")
  if (mode == "summary") {
    if (!is.null(months) || !is.null(settings))
      stop("Summary mode uses the complete configured factor settings and date range.")
    return(empirical_summarize_returns(cfg, out_dir, input_dir = input_dir))
  }
  if (!is.null(input_dir)) stop("input_dir applies only to summary mode.")
  contract <- empirical_project_path(cfg$portfolio$contract_dir)
  cfg$portfolio$contract_dir <- contract
  if (!is.null(months)) {
    if (is.character(months) && length(months) == 1L && grepl(",", months, fixed = TRUE))
      months <- strsplit(months, ",", fixed = TRUE)[[1L]]
    months <- as.Date(months)
    if (anyNA(months)) stop("Invalid empirical month.")
  }
  if (!is.null(settings)) {
    if (length(settings) == 1L) settings <- strsplit(as.character(settings), ",", fixed = TRUE)[[1L]]
    settings <- as.character(settings)
  }
  cfg$documented_request <- list(mode = mode,
    months = if (is.null(months)) "ALL_CONFIG_MONTHS" else paste(as.character(months), collapse = ","),
    settings = if (is.null(settings)) "CONFIG_FACTOR_SETTINGS" else paste(settings, collapse = ","))
  identity <- empirical_implementation_identity(contract)
  cfg$implementation_hash <- identity$implementation_hash
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) {
    previous_cfg <- file.path(out_dir, "frozen_config.rds")
    previous_identity <- file.path(out_dir, "empirical_implementation_identity.json")
    if (!file.exists(previous_cfg) || !file.exists(previous_identity) ||
        !identical(readRDS(previous_cfg), cfg) ||
        !identical(jsonlite::fromJSON(previous_identity)$implementation_hash, cfg$implementation_hash))
      stop("Existing empirical output has different configuration or implementation; choose a new directory.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(identity, file.path(out_dir, "empirical_implementation_identity.json"),
                       auto_unbox = TRUE, pretty = TRUE)
  record_run_environment(cfg, out_dir)
  input <- file.path(contract, "documented_anymember_returns.csv")
  if (mode == "audit-data") {
    result <- audit_empirical_data(input, input, out_dir, cfg, months)
    jsonlite::write_json(result$summary, file.path(out_dir, "audit_summary.json"),
                         auto_unbox = TRUE, pretty = TRUE)
    if (!isTRUE(result$ok)) stop("Empirical data audit failed; no matrix estimator was run.")
    return(invisible(result$summary))
  }
  run_portfolio_suite(cfg, input, input, out_dir, months, settings)
  write_result_tables(out_dir)
  invisible(out_dir)
}


# ----- Run environment -----

record_run_environment <- function(cfg, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(cfg, file.path(out_dir, "frozen_config.rds"))
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  jsonlite::write_json(cfg, file.path(out_dir, "frozen_config.json"),
                       auto_unbox = TRUE, pretty = TRUE, digits = 16, null = "null")
}


# ----- Embedded paper profiles -----

.paper_profile_json <- list(
  scatter = "{\n  \"version\": \"paper-unified-20261201\",\n  \"cv\": {\n    \"folds\": 5,\n    \"repeats\": 2,\n    \"C_grid\": [0.0625, 0.088388347648318447, 0.125, 0.17677669529663689, 0.25, 0.35355339059327379, 0.5, 0.70710678118654757, 1, 1.4142135623730951, 2, 2.8284271247461903, 4, 5.6568542494923806, 8],\n    \"max_expand\": 3,\n    \"local_refine_points\": 2,\n    \"pilot_folds\": 5,\n    \"pilot_repeats\": 1,\n    \"pilot_C_grid\": [0.0625, 0.1071554978566341, 0.18371681153444983, 0.3149802624737183, 0.54002986944615305, 0.92587471228729035, 1.5874010519681998, 2.7215800003487542, 4.666116158304467, 8],\n    \"score_aggregation\": \"mean\",\n    \"portfolio_gap\": 5\n  },\n  \"huber\": {\n    \"folds\": 5,\n    \"repeats\": 1,\n    \"multipliers\": [0.5, 1, 1.5],\n    \"epsilon\": 0.10000000000000001,\n    \"radial_multipliers\": [0.25, 0.5, 1, 2, 4]\n  },\n  \"numerics\": {\n    \"eig_floor\": 1e-08,\n    \"glasso_thr\": 9.9999999999999995e-08,\n    \"glasso_kkt_tol\": 5.0000000000000002e-05,\n    \"glasso_maxit\": 10000,\n    \"psd_tol\": 2.0000000000000002e-05,\n    \"psd_maxit\": 4000,\n    \"tyler_tol\": 9.9999999999999995e-08,\n    \"tyler_maxit\": 2000\n  },\n  \"flw\": {\n    \"moment_estimator\": \"catoni\",\n    \"catoni_variance_multiplier\": 3,\n    \"psd_algorithm\": \"zhao_apg\",\n    \"mu_selection\": \"paper_rate\",\n    \"mu_multipliers\": [0.5, 2, 8],\n    \"mu_default\": 2,\n    \"zhao_epsilon\": 0.001,\n    \"gap_fraction\": 0.10000000000000001,\n    \"zhao_maxit\": 4000,\n    \"backtracking\": true,\n    \"eta_factor\": 1,\n    \"check_every\": 1,\n    \"final_diagnostic\": false,\n    \"dual_strategy\": \"adaptive\",\n    \"warm_start\": true\n  },\n  \"simulation\": {\n    \"n\": 250,\n    \"d\": 500,\n    \"m\": 3,\n    \"reps\": 100,\n    \"factor_dims\": [200, 300, 400, 500],\n    \"factor_reps\": 1000,\n    \"factor_max\": 5,\n    \"master_seed\": 20261123,\n    \"save_data\": true,\n    \"fixed_C\": {\n      \"TME\": 0.80000000000000004,\n      \"IPSN\": 1,\n      \"FLW\": 1,\n      \"SAMPLE\": 1\n    },\n    \"penalty_C\": [0.0625, 0.125, 0.25, 0.5, 1, 2, 4],\n    \"save_latent\": false,\n    \"save_estimates\": true,\n    \"retry_failed\": true,\n    \"population_integration_tol\": 1e-08,\n    \"shape_scale_scenarios\": [\"normal\", \"t2.2\"],\n    \"penalty_reps\": 12,\n    \"det_diagnostic_reps\": 2\n  },\n  \"portfolio\": {\n    \"train_months\": 120,\n    \"start\": \"2005-01-01\",\n    \"end\": \"2023-12-31\",\n    \"max_factors\": 10,\n    \"factor_settings\": [\"GR\", \"1\", \"2\", \"3\"],\n    \"missing_policy\": \"error\",\n    \"weight_policy\": \"constant\",\n    \"return_type\": \"raw\",\n    \"hac_kernel\": \"Bartlett\",\n    \"hac_bandwidth\": null\n  },\n  \"regtme\": {\n    \"alpha_rule\": \"data_contraction\",\n    \"contraction\": 0.5,\n    \"alpha_margin\": 0.10000000000000001,\n    \"alpha\": 10\n  },\n  \"methods\": [\"TME\", \"IPSN\", \"FLW\", \"SAMPLE\", \"RegTME\"],\n  \"covariance\": {\n    \"selection\": \"joint\"\n  }\n}\n",
  covariance = "{\n  \"version\": \"paper-unified-20261201\",\n  \"cv\": {\n    \"folds\": 5,\n    \"repeats\": 2,\n    \"C_grid\": [0.0625, 0.088388347648318447, 0.125, 0.17677669529663689, 0.25, 0.35355339059327379, 0.5, 0.70710678118654757, 1, 1.4142135623730951, 2, 2.8284271247461903, 4, 5.6568542494923806, 8],\n    \"max_expand\": 3,\n    \"local_refine_points\": 2,\n    \"pilot_folds\": 5,\n    \"pilot_repeats\": 1,\n    \"pilot_C_grid\": [0.0625, 0.1071554978566341, 0.18371681153444983, 0.3149802624737183, 0.54002986944615305, 0.92587471228729035, 1.5874010519681998, 2.7215800003487542, 4.666116158304467, 8],\n    \"score_aggregation\": \"mean\",\n    \"portfolio_gap\": 5\n  },\n  \"huber\": {\n    \"folds\": 5,\n    \"repeats\": 1,\n    \"multipliers\": [0.5, 1, 1.5],\n    \"epsilon\": 0.10000000000000001,\n    \"radial_multipliers\": [0.25, 0.5, 1, 2, 4]\n  },\n  \"numerics\": {\n    \"eig_floor\": 1e-08,\n    \"glasso_thr\": 9.9999999999999995e-08,\n    \"glasso_kkt_tol\": 5.0000000000000002e-05,\n    \"glasso_maxit\": 10000,\n    \"psd_tol\": 2.0000000000000002e-05,\n    \"psd_maxit\": 4000,\n    \"tyler_tol\": 9.9999999999999995e-08,\n    \"tyler_maxit\": 2000\n  },\n  \"flw\": {\n    \"moment_estimator\": \"catoni\",\n    \"catoni_variance_multiplier\": 3,\n    \"psd_algorithm\": \"zhao_apg\",\n    \"mu_selection\": \"paper_rate\",\n    \"mu_multipliers\": [0.5, 2, 8],\n    \"mu_default\": 2,\n    \"zhao_epsilon\": 0.001,\n    \"gap_fraction\": 0.10000000000000001,\n    \"zhao_maxit\": 4000,\n    \"backtracking\": true,\n    \"eta_factor\": 1,\n    \"check_every\": 1,\n    \"final_diagnostic\": false,\n    \"dual_strategy\": \"adaptive\",\n    \"warm_start\": true\n  },\n  \"simulation\": {\n    \"n\": 250,\n    \"d\": 500,\n    \"m\": 3,\n    \"reps\": 100,\n    \"factor_dims\": [200, 300, 400, 500],\n    \"factor_reps\": 1000,\n    \"factor_max\": 5,\n    \"master_seed\": 20261123,\n    \"save_data\": true,\n    \"fixed_C\": {\n      \"TME\": 0.80000000000000004,\n      \"IPSN\": 1,\n      \"FLW\": 1,\n      \"SAMPLE\": 1\n    },\n    \"penalty_C\": [0.0625, 0.125, 0.25, 0.5, 1, 2, 4],\n    \"save_latent\": false,\n    \"save_estimates\": true,\n    \"retry_failed\": true,\n    \"population_integration_tol\": 1e-08,\n    \"shape_scale_scenarios\": [\"normal\", \"t2.2\"],\n    \"penalty_reps\": 12,\n    \"det_diagnostic_reps\": 2\n  },\n  \"portfolio\": {\n    \"train_months\": 120,\n    \"start\": \"2005-01-01\",\n    \"end\": \"2023-12-31\",\n    \"max_factors\": 10,\n    \"factor_settings\": [\"GR\", \"1\", \"2\", \"3\"],\n    \"missing_policy\": \"error\",\n    \"weight_policy\": \"constant\",\n    \"return_type\": \"raw\",\n    \"hac_kernel\": \"Bartlett\",\n    \"hac_bandwidth\": null\n  },\n  \"regtme\": {\n    \"alpha_rule\": \"data_contraction\",\n    \"contraction\": 0.5,\n    \"alpha_margin\": 0.10000000000000001,\n    \"alpha\": 10\n  },\n  \"methods\": [\"TME\", \"IPSN\", \"FLW\", \"SAMPLE\"],\n  \"covariance\": {\n    \"selection\": \"separate_shape_scale\",\n    \"separate_methods\": [\"TME\", \"IPSN\"],\n    \"shape_seed_rule\": \"common_covariance_outer_folds\",\n    \"scale_loss\": \"held_out_unbiased_trace_quadratic_score\",\n    \"baselines\": \"FLW_and_SAMPLE_native_covariance_unchanged\",\n    \"fixed_appendix\": \"original_fixed_threshold_protocol_unchanged\",\n    \"tme_pilot_objective\": \"covariance_frobenius\",\n    \"radial_family\": \"absolute_h10\"\n  }\n}\n",
  precision = "{\n  \"version\": \"paper-unified-20261201\",\n  \"cv\": {\n    \"folds\": 5,\n    \"repeats\": 2,\n    \"C_grid\": [0.0625, 0.088388347648318447, 0.125, 0.17677669529663689, 0.25, 0.35355339059327379, 0.5, 0.70710678118654757, 1, 1.4142135623730951, 2, 2.8284271247461903, 4, 5.6568542494923806, 8],\n    \"max_expand\": 3,\n    \"pilot_folds\": 5,\n    \"pilot_repeats\": 1,\n    \"pilot_C_grid\": [0.0625, 0.1071554978566341, 0.18371681153444983, 0.3149802624737183, 0.54002986944615305, 0.92587471228729035, 1.5874010519681998, 2.7215800003487542, 4.666116158304467, 8],\n    \"score_aggregation\": \"mean\",\n    \"portfolio_gap\": 5,\n    \"local_refine_points\": 0\n  },\n  \"huber\": {\n    \"folds\": 5,\n    \"repeats\": 1,\n    \"multipliers\": [0.5, 1, 1.5],\n    \"epsilon\": 0.10000000000000001,\n    \"radial_multipliers\": [0.25, 0.5, 1, 2, 4]\n  },\n  \"numerics\": {\n    \"eig_floor\": 1e-08,\n    \"glasso_thr\": 9.9999999999999995e-08,\n    \"glasso_kkt_tol\": 5.0000000000000002e-05,\n    \"glasso_maxit\": 10000,\n    \"psd_tol\": 2.0000000000000002e-05,\n    \"psd_maxit\": 4000,\n    \"tyler_tol\": 9.9999999999999995e-08,\n    \"tyler_maxit\": 2000\n  },\n  \"flw\": {\n    \"moment_estimator\": \"catoni\",\n    \"catoni_variance_multiplier\": 3,\n    \"psd_algorithm\": \"zhao_apg\",\n    \"mu_selection\": \"paper_rate\",\n    \"mu_multipliers\": [0.5, 2, 8],\n    \"mu_default\": 2,\n    \"zhao_epsilon\": 0.001,\n    \"gap_fraction\": 0.10000000000000001,\n    \"zhao_maxit\": 4000,\n    \"backtracking\": true,\n    \"eta_factor\": 1,\n    \"check_every\": 1,\n    \"final_diagnostic\": false,\n    \"dual_strategy\": \"adaptive\",\n    \"warm_start\": true,\n    \"precision_delta_multiplier\": 1\n  },\n  \"simulation\": {\n    \"n\": 250,\n    \"d\": 500,\n    \"m\": 3,\n    \"reps\": 100,\n    \"factor_dims\": [200, 300, 400, 500],\n    \"factor_reps\": 1000,\n    \"factor_max\": 5,\n    \"master_seed\": 20261123,\n    \"save_data\": true,\n    \"fixed_C\": {\n      \"TME\": 0.80000000000000004,\n      \"IPSN\": 1,\n      \"FLW\": 1,\n      \"SAMPLE\": 1\n    },\n    \"penalty_C\": [0.0625, 0.125, 0.25, 0.5, 1, 2, 4],\n    \"save_latent\": false,\n    \"save_estimates\": true,\n    \"retry_failed\": true,\n    \"population_integration_tol\": 1e-08,\n    \"shape_scale_scenarios\": [\"normal\", \"t2.2\"],\n    \"penalty_reps\": 12,\n    \"det_diagnostic_reps\": 2\n  },\n  \"portfolio\": {\n    \"train_months\": 120,\n    \"start\": \"2005-01-01\",\n    \"end\": \"2023-12-31\",\n    \"max_factors\": 10,\n    \"factor_settings\": [\"GR\", \"1\", \"2\", \"3\"],\n    \"missing_policy\": \"error\",\n    \"weight_policy\": \"constant\",\n    \"return_type\": \"raw\",\n    \"hac_kernel\": \"Bartlett\",\n    \"hac_bandwidth\": null\n  },\n  \"regtme\": {\n    \"alpha_rule\": \"data_contraction\",\n    \"contraction\": 0.5,\n    \"alpha_margin\": 0.10000000000000001,\n    \"alpha\": 10\n  },\n  \"methods\": [\"SS\", \"TME\", \"IPSN\", \"FLW\", \"SAMPLE\", \"RegTME\"],\n  \"covariance\": {\n    \"selection\": \"joint\"\n  }\n}\n",
  factors = "{\n  \"version\": \"paper-unified-20261201\",\n  \"cv\": {\n    \"folds\": 5,\n    \"repeats\": 2,\n    \"C_grid\": [0.0625, 0.088388347648318447, 0.125, 0.17677669529663689, 0.25, 0.35355339059327379, 0.5, 0.70710678118654757, 1, 1.4142135623730951, 2, 2.8284271247461903, 4, 5.6568542494923806, 8],\n    \"max_expand\": 3,\n    \"pilot_folds\": 5,\n    \"pilot_repeats\": 1,\n    \"pilot_C_grid\": [0.0625, 0.1071554978566341, 0.18371681153444983, 0.3149802624737183, 0.54002986944615305, 0.92587471228729035, 1.5874010519681998, 2.7215800003487542, 4.666116158304467, 8],\n    \"score_aggregation\": \"mean\",\n    \"portfolio_gap\": 5,\n    \"local_refine_points\": 0\n  },\n  \"huber\": {\n    \"folds\": 5,\n    \"repeats\": 1,\n    \"multipliers\": [0.5, 1, 1.5],\n    \"epsilon\": 0.10000000000000001,\n    \"radial_multipliers\": [0.25, 0.5, 1, 2, 4]\n  },\n  \"numerics\": {\n    \"eig_floor\": 1e-08,\n    \"glasso_thr\": 9.9999999999999995e-08,\n    \"glasso_kkt_tol\": 5.0000000000000002e-05,\n    \"glasso_maxit\": 10000,\n    \"psd_tol\": 2.0000000000000002e-05,\n    \"psd_maxit\": 4000,\n    \"tyler_tol\": 9.9999999999999995e-08,\n    \"tyler_maxit\": 2000\n  },\n  \"flw\": {\n    \"moment_estimator\": \"catoni\",\n    \"catoni_variance_multiplier\": 3,\n    \"psd_algorithm\": \"zhao_apg\",\n    \"mu_selection\": \"paper_rate\",\n    \"mu_multipliers\": [0.5, 2, 8],\n    \"mu_default\": 2,\n    \"zhao_epsilon\": 0.001,\n    \"gap_fraction\": 0.10000000000000001,\n    \"zhao_maxit\": 4000,\n    \"backtracking\": true,\n    \"eta_factor\": 1,\n    \"check_every\": 1,\n    \"final_diagnostic\": false,\n    \"dual_strategy\": \"adaptive\",\n    \"warm_start\": true\n  },\n  \"simulation\": {\n    \"n\": 250,\n    \"d\": 500,\n    \"m\": 3,\n    \"reps\": 100,\n    \"factor_dims\": [200, 300, 400, 500],\n    \"factor_reps\": 1000,\n    \"factor_max\": 5,\n    \"master_seed\": 20261123,\n    \"save_data\": true,\n    \"fixed_C\": {\n      \"TME\": 0.80000000000000004,\n      \"IPSN\": 1,\n      \"FLW\": 1,\n      \"SAMPLE\": 1\n    },\n    \"penalty_C\": [0.0625, 0.125, 0.25, 0.5, 1, 2, 4],\n    \"save_latent\": false,\n    \"save_estimates\": true,\n    \"retry_failed\": true,\n    \"population_integration_tol\": 1e-08,\n    \"shape_scale_scenarios\": [\"normal\", \"t2.2\"],\n    \"penalty_reps\": 12,\n    \"det_diagnostic_reps\": 2\n  },\n  \"portfolio\": {\n    \"train_months\": 120,\n    \"start\": \"2005-01-01\",\n    \"end\": \"2023-12-31\",\n    \"max_factors\": 10,\n    \"factor_settings\": [\"GR\", \"1\", \"2\", \"3\"],\n    \"missing_policy\": \"error\",\n    \"weight_policy\": \"constant\",\n    \"return_type\": \"raw\",\n    \"hac_kernel\": \"Bartlett\",\n    \"hac_bandwidth\": null\n  },\n  \"regtme\": {\n    \"alpha_rule\": \"data_contraction\",\n    \"contraction\": 0.5,\n    \"alpha_margin\": 0.10000000000000001,\n    \"alpha\": 10\n  },\n  \"methods\": [\"TME\", \"IPSN\", \"FLW\", \"SAMPLE\", \"RegTME\", \"SS\"],\n  \"covariance\": {\n    \"selection\": \"joint\"\n  }\n}\n",
  empirical = "{\n  \"cv\": {\n    \"local_refine_points\": 0\n  },\n  \"covariance\": {\n    \"selection\": \"joint\"\n  },\n  \"flw\": {\n    \"precision_delta_multiplier\": null\n  },\n  \"portfolio\": {\n    \"source_contract\": \"wrds_documented_daily_v2\",\n    \"contract_dir\": \"data/empirical/contract_documented\",\n    \"reference_results\": \"reference/empirical/combined\",\n    \"return_type\": \"excess\",\n    \"missing_policy\": \"error\",\n    \"weight_policy\": \"constant\",\n    \"train_months\": 120,\n    \"start\": \"2005-01-01\",\n    \"end\": \"2023-12-31\",\n    \"factor_settings\": [\"GR\", \"1\", \"2\", \"3\"]\n  }\n}\n"
)

paper_config <- function(task) {
  if (!is.character(task) || length(task) != 1L || is.na(task) ||
      !task %in% names(.paper_profile_json))
    stop("Choose scatter, covariance, precision, factors, or empirical.")
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite")
  # Parse exactly the former JSON text and apply the same default merger.
  merge_config(default_config(), jsonlite::fromJSON(.paper_profile_json[[task]], simplifyVector = TRUE))
}


# ----- Parallel execution and aggregation -----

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
    if (z$experiment[1L] == "covariance" && z$task[1L] == "covariance") {
      if (!all(c("outer_cv_seed", "outer_cv_hash") %in% names(z)) ||
          anyNA(z$outer_cv_seed) || any(!is.finite(z$outer_cv_seed)) ||
          length(unique(z$outer_cv_seed)) != 1L || anyNA(z$outer_cv_hash) ||
          any(!nzchar(as.character(z$outer_cv_hash))) || length(unique(z$outer_cv_hash)) != 1L)
        stop("Covariance methods in one repetition did not share the outer CV seed and partitions")
    }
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

slurm_driver_main <- function(args = commandArgs(TRUE), cfg = NULL, profile = NULL) {
  if (!length(args) || "--help" %in% args) {
    cat(paste(c("Parallel driver for the six-file paper implementation.",
      "Use precision.R/scatter.R/covariance.R/factor.R as the public entries.",
      "Programmatic use: slurm_driver_main(args, cfg = paper_config('precision'), profile = 'precision').",
      "Options: --experiments=CSV --scenarios=CSV --workers=N --out=DIR --profile=TASK",
      "Optional: --root=PROJECT_DIR --rep-ids=1,2,3 --dry-run --aggregate-only --no-tables --help",
      "Submit precision,hybrid together so S2 reuses the main SS precision fit.",
      "Rerunning an unchanged request resumes completed, verified tasks."), collapse = "\n"), "\n")
    return(invisible(NULL))
  }
  value_options <- c("root", "experiments", "scenarios", "workers", "profile", "out", "rep-ids")
  flags <- c("--help", "--dry-run", "--aggregate-only", "--no-tables")
  known <- args %in% flags | vapply(args, function(a) any(startsWith(a, paste0("--", value_options, "="))), logical(1))
  if (any(!known)) stop("Unknown arguments: ", paste(args[!known], collapse = " "))
  root <- .slurm_option(args, "root", .code2_root)
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  if (!identical(root, .code2_root)) stop("Source common.R from the requested project root before running its driver.")
  .paper_code_files(root)
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", RCPP_PARALLEL_NUM_THREADS = "1")
  profile <- .slurm_option(args, "profile", profile)
  if (is.null(cfg)) {
    if (is.null(profile)) stop("Supply an embedded profile or an explicit cfg object.")
    cfg <- paper_config(profile)
  }
  if (is.null(profile)) profile <- "custom"
  if (!is.character(profile) || length(profile) != 1L || is.na(profile) || !nzchar(profile))
    stop("profile must be one nonempty label.")
  cfg_path <- paste0("embedded:", profile)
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
  driver_files <- .paper_code_files(root)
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
        source(file.path(root, "common.R"), encoding = "UTF-8")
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

# Entry scripts call paper_main explicitly; sourcing common.R never launches a task.


# ----- Public experiment interface -----


paper_main <- function(task, args = commandArgs(TRUE)) {
  if (!is.character(task) || length(task) != 1L || is.na(task) ||
      !task %in% names(.paper_profile_json)) stop("Choose a valid paper task.")
  entry <- if (task == "factors") "factor.R" else paste0(task, ".R")
  if (!length(args) || "--help" %in% args) {
    cat(paste(c(paste("Paper task:", task),
      paste("Rscript --vanilla", entry, "--check"),
      paste("Rscript --vanilla", entry, "--plan --workers=4"),
      paste("Rscript --vanilla", entry, "--run --workers=4"),
      "Exactly one action: --check, --plan, --run, --aggregate-only.",
      "Optional: --out=DIR --workers=N --scenarios=normal,t4,t2.2,mixture --rep-ids=1,2",
      "Empirical only: --mode=portfolio|audit-data|summary --months=YYYY-MM-01,... --settings=GR,1,2,3",
      "Empirical summary: --input=DIR containing complete daily_returns_{GR,1,2,3}.csv series.",
      "Precision includes S1/S2; S2 reuses the main SS precision fit.",
      "Default matrix replications=100/scenario; factors=1000/scenario/dimension.",
      "Empty arguments/help/check never start a formal experiment."), collapse = "\n"), "\n")
    return(invisible(NULL))
  }
  value_keys <- c("task", "out", "workers", "scenarios", "rep-ids", "mode", "months", "settings", "input")
  flags <- c("--check", "--plan", "--run", "--aggregate-only")
  valid <- args %in% flags | vapply(args, function(a) any(startsWith(a, paste0("--", value_keys, "="))), TRUE)
  if (!all(valid)) stop("Unknown option: ", paste(args[!valid], collapse = " "))
  opt <- function(key, default = NULL) {
    values <- grep(paste0("^--", key, "="), args, value = TRUE)
    if (length(values) > 1L) stop("Repeated --", key)
    if (length(values)) sub(paste0("^--", key, "="), "", values) else default
  }
  if (!identical(opt("task", task), task)) stop("--task must agree with this experiment entry.")
  actions <- intersect(args, flags)
  if (length(actions) != 1L) stop("Choose exactly one action: --check, --plan, --run, --aggregate-only")
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1L)
  root <- .code2_root
  cfg <- paper_config(task)
  cfg$implementation_hash <- implementation_fingerprint()
  required <- c("jsonlite", "digest", "pcaPP", if (task == "precision") c("glasso", "glassoFast"))
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
  expected_methods <- switch(task,
    scatter = c("TME", "IPSN", "FLW", "SAMPLE", "RegTME"),
    covariance = c("TME", "IPSN", "FLW", "SAMPLE"),
    precision = c("SS", "TME", "IPSN", "FLW", "SAMPLE", "RegTME"), NULL)
  if (!is.null(expected_methods) && !setequal(cfg$methods, expected_methods))
    stop("Profile does not contain every required paper method")
  if ("--check" %in% args) {
    for (path in .paper_code_files(root)) parse(path, encoding = "UTF-8")
    shown_methods <- if (task == "factors") c("ER", "GR") else if (task == "empirical")
      c(portfolio_defaults(cfg)$methods, "EW") else cfg$methods
    cat("PASS: common.R loads; embedded profile/dependencies validated.\nTask:", task,
        "\nMethods:", paste(shown_methods, collapse = ", "), "\nNo models were fitted.\n")
    return(invisible(NULL))
  }
  out <- opt("out", file.path(root, "outputs", task))
  if (!grepl('^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)',out)) out <- file.path(root,out)
  out <- normalizePath(out, winslash = "/", mustWork = FALSE)
  protected <- c(.paper_code_files(root), file.path(root, c("data", "reference", "supplement", "tests", "validation")))
  if (identical(out, root) || any(vapply(protected, function(p) out == p || startsWith(out, paste0(p, "/")), TRUE)))
    stop("Choose an output directory outside code, data, and archived reference folders")
  if (task == "empirical") {
    if ("--aggregate-only" %in% args) stop("Use --run --mode=summary for empirical tables")
    if ("--plan" %in% args) {
      cat("Plan: 228 months, four factor settings (unless restricted), six estimators + EW. No fits started.\n")
      return(invisible(NULL))
    }
    csv <- function(x) if (is.null(x)) NULL else trimws(strsplit(x, ",", fixed = TRUE)[[1L]])
    months <- csv(opt("months")); if (!is.null(months)) months <- as.Date(months)
    mode <- opt("mode", "portfolio")
    if (!is.null(opt("input")) && mode != "summary") stop("--input applies only to empirical summary mode.")
    run_empirical(cfg, out, mode = mode, months = months, settings = csv(opt("settings")), input_dir = opt("input"))
  } else {
    if (any(vapply(c("mode", "months", "settings", "input"), function(k) !is.null(opt(k)), TRUE)))
      stop("mode/months/settings/input apply only to empirical")
    experiments <- if (task == "precision") "precision,hybrid" else task
    driver_args <- c(paste0("--root=", root), paste0("--experiments=", experiments),
      paste0("--out=", out), paste0("--workers=", opt("workers", "1")),
      paste0("--scenarios=", opt("scenarios", "normal,t4,t2.2,mixture")))
    if (!is.null(opt("rep-ids"))) driver_args <- c(driver_args, paste0("--rep-ids=", opt("rep-ids")))
    if ("--plan" %in% args) driver_args <- c(driver_args, "--dry-run")
    if ("--aggregate-only" %in% args) driver_args <- c(driver_args, "--aggregate-only")
    slurm_driver_main(driver_args, cfg = cfg, profile = task)
  }
  invisible(NULL)
}
