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
