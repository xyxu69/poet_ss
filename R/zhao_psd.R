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
