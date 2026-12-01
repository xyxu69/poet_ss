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
