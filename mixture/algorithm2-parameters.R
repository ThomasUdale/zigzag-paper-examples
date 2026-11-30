# Parameters for the joint bivariate Zig-Zag sampler.
# The Gaussian random walk and the prior are on the coordinates below. The
# induced prior on means, covariances, weight and refresh therefore needs no
# Jacobian correction when evaluating the target in these coordinates.
algorithm2_parameter_names <- c(
  "midpoint_x", "log_gap_x", "left_mean_y", "right_mean_y",
  "left_log_sd_x", "left_log_sd_y", "left_fisher_rho",
  "right_log_sd_x", "right_log_sd_y", "right_fisher_rho",
  "logit_left_weight", "log_refresh"
)

algorithm2_parameter_prior <- function() {
  list(
    mean = setNames(c(0, log(2), 0, 0, 0, 0, 0, 0, 0, 0, 0, log(10)),
                    algorithm2_parameter_names),
    sd = setNames(c(3, 1, 3, 3, 1, 1, 1, 1, 1, 1, 1.5, 1.5),
                  algorithm2_parameter_names)
  )
}

algorithm2_parameter_init <- function(fit, refresh = fit$refresh) {
  means <- fit$means
  if (!is.matrix(means) || !identical(dim(means), c(2L, 2L)) ||
      any(!is.finite(means)) || length(fit$covariances) != 2L ||
      length(fit$weight) != 1L || !is.finite(fit$weight) ||
      fit$weight <= 0 || fit$weight >= 1 || length(refresh) != 1L ||
      !is.finite(refresh) || refresh <= 0) {
    stop("Supply a finite two-component bivariate fit with an interior weight and positive refresh.")
  }
  component_order <- order(means[, 1])
  means <- means[component_order, , drop = FALSE]
  separation <- diff(means[, 1])
  if (separation <= 0) stop("The two x means must differ.")
  weight <- if (component_order[1] == 1L) fit$weight else 1 - fit$weight
  cov_coordinates <- unlist(lapply(fit$covariances[component_order], function(S) {
    if (!is.matrix(S) || !identical(dim(S), c(2L, 2L)) ||
        any(!is.finite(S)) || !isSymmetric(S)) {
      stop("Each covariance must be a finite symmetric 2 x 2 matrix.")
    }
    invisible(chol(S))
    s <- sqrt(diag(S))
    c(log(s), atanh(S[1, 2] / prod(s)))
  }), use.names = FALSE)
  setNames(c(mean(means[, 1]), log(separation), means[, 2],
             cov_coordinates, qlogis(weight), log(refresh)),
           algorithm2_parameter_names)
}

algorithm2_parameter_decode <- function(z) {
  if (length(z) != 12L || any(!is.finite(z))) return(NULL)
  gap <- exp(z[2])
  means <- rbind(c(z[1] - gap / 2, z[3]), c(z[1] + gap / 2, z[4]))
  sd <- exp(z[c(5, 6, 8, 9)])
  rho <- tanh(z[c(7, 10)])
  weight <- plogis(z[11])
  refresh <- exp(z[12])
  if (any(!is.finite(c(means, sd, refresh))) || means[1, 1] >= means[2, 1] ||
      any(sd <= 0) || any(abs(rho) >= 1) || weight <= 0 || weight >= 1 ||
      refresh <= 0) {
    return(NULL)
  }
  covariance <- function(s, r) {
    M <- tcrossprod(s) * matrix(c(1, r, r, 1), 2L, 2L)
    determinant <- M[1, 1] * M[2, 2] - M[1, 2]^2
    if (!is.finite(determinant) || determinant <= 0) return(NULL)
    M
  }
  covariances <- list(covariance(sd[1:2], rho[1]), covariance(sd[3:4], rho[2]))
  if (any(vapply(covariances, is.null, logical(1)))) return(NULL)
  list(means = unname(means), covariances = covariances, weight = unname(weight),
       refresh = unname(refresh))
}

algorithm2_parameter_trace <- function(parameters) {
  means <- parameters$means
  L <- parameters$covariances[[1]]
  R <- parameters$covariances[[2]]
  c(left_mean_x = means[1, 1], left_mean_y = means[1, 2],
    right_mean_x = means[2, 1], right_mean_y = means[2, 2],
    left_cov_xx = L[1, 1], left_cov_xy = L[1, 2], left_cov_yy = L[2, 2],
    right_cov_xx = R[1, 1], right_cov_xy = R[1, 2], right_cov_yy = R[2, 2],
    left_weight = parameters$weight, refresh = parameters$refresh)
}

algorithm2_parameter_chol <- function(scale = 1) {
  if (length(scale) != 1L || !is.finite(scale) || scale <= 0) {
    stop("The proposal scale must be finite and positive.")
  }
  sd <- c(.045, .035, .045, .045, .045, .045, .06, .045, .045, .06, .11, .03)
  diag(sd * scale, length(algorithm2_parameter_names))
}
