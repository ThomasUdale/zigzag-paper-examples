gp_component_covariance <- function(theta) {
  sd <- exp(theta[1:2])
  rho <- tanh(theta[3])
  tcrossprod(sd) * matrix(c(1, rho, rho, 1), 2)
}

fit_bivariate_gp <- function(y, interval, noise) {
  y <- as.matrix(y)
  stopifnot(ncol(y) == 2L, nrow(y) >= 5L, all(is.finite(y)),
            length(interval) == 1L, interval > 0,
            length(noise) == 1L, noise >= 0)
  decode <- function(theta) {
    fast_range <- exp(theta[9])
    list(mean = theta[1:2],
         covariance = list(fast = gp_component_covariance(theta[3:5]),
                           slow = gp_component_covariance(theta[6:8])),
         range = c(fast = fast_range, slow = fast_range + exp(theta[10])))
  }
  objective <- function(theta) {
    fit <- decode(theta)
    a <- exp(-interval / fit$range)
    value <- bivariate_gp_nll(y, fit$mean, fit$covariance$fast,
                                     fit$covariance$slow, a[1], a[2], noise^2)
    if (is.finite(value)) value else 1e9
  }

  location <- colMeans(y)
  signal_cov <- cov(y) - diag(noise^2, 2)
  sd <- sqrt(pmax(diag(signal_cov), .01))
  sampled_corr <- max(-.9, min(.9, signal_cov[1, 2] / prod(sd)))
  extent <- max(sd)
  mean_limits <- 8 * sd
  covariance_lower <- c(log(extent / 1000), log(extent / 1000), -3.5)
  covariance_upper <- c(log(10 * extent), log(10 * extent), 3.5)
  lower <- c(location - mean_limits, covariance_lower, covariance_lower, log(interval / 20), log(interval / 20))
  upper <- c(location + mean_limits, covariance_upper, covariance_upper,
             log(nrow(y) * interval * 3), log(nrow(y) * interval * 3))

  # Multiple covariance allocations and temporal scales in a nonconvex fit.
  design <- rbind(c(.25, 1.5, 50), c(.55, 3, 100), c(.25, .5, 30))
  fits <- lapply(seq_len(nrow(design)), function(j) {
    fast_fraction <- design[j, 1]
    initial <- c(location, log(sd * sqrt(fast_fraction)), atanh(sampled_corr),
                 log(sd * sqrt(1 - fast_fraction)), atanh(sampled_corr),
                 log(interval * design[j, 2]), log(interval * design[j, 3]))
    optim(initial, objective, method = "L-BFGS-B", lower = lower, upper = upper,
          control = list(maxit = 240L, factr = 1e7, pgtol = 1e-7))
  })
  best <- fits[[which.min(vapply(fits, function(opt) opt$value, numeric(1)))]]
  fit <- decode(best$par)
  fit$interval <- interval
  fit$noise <- noise
  fit$mean_negative_log_likelihood <- best$value
  fit$convergence <- best$convergence
  fit
}

bivariate_gp_moments <- function(fit, start, horizon) {
  stopifnot(length(start) == 2L, length(horizon) == 1L, horizon >= 0)
  total_cov <- fit$covariance$fast + fit$covariance$slow
  if (horizon == 0) return(list(mean = as.numeric(start), covariance = matrix(0, 2, 2)))
  a <- exp(-horizon / fit$range)
  cross <- a[1] * fit$covariance$fast + a[2] * fit$covariance$slow
  list(mean = fit$mean + drop(cross %*% solve(total_cov, start - fit$mean)),
       covariance = total_cov - cross %*% solve(total_cov, cross))
}

bivariate_gp_draw <- function(fit, start, horizon_steps, n_draws,
                              interval = fit$interval, noise = 0) {
  stopifnot(length(start) == 2L, all(is.finite(start)),
            horizon_steps >= 0L, horizon_steps == as.integer(horizon_steps),
            n_draws >= 1L, n_draws == as.integer(n_draws),
            interval > 0, noise >= 0)
  centered_start <- as.numeric(start) - fit$mean
  fast <- fit$covariance$fast
  slow <- fit$covariance$slow
  total <- fast + slow
  fast_mean <- drop(fast %*% solve(total, centered_start))
  fast_conditional <- fast - fast %*% solve(total, fast)
  fast_conditional <- (fast_conditional + t(fast_conditional)) / 2
  normal_draws <- function(chol_factor) matrix(rnorm(2L * n_draws), n_draws) %*% chol_factor
  zf <- sweep(normal_draws(chol(fast_conditional)), 2L, fast_mean, "+")
  zs <- matrix(centered_start, n_draws, 2L, byrow = TRUE) - zf

  a <- exp(-interval / fit$range)
  fast_innovation <- chol((-expm1(-2 * interval / fit$range[1])) * fast)
  slow_innovation <- chol((-expm1(-2 * interval / fit$range[2])) * slow)
  x <- y <- matrix(NA_real_, n_draws, horizon_steps + 1L)
  x[, 1] <- start[1]
  y[, 1] <- start[2]
  for (k in seq_len(horizon_steps)) {
    zf <- a[1] * zf + normal_draws(fast_innovation)
    zs <- a[2] * zs + normal_draws(slow_innovation)
    x[, k + 1L] <- fit$mean[1] + zf[, 1] + zs[, 1]
    y[, k + 1L] <- fit$mean[2] + zf[, 2] + zs[, 2]
    if (noise > 0) {
      x[, k + 1L] <- x[, k + 1L] + rnorm(n_draws, sd = noise)
      y[, k + 1L] <- y[, k + 1L] + rnorm(n_draws, sd = noise)
    }
  }
  list(x = x, y = y)
}
