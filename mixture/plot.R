# Draw the diffusion, Algorithm 2 Zig-Zag and GP endpoint densities as A/B/C.
algorithm2_plot_saddle <- function(saddle, prefix) {
  stopifnot(is.character(prefix), length(prefix) == 1L, nzchar(prefix),
            length(saddle$position) == 2L, all(is.finite(saddle$position)))
  diffusion <- as.matrix(saddle$diffusion)
  zigzag <- as.matrix(saddle$zigzag)
  stopifnot(ncol(diffusion) == 2L, ncol(zigzag) == 2L, nrow(diffusion) >= 2L,
            nrow(zigzag) >= 2L, all(is.finite(diffusion)), all(is.finite(zigzag)),
            length(saddle$gp$mean) == 2L, all(is.finite(saddle$gp$mean)),
            identical(dim(saddle$gp$covariance), c(2L, 2L)))
  normalise_weights <- function(w, n) {
    if (is.null(w)) return(rep(1 / n, n))
    stopifnot(length(w) == n, all(is.finite(w)), all(w >= 0), sum(w > 0) >= 2L)
    w / sum(w)
  }
  ref_weights <- normalise_weights(saddle$diffusion_weights, nrow(diffusion))
  zz_weights <- normalise_weights(saddle$zigzag_weights, nrow(zigzag))
  is_uniform <- function(w) max(w) - min(w) < 1e-15

  # Use the same product Gaussian bandwidth in both Monte Carlo panels.
  pooled <- rbind(diffusion, zigzag)
  pooled_weights <- c(ref_weights * nrow(diffusion), zz_weights * nrow(zigzag)) /
    nrow(pooled)
  robust_scale <- function(x) {
    if (is_uniform(pooled_weights)) return(min(sd(x), IQR(x) / 1.349))
    order <- order(x)
    order <- order[pooled_weights[order] > 0]
    x <- x[order]
    w <- pooled_weights[order]
    sd <- sqrt(sum(w * (x - sum(w * x))^2) / (1 - sum(w^2)))
    q <- approx(c(0, cumsum(w) - w / 2, 1), c(x[1L], x, tail(x, 1L)),
                xout = c(.25, .75), ties = "ordered")$y
    min(sd, diff(q) / 1.349)
  }
  effective_n <- min(1 / sum(ref_weights^2), 1 / sum(zz_weights^2))
  bandwidth <- apply(pooled, 2L, robust_scale) * effective_n^(-1 / 6)
  stopifnot(all(is.finite(bandwidth)), all(bandwidth > 0))
  gx <- seq(-6, 6, length.out = 141L)
  gy <- seq(-5, 5, length.out = 141L)
  kde <- function(draws, weights) {
    # Evaluate the weighted sum directly, keeping the memory bounded.
    # The result is MASS::kde2d's estimate at uniform weights.
    z <- matrix(0, length(gx), length(gy))
    for (i in seq(1L, nrow(draws), by = 2000L)) {
      j <- i:min(nrow(draws), i + 1999L)
      kx <- dnorm(outer(gx, draws[j, 1L], "-") / bandwidth[1L])
      ky <- dnorm(outer(gy, draws[j, 2L], "-") / bandwidth[2L])
      z <- z + tcrossprod(sweep(kx, 2L, weights[j], "*"), ky)
    }
    as.vector(z) / prod(bandwidth)
  }
  grid <- expand.grid(x = gx, y = gy)
  gp_chol <- chol(saddle$gp$covariance)
  residual <- forwardsolve(t(gp_chol), t(sweep(as.matrix(grid), 2L, saddle$gp$mean, "-")))
  gp_density <- exp(-colSums(residual^2) / 2) / (2 * pi * prod(diag(gp_chol)))
  joint <- cbind(diffusion = kde(diffusion, ref_weights),
                 zigzag = kde(zigzag, zz_weights), gp = gp_density)
  mass <- colSums(joint) * diff(gx)[1L] * diff(gy)[1L]
  if (any(abs(mass - 1) > .01)) {
    warning("The contour grid excludes some of the endpoint density: ",
            paste(round(mass, 4), collapse = ", "))
  }

  models <- c("Generating diffusion", "Zig-Zag", "GP")
  surfaces <- cbind(grid[rep(seq_len(nrow(grid)), times = length(models)), ],
                    density = as.vector(joint),
                    model = factor(rep(models, each = nrow(grid)), levels = models))
  start_points <- data.frame(x = saddle$position[1], y = saddle$position[2],
                             model = factor(models, levels = models))
  levels <- seq(.02, .16, by = .02)
  contours <- ggplot2::ggplot(surfaces, ggplot2::aes(x, y)) +
    ggplot2::geom_contour(ggplot2::aes(z = density, colour = ggplot2::after_stat(level)),
                          breaks = levels, linewidth = .42) +
    ggplot2::geom_point(data = start_points, shape = 3, size = 2, stroke = 1.25, colour = "white") +
    ggplot2::geom_point(data = start_points, shape = 3, size = 2, stroke = .55, colour = "black") +
    ggplot2::facet_wrap(ggplot2::vars(model), nrow = 1L,
      labeller = ggplot2::as_labeller(setNames(c("A", "B", "C"), models))) +
    ggplot2::coord_equal(xlim = c(-4.4, 4.4), ylim = c(-3.6, 3.6), expand = FALSE) +
    ggplot2::scale_x_continuous(breaks = seq(-4, 4, by = 2)) +
    ggplot2::scale_y_continuous(breaks = seq(-3, 3, by = 1.5)) +
    ggplot2::scale_colour_gradient(low = "#777777", high = "black", limits = range(levels),
                                   guide = "none") +
    ggplot2::theme_classic(base_family = "sans", base_size = 10) +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      panel.spacing = grid::unit(13, "pt"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = "black", size = 10, margin = ggplot2::margin(b = 4)),
      axis.line = ggplot2::element_line(linewidth = .3, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = .3, colour = "black"),
      axis.ticks.length = grid::unit(2.5, "pt"),
      axis.text = ggplot2::element_text(colour = "black", size = 8.5),
      plot.margin = ggplot2::margin(3, 8, 4, 6)
    )

  pdf <- paste0(prefix, ".pdf")
  png <- paste0(prefix, ".png")
  ggplot2::ggsave(pdf, contours, width = 7.4, height = 2.45, device = grDevices::pdf,
                  family = "Helvetica", colormodel = "gray", bg = "white")
  if (nzchar(Sys.which("pdftoppm"))) {
    status <- system2("pdftoppm", c("-png", "-singlefile", "-r", "180", shQuote(pdf), shQuote(prefix)))
    stopifnot(status == 0L)
  } else {
    ggplot2::ggsave(png, contours, width = 7.4, height = 2.45, device = ragg::agg_png,
                    dpi = 180, bg = "white")
  }
  invisible(list(pdf = pdf, png = png, grid_mass = mass, bandwidth = bandwidth, plot = contours))
}
