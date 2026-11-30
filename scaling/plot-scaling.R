draw_joint_dimension <- function(timing, output) {
  summarise_timings <- function(scenario, metric = "seconds_per_sweep", scale = 1000) {
    rows <- timing
    fixed <- if (scenario == "T") "D" else "T"
    if (length(unique(rows[[fixed]])) != 1L) {
      stop("The ", scenario, " comparison must hold ", fixed, " fixed", call. = FALSE)
    }

    by_setting <- split(rows, list(rows$covariance, rows[[scenario]]), drop = TRUE)
    summary <- do.call(rbind, lapply(by_setting, function(group) {
      q <- scale * quantile(group[[metric]], c(0.25, 0.5, 0.75), names = FALSE)
      data.frame(covariance = group$covariance[1L], x = group[[scenario]][1L],
                 lower = q[1L], median = q[2L], upper = q[3L])
    }))
    summary[order(summary$covariance, summary$x), , drop = FALSE]
  }

  series_names <- c(diagonal = "Diagonal covariance", full = "Full covariance")
  symbols <- c(diagonal = 19, full = 22)
  symbol_fill <- c(diagonal = "black", full = "white")

  guide_curves <- function(summary, scenario) {
    groups <- split(summary, summary$covariance)
    if (scenario == "T") groups <- list(diagonal = summary)
    lapply(names(groups), function(group) {
      s <- groups[[group]]
      slope <- if (scenario == "D" && group == "full") 2 else 1
      x <- range(s$x)
      scale <- exp(median(log(s$median) - slope * log(s$x)))
      list(x = x, y = 1.28 * scale * x^slope, slope = slope)
    })
  }

  log_axis_ticks <- function(limits) {
    decades <- seq.int(floor(log10(limits[1L])), ceiling(log10(limits[2L])))
    multiples <- if (diff(log10(limits)) > 2.2) 1 else c(1, 2, 5)
    candidates <- sort(c(outer(multiples, 10^decades)))
    ticks <- candidates[candidates >= limits[1L] & candidates <= limits[2L]]
    if (length(ticks) >= 3L) return(ticks)
    exp(seq(log(limits[1L]), log(limits[2L]), length.out = 4L))
  }

  draw_legend <- function(summary, scenario) {
    kinds <- intersect(names(series_names), unique(summary$covariance))
    orders <- vapply(guide_curves(summary, scenario), `[[`, numeric(1L), "slope")
    par(mar = rep(0, 4), family = "sans")
    plot.new()
    legend("center", legend = c(unname(series_names[kinds]),
                                c("Slope 1 guide", "Slope 2 guide")[orders]),
           ncol = 2L, bty = "n", lty = c(rep(1L, length(kinds)), orders + 1L),
           lwd = c(rep(1.3, length(kinds)), rep(1, length(orders))),
           pch = c(unname(symbols[kinds]), rep(NA_integer_, length(orders))),
           pt.bg = c(unname(symbol_fill[kinds]), rep(NA_character_, length(orders))),
           col = c(rep("black", length(kinds)), rep("grey42", length(orders))),
           cex = 0.88, x.intersp = 0.65, y.intersp = 1.18)
  }

  draw <- function(summary, scenario, y_label, panel = "") {
    kinds <- intersect(names(series_names), unique(summary$covariance))
    guides <- guide_curves(summary, scenario)
    y_range <- range(summary$lower, summary$upper, unlist(lapply(guides, `[[`, "y")))
    y_range <- y_range * c(0.85, 1.12)
    x_ticks <- sort(unique(summary$x))
    x_range <- range(x_ticks) * c(0.91, 1.09)
    y_ticks <- log_axis_ticks(y_range)

    par(mar = c(3.55, 4.75, 0.16, 0.58), mgp = c(2.80, 0.62, 0), tcl = -0.23,
        las = 1, xaxs = "i", yaxs = "i", family = "sans")
    plot(NA_real_, NA_real_, type = "n", log = "xy", xlim = x_range, ylim = y_range,
         axes = FALSE, xlab = "", ylab = "")
    abline(h = y_ticks, col = "grey89", lwd = 0.7)
    for (guide in guides) {
      lines(guide$x, guide$y, lty = guide$slope + 1L, col = "grey42", lwd = 1)
    }

    for (kind in kinds) {
      s <- summary[summary$covariance == kind, , drop = FALSE]
      bars <- s$upper > s$lower
      segments(s$x[bars], s$lower[bars], s$x[bars], s$upper[bars], col = "grey35", lwd = 0.8)
      segments(s$x[bars] / 1.024, s$lower[bars], s$x[bars] * 1.024, s$lower[bars],
               col = "grey35", lwd = 0.8)
      segments(s$x[bars] / 1.024, s$upper[bars], s$x[bars] * 1.024, s$upper[bars],
               col = "grey35", lwd = 0.8)
      lines(s$x, s$median, col = "black", lwd = 1.3)
      points(s$x, s$median, pch = symbols[kind], bg = symbol_fill[kind],
             col = "black", cex = 0.86, lwd = 1.15)
    }

    axis(1L, at = x_ticks, labels = format(x_ticks, trim = TRUE, scientific = FALSE))
    y_tick_labels <- vapply(signif(y_ticks, 2L), format, character(1L), trim = TRUE, scientific = FALSE)
    axis(2L, at = y_ticks, labels = y_tick_labels)
    box(bty = "l", lwd = 0.8)
    x_label <- if (scenario == "T") expression(paste("Observation horizon, ", T)) else
      expression(paste("Latent dimension, ", D))
    title(xlab = x_label, ylab = y_label, cex.lab = 0.97)
    if (nzchar(panel)) text(x_range[1L] * 1.18, y_range[2L] / 1.3, panel, font = 2)
  }

  render <- function(scenario) {
    summary <- summarise_timings(scenario)
    prefix <- file.path(output, "cox-scaling-D")
    width <- if (scenario == "D") 8 else 5.3
    make_figure <- function() {
      if (scenario == "D") {
        layout(rbind(c(1, 1), c(2, 3)), heights = c(0.19, 0.81))
      } else {
        layout(matrix(1:2, ncol = 1L), heights = c(0.19, 0.81))
      }
      draw_legend(summary, scenario)
      draw(summary, scenario, "CPU time per sweep (ms)", if (scenario == "D") "A" else "")
      if (scenario == "D") {
        work <- summarise_timings(scenario, "rate_terms_per_sweep", 1e-6)
        draw(work, scenario, "Integrated rate terms (millions)", "B")
      }
    }
    pdf(paste0(prefix, ".pdf"), width = width, height = 3.75, family = "Helvetica",
        useDingbats = FALSE)
    tryCatch(make_figure(), finally = dev.off())
  }
  render("D")
}
