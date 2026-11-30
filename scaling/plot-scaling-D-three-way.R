draw_three_way <- function(timing, output) {
  methods <- c("diagonal_joint", "full_joint", "full_coordinate")
  stopifnot(setequal(timing$method, methods))
  markers <- c(21L, 22L, 24L)
  fills <- c("black", "white", "black")
  scenario <- unique(timing$scenario)
  if (length(scenario) != 1L || !scenario %in% c("D", "T")) {
    stop("Supply a single scaling scenario, D or T", call. = FALSE)
  }
  dimension_plot <- scenario == "D"
  x_label <- if (dimension_plot) "Latent dimension" else "Observation horizon"

  summarise <- function(metric, scale) {
    lapply(methods, function(method) {
      method_timing <- timing[timing$method == method, , drop = FALSE]
      groups <- split(method_timing, method_timing[[scenario]])
      rows <- do.call(rbind, lapply(groups, function(group) {
        q <- scale * quantile(group[[metric]], c(.25, .5, .75), names = FALSE)
        data.frame(size = group[[scenario]][1L], lower = q[1L], median = q[2L], upper = q[3L])
      }))
      rows[order(rows$size), , drop = FALSE]
    })
  }

  reference <- function(summary, slope) {
    # Anchor the slope guide at the largest measured settings.
    anchor <- tail(summary, 3L)
    x <- range(tail(summary$size, 4L))
    scale <- 1.26 * exp(median(log(anchor$median) - slope * log(anchor$size)))
    list(x = x, y = scale * x^slope)
  }

  log_ticks <- function(limits) {
    decades <- seq.int(floor(log10(limits[1L])), ceiling(log10(limits[2L])))
    multiples <- if (dimension_plot && diff(log10(limits)) > 2.2) 1 else c(1, 2, 5)
    ticks <- sort(c(outer(multiples, 10^decades)))
    ticks[ticks >= limits[1L] & ticks <= limits[2L]]
  }

  draw_panel <- function(summary, y_label, panel = NULL) {
    guides <- if (dimension_plot) Map(reference, summary, seq_along(methods)) else
      list(reference(summary[[2L]], 1))
    limits <- range(vapply(summary, function(s) min(s$lower), numeric(1L)),
                    vapply(summary, function(s) max(s$upper), numeric(1L)),
                    unlist(lapply(guides, `[[`, "y"))) * c(.8, 1.18)
    x_ticks <- sort(unique(timing[[scenario]]))
    x_range <- range(x_ticks) * c(.91, 1.10)
    y_ticks <- log_ticks(limits)

    par(mar = c(4.0, 4.75, .32, .63), mgp = c(2.55, .62, 0), tcl = -.22,
        las = 1, xaxs = "i", yaxs = "i", family = "sans")
    plot(NA_real_, NA_real_, type = "n", log = "xy", xlim = x_range, ylim = limits,
         axes = FALSE, xlab = "", ylab = "")
    abline(h = y_ticks, col = "grey90", lwd = .7)
    for (i in seq_along(guides)) {
      lines(guides[[i]]$x, guides[[i]]$y, lty = i + 1L, col = "grey45", lwd = .9)
    }
    for (i in seq_along(methods)) {
      s <- summary[[i]]
      with(s, {
        bars <- upper > lower
        segments(size[bars], lower[bars], size[bars], upper[bars], col = "grey40", lwd = .75)
        segments(size[bars] / 1.024, lower[bars], size[bars] * 1.024, lower[bars], col = "grey40", lwd = .75)
        segments(size[bars] / 1.024, upper[bars], size[bars] * 1.024, upper[bars], col = "grey40", lwd = .75)
        lines(size, median, col = "black", lwd = 1.25)
        points(size, median, pch = markers[i], bg = fills[i], col = "black", cex = .85, lwd = 1.1)
      })
    }

    axis(1L, at = x_ticks, labels = x_ticks, cex.axis = .9, gap.axis = .5)
    y_labels <- vapply(signif(y_ticks, 2L), format, character(1L), trim = TRUE,
                       scientific = FALSE, big.mark = ",")
    axis(2L, at = y_ticks, labels = y_labels, cex.axis = .9)
    box(bty = "l", lwd = .8)
    title(xlab = x_label, cex.lab = .95)
    mtext(y_label, side = 2, line = 3.35, cex = .95, las = 0)
    if (!is.null(panel)) text(x_range[1L] * 1.17, limits[2L] / 1.5, panel, font = 2)
  }

  cpu <- summarise("seconds_per_sweep", 1000)
  work <- if (dimension_plot) summarise("rate_terms_per_sweep", 1e-6)
  draw <- function() {
    if (dimension_plot) {
      layout(matrix(1:2, nrow = 1L))
      draw_panel(cpu, "CPU time per sweep (ms)", "A")
      draw_panel(work, "Integrated rate terms (millions)", "B")
    } else {
      draw_panel(cpu, "CPU time per sweep (ms)")
    }
  }

  prefix <- file.path(output, if (dimension_plot) "cox-scaling-D-three-way" else "cox-scaling-T")
  width <- if (dimension_plot) 8 else 5.3
  pdf(paste0(prefix, ".pdf"), width = width, height = 3.25, family = "Helvetica",
      useDingbats = FALSE, colormodel = "gray")
  tryCatch(draw(), finally = invisible(dev.off()))
}
