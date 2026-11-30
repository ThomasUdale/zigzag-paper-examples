paper_workers <- function() {
  workers <- as.integer(Sys.getenv("ZIGZAG_WORKERS", "4"))
  stopifnot(length(workers) == 1L, !is.na(workers), workers > 0L)
  if (.Platform$OS.type == "windows") 1L else workers
}

run_chains <- function(chains, fit, ...) {
  results <- parallel::mclapply(chains, fit, ..., mc.cores = paper_workers(),
                                mc.preschedule = FALSE, mc.set.seed = FALSE)
  failed <- vapply(results, inherits, logical(1), "try-error")
  if (any(failed)) stop(paste(results[failed], collapse = "\n"), call. = FALSE)
  results
}

prepare_compiler <- function() {
  if (Sys.info()[["sysname"]] != "Darwin" || !file.exists("/usr/bin/xcrun")) {
    return(invisible(NULL))
  }
  sdk <- suppressWarnings(system2("/usr/bin/xcrun", "--show-sdk-path", stdout = TRUE))
  if (length(sdk) == 1L && dir.exists(sdk)) {
    for (name in c("PKG_CXXFLAGS", "PKG_LIBS")) {
      value <- Sys.getenv(name)
      if (!grepl("-isysroot", value, fixed = TRUE)) {
        do.call(Sys.setenv, setNames(list(paste(value, "-isysroot", shQuote(sdk))), name))
      }
    }
  }
  invisible(NULL)
}

write_pdf <- function(file, draw, height, width = 8, colormodel = "srgb") {
  grDevices::pdf(file, width = width, height = height, pointsize = 12, useDingbats = FALSE,
                colormodel = colormodel)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw()
  invisible(file)
}

paper_panel <- function(letter) {
  mtext(letter, side = 3, adj = 0, line = .18, font = 2)
}

paper_axes <- function() {
  par(mar = c(3.65, 4.6, 1.4, 1.35), mgp = c(2.25, .65, 0), tcl = -.25,
      las = 1, cex = .95, xaxs = "i", yaxs = "i")
}

paper_line <- function(x, y, lty = 1, col = "black", lwd = 1.5) {
  lines(x, y, lty = lty, col = col, lwd = lwd)
}
