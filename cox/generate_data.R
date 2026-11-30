GenerateCoxData <- function(directory, output) {
  # Recreate the original data in results without overwriting the fixed inputs.
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  records <- list()
  for (model in c("ou", "cauchy")) {
    seed <- if (model == "ou") {
      730101L
    } else {
      730103L
    }
    theta <- if (model == "ou") {
      c(0, .05)
    } else {
      c(-1.61, .4)
    }
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)
    data <- SimulateCoxData(model, 400, theta, seq(0, 400, by = .125))
    original <- readRDS(file.path(directory, "data",
                                  paste0(model, "_diffusion_data.rds")))
    for (name in c("events", "grid", "x", "intensity", "initial_x")) {
      if (!isTRUE(all.equal(data[[name]], original[[name]],
                            tolerance = 1e-12))) {
        stop("Generated Cox data disagree with the fixed input: ", model,
             " / ", name)
      }
    }
    saveRDS(data, file.path(output, paste0(model, "_diffusion_data.rds")))
    records[[model]] <- data
  }
  invisible(records)
}
