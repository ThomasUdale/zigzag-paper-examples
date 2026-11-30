stock_archive_url <- paste0(
  "https://journaldata.zbw.eu/dataset/2552fa08-3906-436f-a040-d5660a25acda",
  "/resource/2eb47854-5208-4447-a619-aea2b80ccedb/download/10_dim_daily_return.csv"
)
stock_archive_md5 <- "30f5e0c3a2b3738c88e8d06cbc94a915"

weekly_stock_returns <- function(file, encoding = "log") {
  if (!file.exists(file) || unname(tools::md5sum(file)) != stock_archive_md5) {
    stop("Use the cited 10_dim_daily_return.csv. Its checksum must match ",
         stock_archive_md5, ".", call. = FALSE)
  }
  stopifnot(encoding %in% c("log", "simple"))
  daily <- read.csv(file, check.names = FALSE)
  n <- 448L
  raw <- as.matrix(daily[seq_len(5L * n), 2:11]) / 100
  if (encoding == "simple") raw <- log1p(raw)
  y <- rowsum(raw, rep(seq_len(n), each = 5L))
  colnames(y) <- sub(" C-to-C$", "", colnames(y))
  dates <- as.Date(daily$Date[seq(5L, 5L * n, by = 5L)])
  stopifnot(nrow(daily) == 2242L, all(is.finite(y)),
            dates[1L] == as.Date("2001-02-07"), dates[n] == as.Date("2009-12-29"))
  list(y = y, dates = dates, dt = 5 / 252)
}

ReadInput <- function(file, encoding = "log") {
  data <- weekly_stock_returns(file, encoding)
  n_train <- 358L
  correlations <- cor(data$y[seq_len(n_train), ])
  choices <- combn(ncol(data$y), 4L)
  average <- apply(choices, 2L, function(i) {
    chosen <- correlations[i, i]
    mean(chosen[upper.tri(chosen)])
  })
  data$y <- data$y[, choices[, which.max(average)], drop = FALSE]
  data$n_train <- n_train
  data$corr <- max(average)
  data
}

ReadHoldoutScores <- function(file) {
  scores <- read.csv(file)
  if (is.null(scores$parameter_refresh_rate)) {
    scores$parameter_refresh_rate <- ifelse(scores$model == "factor_sv", NA_real_, 25)
  }
  consistent <- with(scores, model == "factor_sv" |
    (!is.na(gamma) & !is.na(parameter_refresh_rate) & gamma == parameter_refresh_rate))
  if (any(!consistent)) {
    message("Skipping scores with mismatched refreshment rates in ", file)
  }
  scores[consistent, ]
}
