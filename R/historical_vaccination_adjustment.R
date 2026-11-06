# Historical vaccination adjustment for the paired sensitivity analyses.

historical_ve_draws <- function(ve_estimates, future_ve, seasons, seed = 20260912L) {
  out <- lapply(seq_along(seasons), function(j) {
    s <- seasons[[j]]
    estimate <- ve_estimates[ve_estimates$season == s &
      ve_estimates$ve_age_group == "all", ]
    stopifnot(nrow(estimate) == 1L)
    set.seed(seed + j)
    effect_ratio <- exp(rnorm(nrow(future_ve), estimate$log_or_mean, estimate$log_or_sd))
    tibble::tibble(
      season = s, draw = future_ve$draw,
      reported_effect_ratio = effect_ratio,
      reported_ve_draw = 1 - effect_ratio,
      beta_wane_per_28d = future_ve$beta_wane_per_28d,
      immune_lag_weeks = future_ve$immune_lag_weeks,
      protection_model = "exponential_effect_ratio",
      historical_ve_source = estimate$source_id,
      historical_ve_source_url = estimate$source_url
    ) %>% calibrate_initial_ve(reference_weeks = 8)
  })
  dplyr::bind_rows(out)
}

weekly_uptake <- function(monthly, season, state, week_dates, method = "hyman") {
  dat <- monthly[monthly$season == season & monthly$state == state, ]
  if (nrow(dat) < 2L) stop("Insufficient uptake data for ", state, " ", season)
  dat <- dat[order(dat$coverage_date), ]
  stopifnot(!anyDuplicated(dat$coverage_date),
    all(is.finite(dat$cumulative_coverage)),
    all(dat$cumulative_coverage >= 0 & dat$cumulative_coverage <= 1))
  # Project noisy cumulative estimates to a nondecreasing sequence without
  # changing the source data. The changes are retained in the output audit.
  fitted <- stats::isoreg(as.numeric(dat$coverage_date), dat$cumulative_coverage)$yf
  start_year <- as.integer(substr(season, 1, 4))
  zero_date <- as.Date(paste0(start_year, "-06-30"))
  if (min(dat$coverage_date) < zero_date ||
      any(dat$cumulative_coverage[dat$coverage_date == zero_date] != 0)) {
    stop("Unexpected uptake season boundary")
  }
  dates <- dat$coverage_date
  values <- fitted
  if (min(dates) > zero_date) {
    dates <- c(zero_date, dates)
    values <- c(0, values)
  }
  first_sunday <- zero_date - as.integer(format(zero_date, "%w"))
  starts <- seq(first_sunday, max(week_dates), by = "week")
  ends <- starts + 6L
  if (method == "linear") {
    cumulative <- stats::approx(as.numeric(dates), values,
      xout = as.numeric(ends), rule = 2)$y
  } else {
    fn <- stats::splinefun(as.numeric(dates), values, method = method)
    bounded <- pmin(pmax(as.numeric(ends), min(as.numeric(dates))), max(as.numeric(dates)))
    cumulative <- fn(bounded)
  }
  increment <- diff(c(0, cumulative))
  stopifnot(all(increment >= -1e-10), max(cumulative) < 1)
  increment <- pmax(increment, 0)
  list(
    weekly = tibble::tibble(season, state, week_start = starts,
      cumulative_coverage = cumulative, weekly_uptake = increment),
    audit = dplyr::mutate(dat, fitted_cumulative_coverage = fitted,
      isotonic_change = fitted - .data$cumulative_coverage)
  )
}

protection_kernel <- function(parameters, maximum_age_weeks = 60L) {
  age <- matrix(rep(0:maximum_age_weeks, each = nrow(parameters)), nrow = nrow(parameters))
  since_response <- age - parameters$immune_lag_weeks
  ve <- 1 - (1 - parameters$initial_ve) *
    exp(parameters$beta_wane_per_28d * pmax(since_response, 0) / 4)
  ve <- pmin(pmax(ve, 0), 1)
  ve[since_response < 0] <- 0
  ve
}

population_protection <- function(kernel, weekly, evaluation_dates) {
  lag <- outer(as.numeric(evaluation_dates), as.numeric(weekly$week_start), "-") / 7
  stopifnot(all(abs(lag - round(lag)) < 1e-10))
  weights <- matrix(0, nrow = ncol(kernel), ncol = length(evaluation_dates))
  for (j in seq_along(evaluation_dates)) {
    eligible <- which(lag[j, ] >= 0 & lag[j, ] < ncol(kernel))
    weights[as.integer(lag[j, eligible]) + 1L, j] <- weekly$weekly_uptake[eligible]
  }
  p <- kernel %*% weights
  stopifnot(all(is.finite(p)), all(p >= -1e-12), all(p < 1))
  pmax(p, 0)
}

shift_burden_fast <- function(raw) {
  # Same piecewise-linear interpolation and fixed endpoints as
  # R/latent_curve_gam.R:shift_burden_curves(), vectorized over draws.
  raw$max_week <- NA_integer_
  for (s in unique(raw$season)) {
    rows <- which(raw$season == s)
    ids <- unique(raw$draw[rows])
    weeks <- unique(raw$week[rows])
    nd <- length(ids)
    nw <- length(weeks)
    stopifnot(identical(raw$draw[rows], rep(ids, each = nw)),
      identical(raw$week[rows], rep(weeks, times = nd)))
    maximum <- if (53L %in% weeks) 53L else 52L
    positions <- week_to_season_index(weeks, start_week = 36L, max_week = maximum)
    stopifnot(all(diff(positions) == 1L))
    y <- matrix(raw$burden[rows], nrow = nd, byrow = TRUE)
    delta <- raw$timing_shift_weeks[rows[seq(1L, length(rows), by = nw)]]
    x <- matrix(rep(seq_len(nw), each = nd), nrow = nd) - delta
    x <- pmin(pmax(x, 1), nw)
    lo <- floor(x)
    hi <- ceiling(x)
    row_index <- matrix(rep(seq_len(nd), nw), nrow = nd)
    low_value <- y[row_index + (lo - 1L) * nd]
    high_value <- y[row_index + (hi - 1L) * nd]
    shifted <- low_value + (x - lo) * (high_value - low_value)
    raw$burden[rows] <- as.vector(t(shifted))
    raw$max_week[rows] <- maximum
  }
  raw
}

adjust_native_burden <- function(raw, kernels, monthly, calendar, state, method = "hyman") {
  protection <- numeric(nrow(raw))
  weekly_records <- list()
  audit_records <- list()
  for (s in unique(raw$season)) {
    rows <- which(raw$season == s)
    ids <- unique(raw$draw[rows])
    weeks <- unique(raw$week[rows])
    dates <- calendar$week_start[match(paste(s, weeks), paste(calendar$season, calendar$mmwr_week))]
    stopifnot(!anyNA(dates))
    uptake <- weekly_uptake(monthly, s, state, dates, method)
    p <- population_protection(kernels[[s]][ids, , drop = FALSE], uptake$weekly, dates)
    stopifnot(identical(raw$draw[rows], rep(ids, each = length(weeks))),
      identical(raw$week[rows], rep(weeks, times = length(ids))))
    protection[rows] <- as.vector(t(p))
    weekly_records[[s]] <- uptake$weekly
    audit_records[[s]] <- uptake$audit
  }
  adjusted <- raw
  adjusted$burden <- raw$burden / (1 - protection)
  stopifnot(all(is.finite(adjusted$burden)), all(adjusted$burden >= raw$burden - 1e-12))
  list(burden = adjusted, protection = protection,
    weekly_uptake = dplyr::bind_rows(weekly_records),
    uptake_audit = dplyr::bind_rows(audit_records))
}

decision_summary <- function(results, utilities, analysis) {
  policy <- utilities %>%
    dplyr::summarise(mean_utility = mean(.data$utility),
      .by = c("state", "age_group", "vaccination_week")) %>%
    dplyr::group_by(.data$state, .data$age_group) %>%
    dplyr::slice_max(.data$mean_utility, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::rename(min_mean_regret_week = "vaccination_week", selected_mean_utility = "mean_utility")
  results$optimal_intervals %>% dplyr::left_join(policy, by = c("state", "age_group")) %>%
    dplyr::mutate(analysis = analysis, .before = 1)
}
