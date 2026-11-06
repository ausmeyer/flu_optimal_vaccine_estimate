# Pair annual VE with epidemic season while retaining the submitted uncertainty draw.
match_ve_to_season <- function(original, scenarios, estimates, ve_age_group) {
  pool <- estimates[estimates$ve_age_group == ve_age_group, ]
  stopifnot(!anyDuplicated(pool$season), !anyDuplicated(original$draw),
    !anyDuplicated(scenarios$draw))
  original <- original[match(scenarios$draw, original$draw), ]
  old <- pool[match(original$ve_source_season, pool$season), ]
  new <- pool[match(scenarios$season, pool$season), ]
  stopifnot(!anyNA(original$draw), !anyNA(old$season), !anyNA(new$season),
    all(old$log_or_sd > 0), all(new$log_or_sd > 0))
  # Common normal quantiles preserve pairing across the two VE assumptions.
  z <- (log(original$reported_effect_ratio) - old$log_or_mean) / old$log_or_sd
  matched <- original
  matched$reported_effect_ratio <- exp(new$log_or_mean + new$log_or_sd * z)
  matched$reported_ve_draw <- 1 - matched$reported_effect_ratio
  matched$ve_source_season <- new$season
  matched$ve_source <- new$source_id
  matched$epidemic_season <- scenarios$season
  matched$ve_normal_quantile <- z
  matched$source_ve <- new$ve
  matched$source_lower_95 <- new$lower_95
  matched$source_upper_95 <- new$upper_95
  matched$source_url <- new$source_url
  stopifnot(length(unique(original$ve_reference_weeks)) == 1L)
  calibrate_initial_ve(matched, unique(original$ve_reference_weeks))
}

summarise_paired_timing <- function(utilities, outcome, age_group) {
  curves <- lapply(names(utilities), function(assumption) {
    u <- utilities[[assumption]]
    best <- u %>% summarise(best = max(.data$utility), .by = "draw")
    u %>% left_join(best, by = "draw") %>%
      summarise(mean_prevented_burden = mean(.data$utility),
        mean_regret = mean(.data$best - .data$utility),
        mean_relative_regret = mean(ifelse(.data$best > 0,
          (.data$best - .data$utility) / .data$best, 0)),
        n_draws = n_distinct(.data$draw), .by = "vaccination_week") %>%
      mutate(outcome = outcome, age_group = age_group, assumption = assumption,
        .before = 1)
  }) %>% bind_rows()
  selected <- curves %>% group_by(.data$assumption) %>%
    slice_max(.data$mean_prevented_burden, n = 1, with_ties = FALSE) %>% ungroup()
  # This SE describes simulation noise in the fixed-week contrast, not data uncertainty.
  fixed_contrasts <- lapply(names(utilities), function(assumption) {
    u <- utilities[[assumption]]
    w44 <- u %>% filter(.data$vaccination_week == 44) %>% arrange(.data$draw)
    w47 <- u %>% filter(.data$vaccination_week == 47) %>% arrange(.data$draw)
    w48 <- u %>% filter(.data$vaccination_week == 48) %>% arrange(.data$draw)
    stopifnot(identical(w44$draw, w47$draw), identical(w47$draw, w48$draw))
    tibble(outcome, age_group, assumption,
      gain_48_vs_44_per_10000_weekly_encounters = 10000 * mean(w48$utility - w44$utility),
      relative_gain_48_vs_44 = mean(w48$utility) / mean(w44$utility) - 1,
      difference_48_minus_47 = mean(w48$utility - w47$utility),
      monte_carlo_se_48_minus_47 = sd(w48$utility - w47$utility) / sqrt(nrow(w47)))
  }) %>% bind_rows()
  list(curves = curves, selected = selected, fixed_contrasts = fixed_contrasts)
}
