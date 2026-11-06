#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(dplyr))
script <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())])
setwd(normalizePath(file.path(dirname(script), "..")))
source("R/calendar.R")
source("R/latent_curve_gam.R")
source("R/historical_vaccination_adjustment.R")

parameters <- tibble(initial_ve = c(0.5, 0), beta_wane_per_28d = c(0, 0),
  immune_lag_weeks = c(2, 2))
kernel <- protection_kernel(parameters)
weekly <- tibble(week_start = as.Date("2023-09-03"), weekly_uptake = 0.2)
p <- population_protection(kernel, weekly, as.Date("2023-09-03") + 7 * 0:4)
stopifnot(max(abs(p[1, ] - c(0, 0, 0.1, 0.1, 0.1))) < 1e-12,
  all(p[2, ] == 0))
weekly$weekly_uptake <- 0
stopifnot(all(population_protection(kernel, weekly, as.Date("2023-09-17")) == 0))

parameters$initial_ve <- c(0.5, 0.5)
parameters$beta_wane_per_28d <- c(log(1.16), log(1.16))
waning <- protection_kernel(parameters)
stopifnot(waning[1, 3] == 0.5, all(diff(waning[1, 3:61]) <= 1e-12))

raw <- tidyr::crossing(draw = 1:3, week = c(36:53, 1:22)) %>%
  arrange(.data$draw, week_to_season_index(.data$week, start_week = 36, max_week = 53)) %>%
  mutate(state = "Test", age_group = "all", season = "2025/26",
    timing_shift_weeks = c(-0.7, 0, 1.8)[.data$draw],
    burden = sin(week_to_season_index(.data$week, start_week = 36, max_week = 53) / 10)^2)
fast <- shift_burden_fast(raw) %>% arrange(.data$draw, .data$week)
legacy <- shift_burden_curves(raw) %>% arrange(.data$draw, .data$week)
stopifnot(max(abs(fast$burden - legacy$burden)) < 1e-12, all(fast$max_week == 53))

monthly <- tibble(season = "2023/24", state = "Test",
  coverage_date = as.Date(c("2023-08-31", "2023-09-30", "2023-10-31", "2024-05-31")),
  cumulative_coverage = c(0.1, 0.3, 0.29, 0.5))
uptake <- weekly_uptake(monthly, "2023/24", "Test", as.Date(c("2023-09-03", "2024-05-26")))
stopifnot(all(uptake$weekly$weekly_uptake >= 0),
  abs(sum(uptake$weekly$weekly_uptake) - 0.5) < 1e-12,
  max(abs(uptake$audit$isotonic_change)) > 0)
real_uptake <- readr::read_csv("data/processed/influenza_vaccination_coverage.csv",
  show_col_types = FALSE) %>% mutate(coverage_date = as.Date(.data$coverage_date))
keys <- distinct(real_uptake, .data$state, .data$season)
for (j in seq_len(nrow(keys))) {
  s <- keys$season[[j]]
  end <- as.Date(paste0(as.integer(substr(s, 1, 4)) + 1L, "-05-31"))
  last_sunday <- end - as.integer(format(end, "%w"))
  u <- weekly_uptake(real_uptake, s, keys$state[[j]], last_sunday)
  stopifnot(all(diff(u$weekly$cumulative_coverage) >= -1e-12),
    abs(sum(u$weekly$weekly_uptake) - tail(u$audit$fitted_cumulative_coverage, 1)) < 1e-12)
}
cat("PASS: immune lag, zero VE, zero uptake, waning, week 53, paired interpolation, and all",
  nrow(keys), "real cumulative uptake curves including plateaus.\n")
