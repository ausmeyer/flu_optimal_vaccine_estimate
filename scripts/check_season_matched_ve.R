#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(dplyr); library(readr)})
source("R/calendar.R")
base <- "outputs/diagnostics/season_matched_ve"
utilities <- readRDS(file.path(base, "paired_utility_draws.rds"))
paths <- c(ILI = "outputs/diagnostics/historical_vaccination_adjustment/national_ili_burden_draws.rds",
  ILI_plus = "outputs/diagnostics/historical_vaccination_adjustment/national_ili_plus_burden_draws.rds")
checks <- list()
for (outcome in names(paths)) {
  burden <- readRDS(paths[[outcome]])[[1]]
  for (assumption in c("independent", "season_matched")) {
    ve_path <- if (assumption == "independent") {
      "outputs/primary/tables/gam_primary_ve_waning_draws.csv"
    } else file.path(base, paste0(outcome, "_matched_ve_draws.csv.gz"))
    ve <- read_csv(ve_path, show_col_types = FALSE)
    # Include a 53-week season and the smallest initial VE draw.
    ids <- unique(c(1L, 2L, burden$draw[which(burden$max_week == 53)[1]],
      ve$draw[which.min(ve$initial_ve)]))
    for (id in ids) for (w in c(40L, 44L, 48L, 52L)) {
      b <- burden[burden$draw == id, ]
      p <- ve[ve$draw == id, ]
      maximum <- unique(b$max_week)
      index <- function(week) ifelse(week >= 36, week - 35, maximum - 35 + week)
      elapsed <- index(b$week) - index(w) - p$immune_lag_weeks
      protection <- ifelse(elapsed < 0, 0,
        pmax(0, pmin(1, 1 - (1 - p$initial_ve) * exp(p$beta_wane_per_28d * elapsed / 4))))
      direct_sum <- sum(b$burden * protection)
      u <- utilities[[outcome]][[assumption]]
      saved <- u$utility[u$draw == id & u$vaccination_week == w]
      stopifnot(length(saved) == 1L, abs(direct_sum - saved) < 1e-12)
      checks[[length(checks) + 1L]] <- tibble(outcome, assumption, draw = id,
        vaccination_week = w, absolute_error = abs(direct_sum - saved))
    }
  }
}
write_csv(bind_rows(checks), file.path(base, "scalar_utility_checks.csv"))
cat("PASS:", length(checks), "independently summed utilities, including week 53 and low VE.\n")
