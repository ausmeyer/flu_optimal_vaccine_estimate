#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(dplyr); library(readr)})
script <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())])
setwd(normalizePath(file.path(dirname(script), "..")))
for (p in c("R/analysis_config.R", "R/analysis_outputs.R", "R/decision_engine.R", "R/ve_draws_from_estimates.R",
    "R/season_matched_ve.R")) source(p)
out <- "outputs/diagnostics/season_matched_ve"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
estimates <- read_csv("data/processed/cdc_ve_estimates.csv", show_col_types = FALSE)
original <- read_csv("outputs/primary/tables/gam_primary_ve_waning_draws.csv", show_col_types = FALSE)
paths <- c(ILI = "outputs/diagnostics/historical_vaccination_adjustment/national_ili_burden_draws.rds",
  ILI_plus = "outputs/diagnostics/historical_vaccination_adjustment/national_ili_plus_burden_draws.rds")
summaries <- utilities <- checks <- list()
for (outcome in names(paths)) {
  message("Evaluating paired season-matched VE: ", outcome)
  burden <- readRDS(paths[[outcome]])[[1]]
  scenarios <- burden %>% distinct(.data$draw, .data$season) %>% arrange(.data$draw)
  stopifnot(nrow(scenarios) == 5000L, !"2022/23" %in% scenarios$season)
  matched <- match_ve_to_season(original, scenarios, estimates, "all")
  stopifnot(identical(matched$ve_source_season, scenarios$season),
    identical(matched$beta_wane_per_28d, original$beta_wane_per_28d),
    identical(matched$immune_lag_weeks, original$immune_lag_weeks))
  identity <- match_ve_to_season(original,
    transmute(original, .data$draw, season = .data$ve_source_season), estimates, "all")
  identity_error <- max(abs(identity$initial_ve - original$initial_ve))
  stopifnot(identity_error < 1e-12)
  u <- list(independent = evaluate_candidate_utilities(burden, original),
    season_matched = evaluate_candidate_utilities(burden, matched))
  submitted_path <- if (outcome == "ILI") {
    "outputs/primary/tables/gam_primary_regret_curve.csv"
  } else {
    paste0("outputs/sensitivity/empirical_ili_plus_all_seasons_weighted/tables/",
      "empirical_ili_plus_all_seasons_weighted_regret_curve.csv")
  }
  submitted <- read_csv(submitted_path, show_col_types = FALSE) %>%
    filter(.data$state == "US") %>% arrange(.data$vaccination_week)
  reproduced <- summarise_regret_curve(u$independent) %>% arrange(.data$vaccination_week)
  discrepancy <- max(abs(reproduced$mean_regret - submitted$mean_regret))
  stopifnot(discrepancy < 1e-12)
  checks[[outcome]] <- tibble(outcome, baseline_max_absolute_error = discrepancy,
    identity_max_absolute_error = identity_error, season_match = TRUE,
    shared_waning_and_lag = TRUE, excluded_2022_23 = TRUE)
  summaries[[outcome]] <- summarise_paired_timing(u, outcome, "all")
  utilities[[outcome]] <- u
  prefix <- paste0("season_matched_", tolower(outcome))
  table_dir <- file.path("outputs/sensitivity", prefix, "tables")
  write_decision_outputs(summarise_decision_outputs(u$season_matched), matched,
    prefix, output_dir = table_dir)
  write_analysis_manifest(prefix,
    input_paths = c(paths[[outcome]], "data/processed/cdc_ve_estimates.csv",
      "outputs/primary/tables/gam_primary_ve_waning_draws.csv", "R/season_matched_ve.R", script),
    configuration = list(n_draws = 5000L, ve_reference_weeks = 8,
      primary_season_start_years = primary_season_start_years(),
      ve_sampling = "matched to epidemic season with paired normal quantiles",
      waning_and_lag = "paired with primary protection draws"), output_dir = table_dir)
  write_csv(matched, file.path(out, paste0(outcome, "_matched_ve_draws.csv.gz")))
  write_csv(scenarios %>% count(.data$season), file.path(out, paste0(outcome, "_season_counts.csv")))
}
for (name in c("curves", "selected", "fixed_contrasts")) {
  write_csv(bind_rows(lapply(summaries, `[[`, name)), file.path(out, paste0(name, ".csv")))
}
write_csv(bind_rows(checks), file.path(out, "validation.csv"))
saveRDS(utilities, file.path(out, "paired_utility_draws.rds"))
jsonlite::write_json(list(created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  n_draws = 5000L, ve_reference_weeks = 8,
  comparison = "same epidemic, waning, immune-lag and normal-quantile draws; annual VE matched to epidemic season",
  scope = "national all-age ILI and ILI+; age-specific analyses are not part of this sensitivity",
  input_md5 = as.list(tools::md5sum(c(paths,
    "data/processed/cdc_ve_estimates.csv", "outputs/primary/tables/gam_primary_ve_waning_draws.csv",
    "R/analysis_config.R", "R/analysis_outputs.R", "R/decision_engine.R", "R/ve_draws_from_estimates.R", script,
    "R/season_matched_ve.R")))), file.path(out, "analysis_manifest.json"),
  auto_unbox = TRUE, pretty = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
print(bind_rows(lapply(summaries, `[[`, "selected")))
