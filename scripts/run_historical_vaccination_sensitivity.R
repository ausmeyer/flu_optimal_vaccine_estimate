#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})
script <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())])
root <- normalizePath(file.path(dirname(script), ".."))
setwd(root)
out <- "outputs/diagnostics/historical_vaccination_adjustment"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (path in c("R/analysis_config.R", "R/latent_curve_gam.R", "R/burden_posterior.R",
    "R/ili_plus.R", "R/decision_engine.R", "R/ve_draws_from_estimates.R", "R/analysis_outputs.R",
    "R/historical_vaccination_adjustment.R")) source(path)

n_draws <- 5000L
future <- read_csv("outputs/primary/tables/gam_primary_ve_waning_draws.csv", show_col_types = FALSE)
ve_input <- read_csv("data/processed/cdc_ve_estimates.csv", show_col_types = FALSE)
monthly_path <- "data/processed/influenza_vaccination_coverage.csv"
monthly <- read_csv(monthly_path, show_col_types = FALSE) %>%
  mutate(coverage_date = as.Date(.data$coverage_date))
stopifnot(nrow(future) == n_draws, identical(future$draw, as.numeric(seq_len(n_draws))))
model_path <- jsonlite::read_json("outputs/primary/tables/gam_primary_analysis_manifest.json")$model_path
models <- readRDS(model_path)
population <- read_state_population(expected_states = names(models))
ili_plus <- read_csv("data/processed/national_ili_plus_primary_seasons.csv", show_col_types = FALSE)
calendar <- ili_plus %>% distinct(.data$season, .data$mmwr_week, .data$week_start) %>%
  mutate(week_start = as.Date(.data$week_start))
scenarios <- sample_decision_scenarios(models, n_draws, seed = 20260507, timing_shift_sd = 0.75)
seasons <- sort(unique(scenarios$sampled_season))
needed <- tidyr::crossing(season = seasons, state = c(names(models), "US"))
missing <- anti_join(needed, distinct(monthly, .data$season, .data$state), by = c("season", "state"))
if (nrow(missing)) stop("Uptake input missing: ", paste(paste(missing$state, missing$season), collapse = "; "))
historical <- historical_ve_draws(ve_input, future, seasons)
write_csv(historical, file.path(out, "historical_ve_draws.csv.gz"))
write_csv(scenarios, file.path(out, "paired_scenarios.csv"))
kernels <- lapply(split(historical, historical$season), function(x) protection_kernel(x[order(x$draw), ]))
submitted_regret <- read_csv("outputs/primary/tables/gam_primary_regret_curve.csv", show_col_types = FALSE)
checks <- list()
check_baseline <- function(actual, expected, label) {
  keys <- c("state", "age_group", "vaccination_week")
  a <- actual %>% mutate(vaccination_week = as.integer(.data$vaccination_week)) %>%
    arrange(across(all_of(keys)))
  e <- expected %>% mutate(vaccination_week = as.integer(.data$vaccination_week)) %>%
    arrange(across(all_of(keys)))
  stopifnot(identical(as.data.frame(a[keys]), as.data.frame(e[keys])))
  columns <- setdiff(names(e), keys)
  discrepancy <- max(abs(as.matrix(a[columns]) - as.matrix(e[columns])))
  if (!is.finite(discrepancy) || discrepancy > 1e-9) stop("Baseline mismatch: ", label, " ", discrepancy)
  tibble(check = label, max_absolute_difference = discrepancy, passed = TRUE)
}
summaries <- list()
relative <- list()
absolute <- list()
utility_store <- list()
state_summaries <- list()
uptake_records <- list()
uptake_audits <- list()
protection_records <- list()
burden_records <- list()

profile_summary <- function(raw, baseline, adjusted, protection, outcome) {
  raw %>% transmute(.data$season, .data$week,
      baseline_burden = baseline, adjusted_burden = adjusted, protection = protection) %>%
    summarise(baseline_mean = mean(.data$baseline_burden),
      adjusted_mean = mean(.data$adjusted_burden),
      mean_protection = mean(.data$protection),
      lower_95_protection = quantile(.data$protection, 0.025),
      upper_95_protection = quantile(.data$protection, 0.975),
      mean_multiplier = mean(.data$adjusted_burden / .data$baseline_burden),
      .by = c("season", "week")) %>% mutate(outcome = outcome, .before = 1)
}

record_result <- function(utilities, analysis) {
  results <- summarise_decision_outputs(utilities)
  summaries[[analysis]] <<- decision_summary(results, utilities, analysis)
  relative[[analysis]] <<- mutate(results$near_optimal_curve, analysis = analysis, .before = 1)
  absolute[[analysis]] <<- mutate(results$regret_curve, analysis = analysis, .before = 1)
  utility_store[[analysis]] <<- utilities
  write_csv(results$optimal_weeks, file.path(out, paste0(analysis, "_optimal_week_draws.csv")))
  if (startsWith(analysis, "historical_adjusted_")) {
    table_dir <- file.path("outputs/sensitivity", analysis, "tables")
    write_decision_outputs(results, future, analysis, output_dir = table_dir)
    write_analysis_manifest(analysis,
      input_paths = c(monthly_path, model_path, "data/processed/cdc_ve_estimates.csv",
        "data/processed/national_ili_plus_primary_seasons.csv",
        "outputs/primary/tables/gam_primary_ve_waning_draws.csv",
        "R/historical_vaccination_adjustment.R", script),
      configuration = list(n_draws = n_draws, primary_season_start_years = primary_season_start_years(),
        ve_reference_weeks = 8, timing_shift_sd = 0.75,
        historical_ve_seed = 20260912L, uptake_inputs = "final monthly coverage",
        waning_and_lag = "paired with primary protection draws"),
      model_path = model_path, output_dir = table_dir)
  }
  invisible(results)
}

set.seed(20260508)
for (state_name in names(models)) {
  message("Reconstructing paired ILI draws: ", state_name)
  obj <- models[[state_name]]
  raw <- draw_latent_gam_burden(obj$fit, obj$data, n_draws,
    seed = sample.int(.Machine$integer.max, 1L), sampled_seasons = scenarios$sampled_season)
  next_state_rng <- .Random.seed
  raw <- raw %>% left_join(select(scenarios, "draw", "timing_shift_weeks"), by = "draw")
  baseline <- shift_burden_fast(raw)
  if (state_name == names(models)[[1]]) {
    legacy <- shift_burden_curves(raw) %>% arrange(.data$draw, .data$week)
    fast <- baseline %>% arrange(.data$draw, .data$week)
    difference <- max(abs(legacy$burden - fast$burden))
    stopifnot(difference < 1e-12)
    checks[["linear_interpolation"]] <- tibble(check = "vectorized shift equals submitted shift",
      max_absolute_difference = difference, passed = TRUE)
  }
  correction <- adjust_native_burden(raw, kernels, monthly, calendar, state_name)
  adjusted <- shift_burden_fast(correction$burden)
  weight <- population$population[match(state_name, population$state)] / sum(population$population)
  if (state_name == names(models)[[1]]) {
    us <- baseline
    us$state <- "US"
    us$burden <- 0
    us_adjusted <- us
    native_us <- native_adjusted_us <- protection_us <- numeric(nrow(raw))
    draw_keys <- raw[c("draw", "season", "week")]
  }
  stopifnot(identical(raw[c("draw", "season", "week")], draw_keys))
  us$burden <- us$burden + weight * baseline$burden
  us_adjusted$burden <- us_adjusted$burden + weight * adjusted$burden
  native_us <- native_us + weight * raw$burden
  native_adjusted_us <- native_adjusted_us + weight * correction$burden$burden
  protection_us <- protection_us + weight * correction$protection
  baseline_utilities <- evaluate_candidate_utilities(baseline, future)
  baseline_results <- summarise_decision_outputs(baseline_utilities)
  checks[[state_name]] <- check_baseline(baseline_results$regret_curve,
    filter(submitted_regret, .data$state == state_name), paste("submitted ILI", state_name))
  adjusted_utilities <- evaluate_candidate_utilities(adjusted, future)
  adjusted_results <- summarise_decision_outputs(adjusted_utilities)
  state_summaries[[state_name]] <- bind_rows(
    decision_summary(baseline_results, baseline_utilities, "baseline_ili"),
    decision_summary(adjusted_results, adjusted_utilities, "historical_adjusted_ili"))
  uptake_records[[state_name]] <- correction$weekly_uptake
  uptake_audits[[state_name]] <- correction$uptake_audit
  protection_records[[state_name]] <- raw %>%
    transmute(.data$state, .data$season, .data$week, protection = correction$protection) %>%
    summarise(mean_protection = mean(.data$protection),
      lower_95_protection = quantile(.data$protection, 0.025),
      upper_95_protection = quantile(.data$protection, 0.975),
      max_protection = max(.data$protection), .by = c("state", "season", "week"))
  .Random.seed <- next_state_rng
}
baseline_results <- record_result(evaluate_candidate_utilities(us, future), "baseline_ili")
checks[["US_ILI"]] <- check_baseline(baseline_results$regret_curve,
  filter(submitted_regret, .data$state == "US"), "submitted national ILI")
record_result(evaluate_candidate_utilities(us_adjusted, future), "historical_adjusted_ili")
burden_records[["ILI"]] <- profile_summary(us, native_us, native_adjusted_us, protection_us, "ILI")
# Retain the observed native posterior as provenance, now nationally weighted.
us$posterior_ili_prob <- us_adjusted$posterior_ili_prob <- native_us
saveRDS(list(baseline_ili = us, historical_adjusted_ili = us_adjusted),
  file.path(out, "national_ili_burden_draws.rds"))

message("Reconstructing paired national ILI+ draws")
baseline_plus <- draw_us_empirical_ili_plus_burden(ili_plus, n_draws,
  ili_weighting = "cdc_population_weighted", lab_scope = "all_available",
  seed = 20260507, timing_shift_sd = 0.75) %>%
  arrange(.data$draw, .data$season,
    week_to_season_index(.data$week, start_week = 36L, max_week = .data$max_week))
raw_plus <- baseline_plus
raw_plus$burden <- raw_plus$posterior_ili_plus
raw_plus$timing_shift_weeks <- 0
native_plus <- transform_empirical_burden_draws(raw_plus,
  timing_shift_sd = 0.75, curve_smoothing = "cubic_spline", spline_spar = 0.65)
native_plus <- native_plus %>% arrange(.data$draw, .data$season,
  week_to_season_index(.data$week, start_week = 36L, max_week = .data$max_week))
native_plus$timing_shift_weeks <- baseline_plus$timing_shift_weeks
correction_plus <- adjust_native_burden(native_plus, kernels, monthly, calendar, "US")
# Preserve the submitted spline exactly. Evaluate its original shifted values
# and the historical-protection profile at the same historical time t - shift.
protection_plus <- native_plus
protection_plus$burden <- correction_plus$protection
shifted_protection_plus <- shift_burden_fast(protection_plus)$burden
adjusted_plus <- baseline_plus
adjusted_plus$burden <- baseline_plus$burden / (1 - shifted_protection_plus)
plus_scenarios <- baseline_plus %>% distinct(.data$draw, .data$season, .data$timing_shift_weeks) %>%
  arrange(.data$draw)
stopifnot(identical(plus_scenarios$season, scenarios$sampled_season),
  identical(plus_scenarios$timing_shift_weeks, scenarios$timing_shift_weeks))
baseline_plus_results <- record_result(evaluate_candidate_utilities(baseline_plus, future), "baseline_ili_plus")
submitted_plus <- read_csv(paste0("outputs/sensitivity/empirical_ili_plus_all_seasons_weighted/tables/",
  "empirical_ili_plus_all_seasons_weighted_regret_curve.csv"), show_col_types = FALSE)
checks[["US_ILI_plus"]] <- check_baseline(baseline_plus_results$regret_curve, submitted_plus, "submitted national ILI+")
record_result(evaluate_candidate_utilities(adjusted_plus, future), "historical_adjusted_ili_plus")
burden_records[["ILI+"]] <- profile_summary(native_plus, native_plus$burden,
  correction_plus$burden$burden, correction_plus$protection, "ILI+")
uptake_records[["US"]] <- correction_plus$weekly_uptake
uptake_audits[["US"]] <- correction_plus$uptake_audit
saveRDS(list(baseline_ili_plus = baseline_plus, historical_adjusted_ili_plus = adjusted_plus),
  file.path(out, "national_ili_plus_burden_draws.rds"))

write_csv(bind_rows(summaries), file.path(out, "decision_summary.csv"))
write_csv(bind_rows(relative), file.path(out, "relative_regret.csv"))
write_csv(bind_rows(absolute), file.path(out, "absolute_regret.csv"))
write_csv(bind_rows(state_summaries), file.path(out, "state_decision_summary.csv"))
write_csv(bind_rows(uptake_records), file.path(out, "weekly_uptake.csv"))
write_csv(bind_rows(uptake_audits), file.path(out, "uptake_interpolation_audit.csv"))
write_csv(bind_rows(protection_records), file.path(out, "state_protection_by_week.csv"))
write_csv(bind_rows(burden_records), file.path(out, "national_burden_profiles.csv"))
write_csv(bind_rows(checks), file.path(out, "baseline_reproduction_checks.csv"))
saveRDS(utility_store, file.path(out, "national_utility_draws.rds"))

writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
jsonlite::write_json(list(created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  n_draws = n_draws,
  seasons = seasons, historical_ve_seed = 20260912L, ve_reference_weeks = 8,
  waning_and_lag = "shared with original future protection draw",
  uptake_interpolation = "Hyman-filtered monotone cubic after isotonic projection",
  uptake_uncertainty = "conditional on monthly point estimates; covariance unavailable",
  burden_adjustment = "ILI: divide native GAM draws then shift; ILI+: exact submitted spline divided by protection evaluated at the same shifted historical time",
  input_md5 = as.list(tools::md5sum(c(monthly_path, model_path,
    "data/processed/cdc_ve_estimates.csv", "data/processed/national_ili_plus_primary_seasons.csv",
    "outputs/primary/tables/gam_primary_ve_waning_draws.csv")))),
  file.path(out, "analysis_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
print(bind_rows(summaries))
message("Historical vaccination sensitivities written to outputs/sensitivity/.")
