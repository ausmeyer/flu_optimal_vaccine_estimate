#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(dplyr); library(readr)})
source("R/analysis_config.R")
source("R/hhs_regions.R")

raw_path <- "data/raw/influenza_vaccination_coverage.json"
out_path <- "data/processed/influenza_vaccination_coverage.csv"
audit_dir <- "outputs/diagnostics/vaccination_coverage"
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
years <- primary_season_start_years()
seasons <- sprintf("%d-%02d", years, (years + 1L) %% 100L)
where <- paste0("year_season in ('", paste(seasons, collapse = "','"),
  "') AND dimension_type='Age' AND dimension in ('>=6 Months',",
  "'≥6 Months','Greater than 6 Months flu') AND vaccine='Seasonal Influenza'")
url <- paste0("https://data.cdc.gov/resource/vh55-3he6.json?$limit=50000&$where=",
  utils::URLencode(where, reserved = TRUE))
if (!file.exists(raw_path) || env_flag("REDOWNLOAD_VACCINATION_COVERAGE", FALSE)) {
  utils::download.file(url, raw_path, method = "libcurl", quiet = TRUE)
  jsonlite::write_json(list(url = url,
    retrieved_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    md5 = unname(tools::md5sum(raw_path))),
    "data/raw/influenza_vaccination_coverage_source.json", auto_unbox = TRUE, pretty = TRUE)
}
raw <- jsonlite::fromJSON(raw_path) %>% mutate(source_row = row_number())
crosswalk <- hhs_region_crosswalk()
states <- sort(c(crosswalk$state_or_territory, "US"))
selected <- raw %>%
  filter(.data$year_season %in% seasons, .data$dimension_type == "Age",
    .data$dimension %in% c(">=6 Months", "≥6 Months", "Greater than 6 Months flu"),
    .data$vaccine == "Seasonal Influenza", as.integer(.data$month) %in% c(7:12, 1:5)) %>%
  mutate(season = sub("-", "/", .data$year_season),
    state = if_else(.data$geography == "United States", "US", .data$geography),
    month = as.integer(.data$month)) %>%
  filter(.data$state %in% c(states, paste("Region", 1:10)))
duplicates <- selected %>%
  summarise(n_values = n_distinct(paste(.data$coverage_estimate, .data$`_95_ci`)),
    .by = c("season", "state", "month"))
stopifnot(all(duplicates$n_values == 1L))
selected <- selected %>% distinct(.data$season, .data$state, .data$month, .keep_all = TRUE)
selected$cumulative_coverage <- suppressWarnings(as.numeric(selected$coverage_estimate)) / 100
observed <- selected %>% filter(!is.na(.data$cumulative_coverage))
stopifnot(all(observed$cumulative_coverage >= 0 & observed$cumulative_coverage <= 1))
year <- as.integer(substr(observed$season, 1, 4)) + as.integer(observed$month < 7L)
first <- as.Date(sprintf("%d-%02d-01", year, observed$month))
observed$coverage_date <- as.Date(format(first + 31, "%Y-%m-01")) - 1
observed$lower_95 <- suppressWarnings(as.numeric(sub(" to .*", "", observed$`_95_ci`))) / 100
observed$upper_95 <- suppressWarnings(as.numeric(sub(".* to ", "", observed$`_95_ci`))) / 100
completed <- proxies <- list()
for (season in sub("-", "/", seasons)) for (state in states) {
  rows <- observed %>% filter(.data$season == .env$season, .data$state == .env$state)
  geography <- state
  if (!any(rows$month == 5L)) {
    stopifnot(state != "US")
    geography <- crosswalk$region[match(state, crosswalk$state_or_territory)]
    rows <- observed %>% filter(.data$season == .env$season, .data$state == .env$geography)
    stopifnot(any(rows$month == 5L))
    proxies[[paste(season, state)]] <- tibble(season, state, source_geography = geography)
  }
  completed[[paste(season, state)]] <- rows %>% transmute(
    season = .env$season, state = .env$state, .data$coverage_date,
    .data$cumulative_coverage, .data$lower_95, .data$upper_95,
    source_id = "vh55-3he6", source_url = "https://data.cdc.gov/resource/vh55-3he6.json",
    source_age_group = .data$dimension, source_file = raw_path, .data$source_row,
    source_sample_size = .data$population_sample_size, coverage_status = "published_final",
    imputed = .env$geography != .env$state, source_geography = .data$geography,
    proxy_type = if_else(.env$geography != .env$state, "same_season_hhs_region_full_curve", "none"),
    modeled_segment = if_else(.env$geography != .env$state, "geographic_proxy", "observed_monthly"),
    time_resolution = "monthly")
}
monthly <- bind_rows(completed) %>% arrange(.data$season, .data$state, .data$coverage_date)
stopifnot(n_distinct(paste(monthly$season, monthly$state)) == length(seasons) * 52L,
  !anyDuplicated(monthly[c("season", "state", "coverage_date")]),
  !any(as.integer(substr(monthly$season, 1, 4)) %in% excluded_season_start_years()))
write_csv(monthly, out_path)
write_csv(bind_rows(proxies), file.path(audit_dir, "geographic_proxies.csv"))
jsonlite::write_json(list(n_curves = length(completed), n_rows = nrow(monthly),
  seasons = sort(unique(monthly$season)), n_geographic_proxies = length(proxies),
  suppressed_months_omitted = sum(is.na(selected$cumulative_coverage)),
  source_md5 = unname(tools::md5sum(raw_path)), all_inputs_final = TRUE),
  file.path(audit_dir, "normalization.json"), auto_unbox = TRUE, pretty = TRUE)
message("Prepared ", length(completed), " final monthly vaccination-coverage curves.")
