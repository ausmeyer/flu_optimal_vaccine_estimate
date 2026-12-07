# Canonical publication artifact registry shared by validation and cache pruning.
# Keep these prefixes synchronized with run_manuscript_sensitivity_suite.sh.

publication_ilinet_date <- "2026-12-06"
publication_input_archive <- file.path("inputs", paste0("publication_", publication_ilinet_date, ".zip"))
publication_source_md5 <- c(
  "data/raw/ilinet_hhs_raw.csv" = "2472e7fa337d4e7f44ebf458bd70e138",
  "data/raw/ilinet_national_raw.csv" = "52df5ea1b99c564c8901a9718af0cb37",
  "data/raw/ilinet_state_raw.csv" = "66b3f6f6d6ce688d420e20700a96b1f0",
  "data/raw/nrevss_who_raw.rds" = "f90783a52b5db595a7067fded0931b44",
  "data/raw/cdc_ve_raw_tables.rds" = "353da6bd90a80ed5843cfd95ae0719db",
  "data/raw/influenza_vaccination_coverage.json" = "a17998bb0c951b1ff3f65e4d0e6581d1",
  "data/raw/influenza_vaccination_coverage_source.json" = "2b9dff9493d25fe9f06035ffd71222e2",
  "data/processed/state_population.csv" = "41b23d2049571963f153be9fd70bf7ca",
  "data/processed/us_states_2024_cartographic_boundaries.rds" = "1a98d8e5298db11da6c770b63a4439e0"
)

check_publication_sources <- function() {
  paths <- names(publication_source_md5)
  actual <- unname(tools::md5sum(paths))
  invalid <- is.na(actual) | actual != unname(publication_source_md5)
  if (any(invalid)) {
    stop("Missing or changed publication sources: ", paste(paths[invalid], collapse = ", "),
         ". Restore them with Rscript scripts/prepare_publication_sources.R --restore.",
         call. = FALSE)
  }
}

publication_ve_pool_coverage <- function() {
  age_groups <- c("6m-8", "9-17", "18-49", "50-64", "65+")
  pool_seasons <- c(
    list(all = c(2010:2018, 2023:2025)),
    stats::setNames(rep(list(c(2010:2018, 2023L)), length(age_groups)), age_groups)
  )
  data.frame(
    ve_age_group = rep(names(pool_seasons), lengths(pool_seasons)),
    season_start_year = unlist(pool_seasons, use.names = FALSE),
    stringsAsFactors = FALSE
  )
}

publication_primary_prefixes <- function() {
  c(
    "gam_primary",
    "gam_age_0_4",
    "gam_age_5_24",
    "gam_age_25_49",
    "gam_age_50_64",
    "gam_age_65_"
  )
}

publication_sensitivity_prefixes <- function() {
  c(
    "empirical_primary",
    "gam_no_timing_shift_primary",
    "gam_precovid_primary",
    "gam_fixed_immune_lag_primary",
    "gam_slow_waning_primary",
    "gam_fast_waning_primary",
    "gam_spencer_ferdinands_fast_waning",
    "gam_spencer_ferdinands_onset_aligned",
    "gam_smooth_k16_k14_primary",
    "gam_ve_reference_4w",
    "gam_ve_reference_12w",
    "gam_nrevss_national",
    "gam_nrevss_post2015_flu_a",
    "empirical_ili_plus_all_seasons_weighted",
    "empirical_ili_plus_all_seasons_unweighted",
    "empirical_ili_plus_clinical_only_weighted",
    "historical_adjusted_ili",
    "historical_adjusted_ili_plus",
    "season_matched_ili",
    "season_matched_ili_plus"
  )
}

publication_loso_prefixes <- function(
    season_start_years = primary_season_start_years()) {
  paste0("gam_loso_drop_", sort(unique(as.integer(season_start_years))))
}

publication_us_only_prefixes <- function() {
  c(
    "empirical_primary",
    "gam_nrevss_national",
    "gam_nrevss_post2015_flu_a",
    "empirical_ili_plus_all_seasons_weighted",
    "empirical_ili_plus_all_seasons_unweighted",
    "empirical_ili_plus_clinical_only_weighted",
    "historical_adjusted_ili",
    "historical_adjusted_ili_plus",
    "season_matched_ili",
    "season_matched_ili_plus"
  )
}

publication_manifest_paths <- function(
    season_start_years = primary_season_start_years()) {
  primary <- file.path(
    "outputs/primary/tables",
    paste0(publication_primary_prefixes(), "_analysis_manifest.json")
  )
  sensitivity_prefixes <- c(
    publication_sensitivity_prefixes(),
    publication_loso_prefixes(season_start_years)
  )
  sensitivity <- file.path(
    "outputs/sensitivity",
    sensitivity_prefixes,
    "tables",
    paste0(sensitivity_prefixes, "_analysis_manifest.json")
  )
  c(primary, sensitivity)
}

publication_result_files <- function(suffix) {
  paths <- sub("_analysis_manifest\\.json$", suffix, publication_manifest_paths())
  paths[file.exists(paths)]
}
