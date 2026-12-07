# Optimal timing of influenza vaccination

Estimates the MMWR week that maximizes expected direct influenza vaccine protection by state and age group, conditional on receiving one dose during the season. A sensitivity analysis adjusts historical illness curves for observed vaccination uptake. The model does not predict changes in uptake, missed opportunities, transmission, or campaign logistics.

## Reproduce the publication analysis

Requirements are R 4.2 or later with Cairo graphics support and Bash. Installing
packages requires network access. On Linux, the `sf`, `tigris`, and
figure-building steps also require system libraries for GDAL, GEOS, PROJ,
SQLite, UDUNITS, Cairo, and fontconfig. Install the R packages from the
repository root:

```sh
Rscript requirements.R
```

`requirements.R` installs missing CRAN packages and enforces the minimum
versions needed by the analysis code. This repository does not include a
package lockfile. R, package, platform, and external-library versions are
recorded with each run but intentionally not locked.

Run the canonical workflow:

```sh
scripts/run_publication_pipeline.sh
```

The runner uses 5,000 simulation draws. It restores and checks the study inputs,
runs the primary analyses and 20 sensitivity analyses, builds the publication
figures, validates the expected artifacts, and removes unreferenced caches and
exploratory figures. The input archive contains the state, HHS regional and
national ILINet counts downloaded from CDC FluView on December 6, 2026.
It also contains the public laboratory, vaccination coverage, vaccine
effectiveness, population and boundary data used in the analysis.
The cited 2010/11 and recent published VE estimates are encoded in the
normalization script, along with an explicit primary-source correction to the
2015/16 overall confidence interval.

To reuse a local copy of the publication inputs, run

```sh
REFRESH_INPUTS=false scripts/run_publication_pipeline.sh
```

Both commands check the source files against the publication checksums before
model fitting. The individual download scripts remain available for retrieving
new observations from the original sources.

The sensitivity commands and parameter values are encoded in
`scripts/run_manuscript_sensitivity_suite.sh`. `R/publication_spec.R` lists the
expected analysis manifests used by validation and cache pruning. Each analysis
manifest records its input hashes, configuration, and R version.

The suite includes a no-shift sensitivity, `gam_no_timing_shift_primary`,
which sets `TIMING_SHIFT_SD=0` instead of the primary value of 0.75 weeks.
It uses the same fitted state GAMs, sampled seasons, coefficient draws, and
vaccine-protection draws as the primary analysis. Only the added epidemic
timing shift is removed. Its results are included in the robustness summary
and Figure 4, and publication validation checks its configuration and pairing
with the primary analysis.

The suite also includes historical-vaccination adjustment and season-matched VE,
each evaluated with national all-age ILI and ILI+. These four analyses run through
the same publication workflow and enter the standard robustness summary and
Figure 4. Their results are under `outputs/sensitivity/historical_adjusted_ili/`,
`historical_adjusted_ili_plus/`, `season_matched_ili/`, and `season_matched_ili_plus/`.
Paired burden draws and validation records are under `outputs/diagnostics/`.

`scripts/prepare_vaccination_coverage.R` retrieves CDC FluVaxView final monthly
coverage for all 12 included seasons, including 2025/26. Missing state curves
use their same-season HHS region when the state has no May estimate. Suppressed
months remain missing. The source snapshot is stored in `data/raw/`, normalized
coverage in `data/processed/`, and every geographic replacement is recorded in
`outputs/diagnostics/vaccination_coverage/`. Historical protection incorporates
the season's VE estimate and confidence interval, vaccination cohorts, the immune
lag, and waning. The adjusted and baseline analyses share the primary simulation
draws. The separate season-matched sensitivity uses unadjusted burden and pairs
the VE uncertainty quantile with the epidemic season's estimate and interval.

To regenerate the paired sensitivities from existing primary and ILI+ results:

```sh
Rscript scripts/prepare_vaccination_coverage.R
Rscript scripts/check_historical_vaccination_adjustment.R
Rscript scripts/run_historical_vaccination_sensitivity.R
Rscript scripts/run_season_matched_ve_sensitivity.R
Rscript scripts/check_season_matched_ve.R
Rscript scripts/summarise_robustness_results.R
Rscript scripts/build_robustness_figure.R
```

Fitted-model cache names fingerprint the modeled surveillance input and the
direct GAM-fitting implementation. Cache reuse is an execution optimization;
a fresh public clone contains no fitted models.

The canonical runner starts a fresh R process for each age group to release
working memory between analyses. `scripts/assemble_age_specific_intervals.R` then combines
the five saved interval tables in their original age order.

## Analysis scope

The publication pipeline fixes the primary surveillance seasons at 2010/11
through 2018/19 and 2023/24 through 2025/26. It excludes 2019/20 through
2022/23. Influenza-like illness burden is evaluated from MMWR week 36 through
week 22 of the following calendar year. CDC download seasons begin at week 40,
so the download requests include the preceding season to obtain weeks 36--39.
Public state ILINet reporting begins at week 40 in 2010/11; that is the only
permitted later start. The HHS, national ILINet, and national laboratory series
cover the full week 36--22 window in every included season. The analytic
endpoint is fixed at MMWR year 2026, week 22.

The state prediction grid contains a row for all 50 states and the District of
Columbia in each included week. State-weeks with missing counts have zero
fitting weight. In 2025/26, Alaska reported through week 38. Connecticut,
Hawaii, Oklahoma, Oregon and South Dakota reported through week 39. From week
40, the New York series covers the state outside New York City. The
age-specific input requires all 10 US Department of Health and Human
Services regions and five reported age groups. National ILINet records must
align by week with laboratory records from the US Influenza Collaborating
Laboratories System and the National Respiratory and Enteric Virus
Surveillance System (ICLS/NREVSS). Vaccine-effectiveness
estimates for the all-age analyses cover 2010/11 through 2018/19 and 2023/24
through 2025/26. Each age-specific VE pool includes 2010/11 through 2018/19 and
2023/24. The recent estimates come from the U.S. Flu VE Network: 2023/24
provides the five age strata, whereas the final 2024/25 and preliminary 2025/26
estimates enter only the all-age pool. The 2024/25 input uses the final
Chung et al. report (33%, 95% CI 24–41; DOI 10.1093/cid/ciag437).
The 2023/24 youngest source stratum is
8 months–8 years, an explicit proxy for the historical 6 months–8 years pool.
VE remains sampled independently of epidemic season in the primary analysis;
the season-matched sensitivity pairs them explicitly. Burden-restricted
sensitivities retain the same all-age VE pool. Population weights use the
2025 Census vintage, and maps use 2024 Census boundaries. Candidate vaccination
dates are MMWR weeks 36 through 52 and 1 through 12.

`scripts/validate_publication_inputs.R` enforces these conditions immediately
after input preparation. It writes a generated validation record containing the
run time, software and platform versions, and MD5 hashes of the raw and
processed inputs under `outputs/diagnostics/data/`.
The GAM basis-dimension check uses a fixed seed for its permutations and
restores the random-number state when it finishes.

## Inputs, outputs, and provenance

- `inputs/publication_2026-12-06.zip` contains the nine public source files for
  the CID analysis. The runner restores them under `data/` and writes the
  normalized datasets to `data/processed/`.
- `models/` contains reusable fitted GAM objects.
- `outputs/primary/` contains primary tables and final figures.
- `outputs/primary/final_tables/` contains the national results for Table 1,
  the supplementary VE and model-input tables, and the VE source bibliography.
- `outputs/sensitivity/` contains the sensitivity results and their
  cross-analysis summary.
- `outputs/diagnostics/` contains data, model, calendar, held-out, and Monte
  Carlo checks.

Every VE input row records its source URL, source age group, source table,
citation key, and final or preliminary status. `references/ve_sources.bib`
contains the source references for VE and the other model inputs.
`scripts/build_ve_input_table.R` generates
`table_s1_ve_inputs.tex`, `table_s1_ve_inputs.csv`, and `ve_sources.bib` in
`outputs/primary/final_tables/`; the canonical runner calls it automatically.
The publication validator checks the exact season–age pairs, checks saved
draws against their source pools, and requires the supplementary CSV to match
the simulation input. The portrait LaTeX table uses `booktabs` and the
provided bibliography. It can be copied into the manuscript package without
re-entering any estimates.
The bibliography is a plain-text source record; running the analysis and
generating these tables does not require LaTeX or BibTeX.

`scripts/build_parameter_input_table.R` generates a concise portrait table of
empirical inputs, waning estimates, and key author-specified assumptions
from the completed run. Fitting and computational settings remain in the Methods,
analysis manifests, and code. Its multipage LaTeX output also requires `longtable`
and `array`. `scripts/build_national_curve_figure.R` displays normalized
national seasonal curves for ILI, laboratory positivity, and ILI+.
`scripts/build_waning_curve_figure.R` displays protection distributions from the
saved primary and age-specific draws and checks its calculations against the
decision engine. Both export PDF/PNG figures and CSV source data. These builders
run automatically after the analyses and can also regenerate the supplementary
artifacts from completed outputs without rerunning simulations. No builder
compiles the manuscript or supplement.

The publication input archive is versioned with the code. Its sources are
aggregate public surveillance and vaccination records, published estimates and
Census data. The pipeline creates the fitted models and outputs locally. The
input validation record and analysis manifests identify the files used in
each run.

The ILI+ sensitivity multiplies national ILINet ILI by national ICLS/NREVSS
positivity. Its output is a standardized outpatient-burden proxy, not a count
of laboratory-confirmed visits.

Code in this repository is available under the [MIT License](LICENSE).
