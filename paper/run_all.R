## Runs the complete analysis, from the download of the Landsat and WorldCover
## inputs to the tables, figures and numbers of the manuscript. Each step is a
## separate R process, so that the steps can also be run one at a time. The
## steps that are split into units of work (08, 09, 10, 11) accept a worker number
## and the number of workers, so that they can be run in parallel processes;
## finished units are skipped, so an interrupted run can be resumed.

Sys.setenv(LANG = "C.UTF-8", LC_ALL = "C.UTF-8")
steps <- list(
  c("R/00_download_inputs.R"),
  c("R/01_prepare_ndvi.R"),
  c("R/02_landcover.R"),
  c("R/03_landscapes_windows.R"),
  c("R/04_aggregate_grain.R"),
  c("R/05_simulate_landscapes.R"),
  c("R/06_metric_catalogue.R"),
  c("R/07_variograms.R"),
  c("R/08_benchmark_units.R", "1", "1"),
  c("R/09_strength_units.R", "1", "1"),
  c("R/10_extent_grain_units.R", "1", "1"),
  c("R/11_geodiv_centred.R"),
  c("R/12_decompose_time.R"),
  c("R/13_decompose_space.R"),
  c("R/14_decompose_check.R"),
  c("R/15_ndvi_processing.R"),
  c("R/16_combine.R"),
  c("R/17_redundancy.R"),
  c("R/18_evenness.R"),
  c("R/19_checks.R"),
  c("R/20_literature_survey.R"),
  c("R/21_summaries.R"),
  c("R/22_figures.R"),
  c("R/23_tables.R"),
  c("R/24_numbers.R"),
  c("R/25_session_info.R")
)
for (s in steps) {
  message(format(Sys.time()), " running ", paste(s, collapse = " "))
  status <- system2("Rscript", s)
  if (status != 0) stop("step failed: ", paste(s, collapse = " "))
}
