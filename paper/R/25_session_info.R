## Software versions, checksums of the raw inputs (compared with those recorded
## when the inputs were downloaded) and the lineage of the main outputs.

source(here::here("R", "common.R"))
suppressPackageStartupMessages(library(digest))

pk <- c("surfscape", "terra", "geodiv", "GLCMTextures", "glcm", "rasterdiv", "gstat", "sf",
        "Rcpp", "here")
vers <- data.frame(software = c("R", pk),
                   version = c(paste(R.version$major, R.version$minor, sep = "."),
                               vapply(pk, function(p) as.character(utils::packageVersion(p)), "")))
write.csv(vers, here("output", "tables", "software_versions.csv"), row.names = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()), here("logs", "sessionInfo.txt"))

rec <- read.csv(here("data", "raw", "SHA256SUMS.csv"))
now <- vapply(rec$file, function(f) digest::digest(file = here("data", "raw", f), algo = "sha256"), "")
chk <- data.frame(file = rec$file, recorded = rec$sha256, current = unname(now),
                  unchanged = rec$sha256 == unname(now))
write.csv(chk, here("logs", "raw_checksums_check.csv"), row.names = FALSE)
if (!all(chk$unchanged)) stop("raw inputs changed: ", paste(chk$file[!chk$unchanged], collapse = ", "))

lineage <- read.csv(text = "output,script,inputs
output/tables/ndvi_masking.csv,R/01_prepare_ndvi.R,data/raw/landsat
data/derived/ndvi_2013.tif,R/01_prepare_ndvi.R,data/raw/landsat; data/raw/border
data/derived/ndvi_2023.tif,R/01_prepare_ndvi.R,data/raw/landsat; data/raw/border
data/derived/landcover_fractions.tif,R/02_landcover.R,data/raw/worldcover
output/tables/landscapes.csv,R/03_landscapes_windows.R,data/derived
output/tables/window_samples.csv,R/03_landscapes_windows.R,data/derived
output/tables/simulated_landscapes.csv,R/05_simulate_landscapes.R,none (fixed seeds)
output/tables/metric_catalogue.csv,R/06_metric_catalogue.R,package functions
output/tables/variograms.csv,R/07_variograms.R,data/derived/landscapes
output/tables/benchmark_main_summary.csv,R/16_combine.R,output/rds/units (R/08_benchmark_units.R)
output/tables/strength_responses.csv,R/16_combine.R,output/rds/units (R/09_strength_units.R)
output/tables/extent_grain_summary.csv,R/16_combine.R,output/rds/units (R/10_extent_grain_units.R)
output/tables/benchmark_geodiv_centred_summary.csv,R/11_geodiv_centred.R,data/derived/landscapes
output/tables/decomposition_time_landscape.csv,R/12_decompose_time.R,data/derived/landscapes
output/tables/decomposition_time_w15.csv,R/12_decompose_time.R,data/derived/landscapes
output/tables/decomposition_time_scale.csv,R/12_decompose_time.R,data/derived/landscapes
output/tables/decomposition_time_studyarea.csv,R/12_decompose_time.R,data/derived
output/tables/decomposition_space_landscapes.csv,R/13_decompose_space.R,data/derived/landscapes
output/tables/decomposition_space_windows.csv,R/13_decompose_space.R,data/derived/landscapes
output/tables/decomposition_check_simulated.csv,R/14_decompose_check.R,output/tables/simulated_landscapes.csv
output/tables/decomposition_check_ties.csv,R/14_decompose_check.R,data/derived/landscapes
output/tables/previous_ndvi_properties.csv,R/15_ndvi_processing.R,data/raw/ndvi_previous; data/raw/landsat
output/tables/redundancy_spearman_ndvi.csv,R/17_redundancy.R,output/rds/benchmark_main_observed.rds
output/tables/evenness_configuration_room.csv,R/18_evenness.R,output/rds/units
output/tables/target_ties_check.csv,R/19_checks.R,data/derived/landscapes
output/survey/survey_coded.csv,R/20_literature_survey.R,data/raw/survey; data/survey/survey_coding.csv
output/tables/strength_ratios.csv,R/21_summaries.R,output/tables/strength_responses.csv
output/tables/extent_grain_bootstrap.csv,R/21_summaries.R,output/rds/units
output/tables/decomposition_share_time_space.csv,R/21_summaries.R,output/tables/decomposition_time_landscape.csv; output/tables/decomposition_space_landscapes.csv
output/tables/extent_class_changes.csv,R/21_summaries.R,output/tables/extent_grain_summary.csv; output/tables/benchmark_main_summary.csv
output/tables/extent_response_trends.csv,R/21_summaries.R,output/tables/extent_grain_bootstrap.csv
output/tables/extent_gtp_target_check.csv,R/21_summaries.R,output/rds/units
output/tables/decomposition_studyarea_dominance.csv,R/21_summaries.R,output/rasters/decomposition_w15_studyarea.tif
output/tables/subset_selected.csv,R/17_redundancy.R,output/rds/benchmark_main_observed.rds
output/tables/numbers.csv,R/24_numbers.R,output/tables")
info <- lapply(lineage$output, function(f) {
  p <- here(f)
  if (!file.exists(p)) return(c(rows = NA, sha256 = NA, modified = NA))
  rows <- if (grepl("\\.csv$", f)) nrow(read.csv(p)) else NA
  c(rows = rows, sha256 = digest::digest(file = p, algo = "sha256"),
    modified = format(file.mtime(p), "%Y-%m-%d %H:%M"))
})
lineage <- cbind(lineage, do.call(rbind, info))
write.csv(lineage, here("logs", "data_lineage.csv"), row.names = FALSE)
missing <- lineage$output[is.na(lineage$sha256)]
if (length(missing)) stop("outputs missing: ", paste(missing, collapse = ", "))
message("session information, checksums and lineage written")
