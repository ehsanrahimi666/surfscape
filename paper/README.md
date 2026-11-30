# Analyses for "Composition and configuration in continuous landscape metrics"

R scripts that reproduce the analyses, tables and figures of the manuscript
from the original Landsat 8 scenes and the ESA WorldCover map of the study
area west of Isfahan (Iran).

## Requirements

- R (>= 4.1; the analyses were run with R 4.6.2)
- R packages: surfscape 0.4.0, terra, geodiv, GLCMTextures, glcm, rasterdiv,
  gstat, sf, here, digest. The versions used are written to
  `output/tables/software_versions.csv` and `logs/sessionInfo.txt`.
- The study-area boundary `Border.shp` in `data/raw/border/` and, for step 15 only,
  the NDVI surfaces analysed in earlier versions of the manuscript
  (`data/raw/ndvi_previous/NDVI-2013.tif`, `NDVI-2023.tif`); both are part of
  the data deposit cited in the article, not of this repository.
- Internet access for step 00, which downloads the Landsat 8 OLI Collection 2
  Level-2 scenes LC08_L2SP_164037_20130730_20200912_02_T1 and
  LC08_L2SP_164037_20230811_20230818_02_T1 and the ESA WorldCover 2021 tile
  N30E051 from the Microsoft Planetary Computer, and for step 20, which queries
  OpenAlex and Crossref. The checksums of the downloaded files are written to
  `data/raw/SHA256SUMS.csv` and checked again by step 25.

## Running

From this folder:

```
Rscript run_all.R
```

runs every step in order. Steps 08, 09, 10 and 11 are split into units of
work (one landscape each), which can be run in several processes, for example

```
Rscript R/08_benchmark_units.R 1 2 &
Rscript R/08_benchmark_units.R 2 2 &
```

Each unit is saved in `output/rds/units/` and skipped if it exists, so an
interrupted run can be resumed. `worker_chain.sh` and `serial_driver.sh` run
the steps in two parallel processes and one sequential process.
`run_chunk.sh <seconds> <worker> <nworkers>` runs the units of steps 09, 11, 10
and 08 for one worker but starts no unit that would not finish within the given
number of seconds, for computers on which a process may run only for a limited
time; repeated calls complete all units.

## Steps

| script | output |
|---|---|
| `00_download_inputs.R` | Landsat scenes, WorldCover tile, checksums |
| `01_prepare_ndvi.R` | NDVI from surface reflectance in the native grid, cloud masking |
| `02_landcover.R` | WorldCover class fractions per 30 m cell |
| `03_landscapes_windows.R` | the 6 x 6 km landscapes and the window samples |
| `04_aggregate_grain.R` | landscapes aggregated to 60 and 120 m, and their windows |
| `05_simulate_landscapes.R` | 30 Gaussian random fields and their windows |
| `06_metric_catalogue.R` | the 75 implementations and their expected classes |
| `07_variograms.R` | semivariograms of each landscape and year |
| `08_benchmark_units.R` | benchmark of all implementations, 15-cell windows |
| `09_strength_units.R` | tests of graded strength |
| `10_extent_grain_units.R` | benchmark at window sizes of 5-61 cells, at the landscape level and at 60 and 120 m |
| `11_geodiv_centred.R` | geodiv autocorrelation and spectral metrics on centred windows |
| `12_decompose_time.R` | decomposition of the 2013-2023 change |
| `13_decompose_space.R` | decomposition of differences between landscapes and between windows |
| `14_decompose_check.R` | checks of the decomposition software and of tied values |
| `15_ndvi_processing.R` | comparison of the earlier NDVI surfaces with the original scenes |
| `16_combine.R` | pooled benchmark tables |
| `17_redundancy.R`, `18_evenness.R` | correlations among metrics, room for arrangement |
| `19_checks.R` | distinct values per window (rasterdiv), tied values |
| `20_literature_survey.R` | survey of the studies citing two works on surface metrics |
| `21_summaries.R` | ratios at matched magnitude, rank stability, bootstrap over landscapes, classes and responses by window size, shares of configuration over time and between landscapes |
| `22_figures.R`, `23_tables.R` | figures and tables |
| `24_numbers.R` | every number quoted in the text, with its source file |
| `25_session_info.R` | software versions, input checksums and output lineage |

`external_metrics.R` contains the functions that evaluate the metrics of
geodiv, terra, GLCMTextures, glcm and rasterdiv on one window. Errors and
warnings raised by these functions are recorded, not suppressed. The coding
of the survey abstracts is in `data/survey/survey_coding.csv`; step 20 checks
that every quoted excerpt occurs in the abstract.

All random steps use fixed seeds, and the sampled window locations are
written to `output/tables/`.
