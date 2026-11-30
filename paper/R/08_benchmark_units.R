## Benchmark of all implementations in windows of 15 cells: the sampled
## windows of the 26 NDVI landscapes (40 per land-cover stratum; tests applied
## to the landscape that contains the window) and ten windows in each of the
## 30 simulated landscapes. One unit of work per landscape; finished units are
## skipped. Run as: Rscript R/08_benchmark_units.R <worker> <nworkers> [ndvi]
## (with "ndvi", only the units of the NDVI landscapes).

source(here::here("R", "common.R"))
source(here("R", "external_metrics.R"))
wa <- worker_args()

lands <- landscapes()
ws <- window_samples()
ws <- ws[ws$set == "bench15", ]
sim <- sim_table()
sw <- sim_windows()
sw <- sw[sw$set == "bench15", ]

## the windows of each simulated landscape are split into two units of five
units <- rbind(
  data.frame(unit = paste0("bench_ndvi_", lands$landscape), type = "ndvi",
             id = lands$landscape, seed = 400000L + seq_len(nrow(lands)), part = 0L),
  data.frame(unit = paste0("bench_sim_", rep(sim$id, each = 2L), "_h", 1:2), type = "sim",
             id = rep(sim$id, each = 2L), seed = rep(300000L + 100L * sim$range + sim$rep,
                                                     each = 2L) + c(0L, 50L),
             part = rep(1:2, nrow(sim))))
units <- units[units$type == "sim" | units$id %in% ws$landscape, ]
if ("ndvi" %in% commandArgs(trailingOnly = TRUE)) units <- units[units$type == "ndvi", ]
mine <- units[seq(wa[1], nrow(units), by = wa[2]), ]

for (i in seq_len(nrow(mine))) {
  u <- mine[i, ]
  f_out <- unit_file(u$unit)
  if (file.exists(f_out)) next
  if (deadline_reached(if (u$type == "ndvi") 720 else 420)) break
  if (u$type == "ndvi") {
    z <- ndvi_landscape(u$id, "2013")
    z23 <- ndvi_landscape(u$id, "2023")
    cells <- sort(ws$cell_in_landscape[ws$landscape == u$id])
    tests <- NDVI_TESTS
    skew <- 0
    target <- z23
    arrangement <- z23
  } else {
    s <- sim[sim$id == u$id, ]
    z <- rast(here(s$file_landscape))
    arrangement <- rast(here(s$file_arrangement))
    cells <- sw$cell[sw$id == u$id]
    cells <- if (u$part == 1L) head(cells, ceiling(length(cells) / 2)) else
      tail(cells, floor(length(cells) / 2))
    tests <- SIM_TESTS
    skew <- 2
    target <- NULL
  }
  run <- function(...) timed(ss_benchmark(
    z, w = 15L, nperm = NPERM, tests = tests, shift = 0.5, scale = 1.5, skew = skew,
    target = target, arrangement = arrangement, cells = cells, seed = u$seed,
    details = TRUE, ...))
  ext_log_reset()
  res <- list(
    builtin_fixed = run(metrics = ALL_BUILTIN, protocol = "fixed"),
    builtin_own = run(metrics = ALL_BUILTIN, protocol = "own"),
    texture_fixed = run(fun = texture_metrics, protocol = "fixed"),
    texture_own = run(fun = texture_metrics, protocol = "own"),
    rasterdiv_fixed = run(fun = rasterdiv_metrics, protocol = "fixed"),
    rasterdiv_own = run(fun = rasterdiv_metrics, protocol = "own"),
    unbinned = run(fun = unbinned_metrics, fun_input = "raster", protocol = "fixed"))
  saveRDS(list(unit = u, cells = cells, results = res, log = ext_log()), f_out)
  message(format(Sys.time()), " ", u$unit, " (", length(cells), " windows) done in ",
          round(sum(vapply(res, `[[`, numeric(1), "elapsed"))), " s")
}
