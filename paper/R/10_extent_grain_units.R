## Extent and grain. For every window size (5, 9, 15, 31 and 61 cells) an
## independent sample of non-overlapping windows (no shared centres), and
## every landscape as a single window; for the NDVI landscapes aggregated to
## 60 m and 120 m, windows of 7 and 15 cells. Built-in metrics, Moran's I and
## Geary's C of terra and the GLCMTextures textures.
## Run as: Rscript R/10_extent_grain_units.R <worker> <nworkers>

source(here::here("R", "common.R"))
source(here("R", "external_metrics.R"))
wa <- worker_args()

lands <- landscapes()
ws <- window_samples()
ws <- ws[ws$set == "extent", ]
wg <- read.csv(here("output", "tables", "window_samples_grain.csv"))
sim <- sim_table()
sw <- sim_windows()
sw <- sw[sw$set == "extent", ]

units <- rbind(
  data.frame(unit = paste0("extent_ndvi_", lands$landscape), type = "ndvi", id = lands$landscape),
  data.frame(unit = paste0("extent_sim_", sim$id), type = "sim", id = sim$id),
  data.frame(unit = paste0("grain_ndvi_", lands$landscape), type = "grain", id = lands$landscape))
units$seed <- 600000L + seq_len(nrow(units)) * 100L
mine <- units[seq(wa[1], nrow(units), by = wa[2]), ]

bench_sets <- function(z, w, cells, tests, skew, target, arrangement, seed) {
  run <- function(...) timed(ss_benchmark(
    z, w = w, nperm = NPERM, tests = tests, shift = 0.5, scale = 1.5, skew = skew,
    target = target, arrangement = arrangement, cells = cells, seed = seed,
    details = TRUE, ...))
  list(builtin_fixed = run(metrics = ALL_BUILTIN, protocol = "fixed"),
       glcmtex_fixed = run(fun = glcm_texture_metrics, protocol = "fixed"),
       glcmtex_own = run(fun = glcm_texture_metrics, protocol = "own"),
       terra = run(fun = terra_metrics, fun_input = "raster", protocol = "fixed"))
}

for (i in seq_len(nrow(mine))) {
  u <- mine[i, ]
  f_out <- unit_file(u$unit)
  if (file.exists(f_out)) next
  if (deadline_reached(300)) break
  ext_log_reset()
  res <- list()
  if (u$type == "sim") {
    s <- sim[sim$id == u$id, ]
    z <- rast(here(s$file_landscape))
    arr <- rast(here(s$file_arrangement))
    for (w in SIZES) {
      cells <- sw$cell[sw$id == u$id & sw$w == w]
      res[[paste0("w", w)]] <- bench_sets(z, w, cells, SIM_TESTS, 2, NULL, arr, u$seed + w)
    }
    res$landscape <- bench_sets(z, "landscape", NULL, SIM_TESTS, 2, NULL, arr, u$seed)
  } else if (u$type == "ndvi") {
    z <- ndvi_landscape(u$id, "2013")
    z23 <- ndvi_landscape(u$id, "2023")
    for (w in SIZES) {
      cells <- sort(ws$cell_in_landscape[ws$landscape == u$id & ws$w == w])
      if (length(cells)) {
        res[[paste0("w", w)]] <- bench_sets(z, w, cells, NDVI_TESTS, 0, z23, z23, u$seed + w)
      }
    }
    res$landscape <- bench_sets(z, "landscape", NULL, NDVI_TESTS, 0, z23, z23, u$seed)
  } else {
    for (g in c(60L, 120L)) {
      z <- ndvi_landscape(u$id, "2013", g)
      z23 <- ndvi_landscape(u$id, "2023", g)
      for (w in c(7L, 15L)) {
        cells <- sort(wg$cell_in_landscape[wg$landscape == u$id & wg$grain == g & wg$w == w])
        if (length(cells)) {
          res[[sprintf("g%d_w%d", g, w)]] <- bench_sets(z, w, cells, NDVI_TESTS, 0, z23, z23,
                                                       u$seed + g + w)
        }
      }
    }
  }
  saveRDS(list(unit = u, results = res, log = ext_log()), f_out)
  message(format(Sys.time()), " ", u$unit, " done")
}
