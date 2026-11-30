## Responses to tests of graded strength (fixed-range protocol), for the
## implementations that respond to arrangement: partial permutations of 5,
## 10, 20, 50 and 100% of the cells of a window, and uniform shifts, uniform
## stretches, rank-preserving reshapes and (NDVI) the observed 2013-2023
## distribution change at four strengths each. Windows: 20 of the benchmark
## windows of each land-cover stratum, and the benchmark windows of the
## simulated landscapes with a range of 10 cells.
## Run as: Rscript R/09_strength_units.R <worker> <nworkers>

source(here::here("R", "common.R"))
source(here("R", "external_metrics.R"))
wa <- worker_args()

PERM_FRACTIONS <- c(0.05, 0.1, 0.2, 0.5, 1)
SHIFTS <- c(0.1, 0.25, 0.5, 1)
SCALES <- c(1.1, 1.25, 1.5, 2)
WEIGHTS <- c(0.25, 0.5, 0.75, 1)
NPERM_STRENGTH <- 19L

ws <- window_samples()
ws <- ws[ws$set == "bench15", ]
ws <- do.call(rbind, lapply(STRATA, function(s) head(ws[ws$stratum == s, ], 20L)))
write.csv(ws, here("output", "tables", "window_samples_strength.csv"), row.names = FALSE)
sim <- sim_table()
sim <- sim[sim$range == 10, ]
sw <- sim_windows()
sw <- sw[sw$set == "bench15", ]

units <- rbind(
  data.frame(unit = paste0("strength_ndvi_", sort(unique(ws$landscape))), type = "ndvi",
             id = sort(unique(ws$landscape))),
  data.frame(unit = paste0("strength_sim_", sim$id), type = "sim", id = sim$id))
units$seed <- 950000L + seq_len(nrow(units)) * 100L
units$part <- 0L
## simulated landscapes without a complete unit are run in two halves of five
## windows each, so that a unit fits in a call of limited duration
half <- units$type == "sim" & !file.exists(vapply(units$unit, unit_file, ""))
if (any(half)) {
  h <- units[rep(which(half), each = 2L), ]
  h$part <- rep(1:2, sum(half))
  h$unit <- paste0(h$unit, "_h", h$part)
  h$seed <- h$seed + 50L * (h$part - 1L)
  units <- rbind(units[!half, ], h)
}
mine <- units[seq(wa[1], nrow(units), by = wa[2]), ]

## rank-preserving reshape of strength t: a weighted mean of the standardised
## values and of the standardised full reshape, rescaled to the mean and
## standard deviation of the surface
reshape_target <- function(z, t, skew) {
  v <- values(z)[, 1]
  full <- surfscape:::.ss_reshape(v, skew)
  zs <- (v - mean(v)) / psd(v)
  fs <- (full - mean(full)) / psd(full)
  y <- (1 - t) * zs + t * fs
  rast(z, vals = mean(v) + psd(v) * (y - mean(y)) / psd(y))
}
## observed distribution change of strength t: the sorted values of the
## first date moved a fraction t of the way to the sorted values of the second
observed_target <- function(z1, z2, t) {
  v1 <- values(z1)[, 1]
  s <- (1 - t) * sort(v1) + t * sort(values(z2)[, 1])
  out <- numeric(length(v1))
  out[order(v1, seq_along(v1))] <- s
  rast(z1, vals = out)
}

sets <- list(
  builtin = list(metrics = ALL_BUILTIN),
  texture = list(fun = texture_metrics),
  unbinned = list(fun = mixed_unbinned_metrics, fun_input = "raster"))

for (i in seq_len(nrow(mine))) {
  u <- mine[i, ]
  f_out <- unit_file(u$unit)
  if (file.exists(f_out)) next
  if (deadline_reached(230)) break
  if (u$type == "ndvi") {
    z <- ndvi_landscape(u$id, "2013")
    z23 <- ndvi_landscape(u$id, "2023")
    cells <- sort(ws$cell_in_landscape[ws$landscape == u$id])
    skew <- 0
  } else {
    z <- rast(here(sim$file_landscape[sim$id == u$id]))
    cells <- sw$cell[sw$id == u$id]
    if (u$part > 0L) cells <- if (u$part == 1L) head(cells, ceiling(length(cells) / 2)) else
      tail(cells, floor(length(cells) / 2))
    skew <- 2
  }
  ext_log_reset()
  res <- list()
  k <- 0L
  for (sname in names(sets)) {
    a <- sets[[sname]]
    call_b <- function(...) {
      k <<- k + 1L
      do.call(ss_benchmark, c(list(z, w = 15L, cells = cells, protocol = "fixed",
                                   seed = u$seed + k, details = TRUE), a, list(...)))
    }
    for (p in PERM_FRACTIONS) {
      res[[length(res) + 1L]] <- list(set = sname, kind = "permute", level = p,
        b = call_b(tests = "permute", nperm = NPERM_STRENGTH, perm_fraction = p))
    }
    for (j in seq_along(WEIGHTS)) {
      res[[length(res) + 1L]] <- list(set = sname, kind = "composition", level = j,
        b = call_b(tests = c("shift", "scale", "target"), shift = SHIFTS[j],
                   scale = SCALES[j], target = reshape_target(z, WEIGHTS[j], skew)))
      if (u$type == "ndvi") {
        res[[length(res) + 1L]] <- list(set = sname, kind = "observed", level = j,
          b = call_b(tests = "target", target = observed_target(z, z23, WEIGHTS[j])))
      }
    }
  }
  saveRDS(list(unit = u, cells = cells, results = res, log = ext_log(),
               levels = list(perm = PERM_FRACTIONS, shift = SHIFTS, scale = SCALES,
                             weight = WEIGHTS)), f_out)
  message(format(Sys.time()), " ", u$unit, " done")
}
