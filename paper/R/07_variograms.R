## Spatial scale of the NDVI pattern: empirical semivariograms of each
## landscape and year (4000 randomly sampled cells, lags up to 3 km in 60 m
## classes) and fitted exponential models with nugget. The practical range
## of the exponential model is three times its range parameter.

source(here::here("R", "common.R"))
suppressPackageStartupMessages({
  library(gstat)
  library(sf)
})

lands <- landscapes()
rows <- list()
emp <- list()
for (i in seq_len(nrow(lands))) {
  for (yr in c("2013", "2023")) {
    z <- ndvi_landscape(lands$landscape[i], yr)
    set.seed(700000L + 10L * i + as.integer(yr == "2023"))
    cells <- sample.int(ncell(z), 4000L)
    pts <- st_as_sf(data.frame(xyFromCell(z, cells), ndvi = values(z)[cells, 1]),
                    coords = c("x", "y"), crs = crs(z))
    v <- variogram(ndvi ~ 1, pts, cutoff = 3000, width = 60)
    sill0 <- mean(v$gamma[v$dist > 2000])
    f <- tryCatch(fit.variogram(v, vgm(psill = sill0, model = "Exp", range = 300,
                                       nugget = min(v$gamma))),
                  error = function(e) NULL, warning = function(w) {
                    message(lands$landscape[i], " ", yr, ": ", conditionMessage(w))
                    NULL
                  })
    conv <- !is.null(f) && !isTRUE(attr(f, "singular"))
    rows[[length(rows) + 1L]] <- data.frame(
      landscape = lands$landscape[i], year = yr, dominant = lands$dominant[i],
      variance = psd(values(z)[, 1])^2,
      nugget = if (conv) f$psill[1] else NA_real_,
      partial_sill = if (conv) f$psill[2] else NA_real_,
      practical_range_m = if (conv) 3 * f$range[2] else NA_real_,
      empirical_95_m = v$dist[which(v$gamma >= 0.95 * sill0)[1]],
      fitted = conv)
    emp[[length(emp) + 1L]] <- data.frame(landscape = lands$landscape[i], year = yr,
                                          dist = v$dist, gamma = v$gamma, np = v$np)
  }
}
rows <- do.call(rbind, rows)
write.csv(rows, here("output", "tables", "variograms.csv"), row.names = FALSE)
write.csv(do.call(rbind, emp), here("output", "tables", "variograms_empirical.csv"),
          row.names = FALSE)
print(rows)
print(summary(rows$practical_range_m))
print(aggregate(practical_range_m ~ dominant + year, rows, median))
