## The landscapes aggregated by averaging to 60 m and 120 m, and samples of
## non-overlapping windows of 7 and 15 cells at each grain, drawn within
## land-cover strata as at 30 m.

source(here::here("R", "common.R"))

lands <- landscapes()
lcf <- rast(here("data", "derived", "landcover_fractions.tif"))
cls <- names(lcf)
grains <- c(60L, 120L)

draw <- function(d, n, seed) {
  set.seed(seed)
  d <- d[sample.int(nrow(d)), ]
  d$round <- ave(seq_len(nrow(d)), d$landscape, FUN = seq_along)
  d <- d[order(d$round, sample.int(nrow(d))), ]
  d$round <- NULL
  head(d, n)
}
stratum_of <- function(f) {
  k <- which.max(f)
  if (f[k] >= 0.5 && cls[k] %in% c("cropland", "built-up", "bare")) cls[k] else "mixed"
}

win <- list()
for (i in seq_len(nrow(lands))) {
  id <- lands$landscape[i]
  e <- ext(lands$xmin[i], lands$xmax[i], lands$ymin[i], lands$ymax[i])
  fr30 <- crop(lcf, e)
  for (g in grains) {
    f <- g %/% 30L
    for (yr in c("2013", "2023")) {
      a <- aggregate(ndvi_landscape(id, yr), fact = f, fun = "mean")
      writeRaster(a, here("data", "derived", "landscapes", sprintf("%s_ndvi%s_%dm.tif", id, yr, g)),
                  overwrite = TRUE, datatype = "FLT8S")
    }
    fr <- as.matrix(aggregate(fr30, fact = f, fun = "mean"))
    nr <- L_SIZE %/% f
    for (w in c(7L, 15L)) {
      cen <- lattice_centres(nr, nr, w)
      h <- (w - 1L) %/% 2L
      for (cl in cen) {
        r <- (cl - 1L) %/% nr + 1L; cc <- (cl - 1L) %% nr + 1L
        idx <- as.vector(outer((r - h - 1L):(r + h - 1L) * nr, (cc - h):(cc + h), "+"))
        fw <- colMeans(fr[idx, , drop = FALSE], na.rm = TRUE)
        win[[length(win) + 1L]] <- data.frame(
          grain = g, w = w, landscape = id, cell_in_landscape = cl,
          stratum = stratum_of(fw), share_major = max(fw))
      }
    }
  }
}
win <- do.call(rbind, win)
samp <- list()
k <- 0L
for (g in grains) for (w in c(7L, 15L)) for (s in seq_along(STRATA)) {
  k <- k + 1L
  d <- win[win$grain == g & win$w == w & win$stratum == STRATA[s], ]
  if (nrow(d)) samp[[length(samp) + 1L]] <- draw(d, 25L, 900000L + 100L * k + s)
}
samp <- do.call(rbind, samp)
write.csv(win, here("output", "tables", "window_lattice_grain.csv"), row.names = FALSE)
write.csv(samp, here("output", "tables", "window_samples_grain.csv"), row.names = FALSE)
print(with(win, table(paste(grain, w), stratum)))
print(with(samp, table(paste(grain, w), stratum)))
