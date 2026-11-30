## The NDVI surfaces analysed in the previous version of the manuscript
## (data/raw/ndvi_previous, WGS 84 / UTM zone 41N) compared with the original
## scenes. (1) Which formula reproduces their values: NDVI of surface
## reflectance or NDVI of the stored integers (without scale factor and
## offset). (2) Geometry: the previous surfaces are matched cell by cell with
## the original pixels after projection by nearest neighbour, allowing offsets
## of up to three pixels; the offsets give the registration of each date and
## of the two dates to each other. (3) Properties of the previous surfaces and
## of NDVI in the native grid.

source(here::here("R", "common.R"))

products <- c("2013" = "LC08_L2SP_164037_20130730_20200912_02_T1",
              "2023" = "LC08_L2SP_164037_20230811_20230818_02_T1")
band <- function(p, b) rast(here("data", "raw", "landsat", p, paste0(p, "_", b, ".TIF")))
prev <- lapply(c("2013", "2023"), function(y)
  rast(here("data", "raw", "ndvi_previous", sprintf("NDVI-%s.tif", y))))
names(prev) <- c("2013", "2023")
new <- lapply(c("2013", "2023"), function(y) rast(here("data", "derived", sprintf("ndvi_%s.tif", y))))
names(new) <- c("2013", "2023")

e <- ext(project(as.polygons(ext(prev[[1]]), crs = crs(prev[[1]])),
                 crs(band(products[1], "SR_B4")))) + 900
native <- lapply(products, function(p) {
  r <- crop(band(p, "SR_B4"), e); n <- crop(band(p, "SR_B5"), e)
  rr <- r * 2.75e-5 - 0.2; nr <- n * 2.75e-5 - 0.2
  list(dn = (n - r) / (n + r), sr = (nr - rr) / (nr + rr))
})

## ---- (1) formula and (2) geometry ------------------------------------------
fit <- list()
offs <- list()
for (y in c("2013", "2023")) {
  v <- values(prev[[y]], mat = FALSE)
  ok <- is.finite(v)
  for (f in c("sr", "dn")) {
    w <- values(project(native[[y]][[f]], prev[[y]], method = "near"), mat = FALSE)
    s <- ok & is.finite(w)
    fit[[length(fit) + 1L]] <- data.frame(
      year = y, formula = f, n = sum(s), pearson = cor(v[s], w[s]),
      exact = mean(abs(v[s] - w[s]) < 1e-6), median_abs_diff = median(abs(v[s] - w[s])))
  }
  dx <- rep(NA_integer_, length(v)); dy <- dx
  for (r in 0:3) for (a in -r:r) for (b in -r:r) {
    if (max(abs(a), abs(b)) != r) next
    w <- values(project(shift(native[[y]]$dn, dx = 30 * a, dy = 30 * b), prev[[y]],
                        method = "near"), mat = FALSE)
    h <- ok & is.na(dx) & is.finite(w) & abs(w - v) < 1e-6
    dx[h] <- a; dy[h] <- b
  }
  offs[[y]] <- data.frame(dx = dx, dy = dy)
}
fit <- do.call(rbind, fit)
both <- !is.na(offs[["2013"]]$dx) & !is.na(offs[["2023"]]$dx)
geom <- data.frame(
  year = c("2013", "2023"),
  matched = c(mean(!is.na(offs[["2013"]]$dx[is.finite(values(prev[["2013"]], mat = FALSE))])),
              mean(!is.na(offs[["2023"]]$dx[is.finite(values(prev[["2023"]], mat = FALSE))]))),
  mean_dx = c(mean(offs[["2013"]]$dx, na.rm = TRUE), mean(offs[["2023"]]$dx, na.rm = TRUE)),
  mean_dy = c(mean(offs[["2013"]]$dy, na.rm = TRUE), mean(offs[["2023"]]$dy, na.rm = TRUE)))
dd <- data.frame(ddx = offs[["2023"]]$dx[both] - offs[["2013"]]$dx[both],
                 ddy = offs[["2023"]]$dy[both] - offs[["2013"]]$dy[both])
reg <- as.data.frame(table(dd), responseName = "cells")
reg <- reg[reg$cells > 0, ]
reg$share <- reg$cells / sum(reg$cells)
write.csv(fit, here("output", "tables", "previous_ndvi_formula.csv"), row.names = FALSE)
write.csv(geom, here("output", "tables", "previous_ndvi_geometry.csv"), row.names = FALSE)
write.csv(reg, here("output", "tables", "previous_ndvi_registration.csv"), row.names = FALSE)

## ---- (3) properties of the surfaces ------------------------------------------
props <- function(r) {
  m <- as.matrix(r, wide = TRUE)
  v <- m[is.finite(m)]
  ph <- cbind(as.vector(m[, -ncol(m)]), as.vector(m[, -1]))
  pv <- cbind(as.vector(m[-nrow(m), ]), as.vector(m[-1, ]))
  p <- rbind(ph, pv)
  p <- p[is.finite(p[, 1]) & is.finite(p[, 2]), ]
  data.frame(n = length(v), mean = mean(v), sd = psd(v),
             skewness = mean((v - mean(v))^3) / psd(v)^3,
             identical_neighbours = mean(p[, 1] == p[, 2]),
             lag1 = 1 - mean((p[, 1] - p[, 2])^2) / 2 / psd(v)^2,
             moran = as.numeric(autocor(r, method = "moran", global = TRUE)))
}
inside <- function(r) {
  b <- project(vect(here("data", "raw", "border", "Border.shp")), crs(r))
  mask(r, b)
}
tab <- list()
for (y in c("2013", "2023")) {
  tab[[length(tab) + 1L]] <- cbind(year = y, surface = "previous (UTM 41N)", props(prev[[y]]))
  dn <- inside(crop(native[[y]]$dn, new[[y]]))
  dn <- mask(dn, new[[y]])
  tab[[length(tab) + 1L]] <- cbind(year = y, surface = "integer NDVI, native grid", props(dn))
  tab[[length(tab) + 1L]] <- cbind(year = y, surface = "reflectance NDVI, native grid (new)",
                                   props(new[[y]]))
  v1 <- values(dn, mat = FALSE); v2 <- values(new[[y]], mat = FALSE)
  s <- is.finite(v1) & is.finite(v2)
  tab[[length(tab)]]$spearman_with_integer_ndvi <- cor(v1[s], v2[s], method = "spearman")
}
tab <- do.call(rbind, lapply(tab, function(d) {
  if (is.null(d$spearman_with_integer_ndvi)) d$spearman_with_integer_ndvi <- NA_real_
  d
}))
write.csv(tab, here("output", "tables", "previous_ndvi_properties.csv"), row.names = FALSE)
print(fit); print(geom); print(reg); print(tab)
