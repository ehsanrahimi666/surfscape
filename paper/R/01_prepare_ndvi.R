## NDVI of 30 July 2013 and 11 August 2023 from Landsat 8 OLI Collection 2
## Level-2 surface reflectance, in the native grid of the scenes (WGS 84 /
## UTM zone 39N), without resampling. Reflectance is obtained from the stored
## integers with the scale factor and offset given in the scene metadata.
## Cells are masked when flagged in QA_PIXEL as fill, dilated cloud, cirrus,
## cloud, cloud shadow or snow, or when the red or near-infrared value lies
## outside the valid range of the product (7273-43636). The study area is the
## polygon of the Najafabad, Qahdrijan and Falavarjan districts (cells whose
## centre falls inside it).

library(terra)
library(here)

products <- c("2013" = "LC08_L2SP_164037_20130730_20200912_02_T1",
              "2023" = "LC08_L2SP_164037_20230811_20230818_02_T1")
band <- function(p, b) rast(here("data", "raw", "landsat", p, paste0(p, "_", b, ".TIF")))

sr_scaling <- function(p) {
  x <- readLines(here("data", "raw", "landsat", p, paste0(p, "_MTL.txt")))
  x <- trimws(x)
  g0 <- which(x == "GROUP = LEVEL2_SURFACE_REFLECTANCE_PARAMETERS")
  g1 <- which(x == "END_GROUP = LEVEL2_SURFACE_REFLECTANCE_PARAMETERS")
  x <- x[g0:g1]
  get <- function(k) as.numeric(sub(".*= *", "", x[startsWith(x, paste(k, "="))]))
  c(mult_red = get("REFLECTANCE_MULT_BAND_4"), add_red = get("REFLECTANCE_ADD_BAND_4"),
    mult_nir = get("REFLECTANCE_MULT_BAND_5"), add_nir = get("REFLECTANCE_ADD_BAND_5"))
}

border <- vect(here("data", "raw", "border", "Border.shp"))
border <- project(border, crs(band(products[1], "SR_B4")))
area_mask <- function(r) rasterize(border, r, touches = FALSE)

qa_bad <- function(qa) {
  b <- 0L
  for (bit in 0:5) b <- b + 2L^bit
  app(qa, function(v) bitwAnd(as.integer(v), b) > 0L)
}

out <- list()
diag <- list()
for (yr in names(products)) {
  p <- products[[yr]]
  s <- sr_scaling(p)
  red <- crop(band(p, "SR_B4"), border, snap = "out")
  nir <- crop(band(p, "SR_B5"), border, snap = "out")
  qa <- crop(band(p, "QA_PIXEL"), border, snap = "out")
  if (length(out)) stopifnot(compareGeom(red, out[[1]]))
  inside <- !is.na(area_mask(red))
  bad_qa <- qa_bad(qa) & inside
  bad_sr <- (red < 7273 | red > 43636 | nir < 7273 | nir > 43636) & inside
  rr <- red * s[["mult_red"]] + s[["add_red"]]
  nr <- nir * s[["mult_nir"]] + s[["add_nir"]]
  ndvi <- (nr - rr) / (nr + rr)
  ndvi <- mask(ndvi, inside, maskvalues = c(0, NA))
  ndvi <- mask(ndvi, bad_qa | bad_sr, maskvalues = 1)
  names(ndvi) <- paste0("ndvi_", yr)
  out[[yr]] <- ndvi
  diag[[yr]] <- data.frame(
    year = yr, product = p, mult_red = s[["mult_red"]], add_red = s[["add_red"]],
    cells_in_area = global(inside, "sum", na.rm = TRUE)[[1]],
    masked_qa = global(bad_qa, "sum", na.rm = TRUE)[[1]],
    masked_sr_range = global(bad_sr & !bad_qa, "sum", na.rm = TRUE)[[1]],
    valid = global(!is.na(ndvi), "sum")[[1]])
}
both <- !is.na(out[["2013"]]) & !is.na(out[["2023"]])
for (yr in names(out)) {
  out[[yr]] <- mask(out[[yr]], both, maskvalues = 0)
  writeRaster(out[[yr]], here("data", "derived", paste0("ndvi_", yr, ".tif")),
              overwrite = TRUE, datatype = "FLT8S", gdal = "COMPRESS=DEFLATE")
}
diag <- do.call(rbind, diag)
diag$valid_both_years <- global(both, "sum", na.rm = TRUE)[[1]]
write.csv(diag, here("output", "tables", "ndvi_masking.csv"), row.names = FALSE)

psd <- function(v) sqrt(mean((v - mean(v))^2))
summ <- do.call(rbind, lapply(names(out), function(yr) {
  v <- values(out[[yr]], mat = FALSE)
  v <- v[!is.na(v)]
  q <- quantile(v, c(0.01, 0.25, 0.5, 0.75, 0.99), names = FALSE)
  data.frame(year = yr, nrow = nrow(out[[yr]]), ncol = ncol(out[[yr]]), n = length(v),
             mean = mean(v), sd = psd(v), skewness = mean((v - mean(v))^3) / psd(v)^3,
             min = min(v), q01 = q[1], q25 = q[2], median = q[3], q75 = q[4], q99 = q[5],
             max = max(v), distinct = length(unique(v)))
}))
write.csv(summ, here("output", "tables", "ndvi_summary.csv"), row.names = FALSE)
geo <- data.frame(crs = crs(out[[1]], describe = TRUE)$name,
                  epsg = crs(out[[1]], describe = TRUE)$code,
                  xmin = xmin(out[[1]]), xmax = xmax(out[[1]]),
                  ymin = ymin(out[[1]]), ymax = ymax(out[[1]]),
                  res = res(out[[1]])[1], area_km2 = expanse(border, unit = "km"))
write.csv(geo, here("output", "tables", "ndvi_grid.csv"), row.names = FALSE)
print(diag); print(summ); print(geo)
