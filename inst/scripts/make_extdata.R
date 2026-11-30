## How the example data in inst/extdata were made (run from the package root
## after the paper scripts paper/R/00-03 have produced the NDVI landscapes).
## ndvi_2013.tif, ndvi_2023.tif: landscape L01 (200 x 200 cells, 30 m,
## WGS 84 / UTM zone 39N) of the study area west of Isfahan, NDVI from
## Landsat 8 Collection 2 Level-2 surface reflectance of 30 July 2013 and
## 11 August 2023. sites.csv: twelve example locations drawn at random at
## least 30 cells from the edge, for the examples of ss_extract().

library(terra)
for (yr in c("2013", "2023")) {
  r <- rast(file.path("paper", "data", "derived", "landscapes", paste0("L01_ndvi", yr, ".tif")))
  names(r) <- paste0("ndvi_", yr)
  writeRaster(r, file.path("inst", "extdata", paste0("ndvi_", yr, ".tif")), overwrite = TRUE,
              datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
}
set.seed(2013)
r <- rast(file.path("inst", "extdata", "ndvi_2013.tif"))
rc <- cbind(sample(31:170, 12), sample(31:170, 12))
xy <- xyFromCell(r, cellFromRowCol(r, rc[, 1], rc[, 2]))
write.csv(data.frame(site = sprintf("S%02d", 1:12), x = xy[, 1], y = xy[, 2]),
          file.path("inst", "extdata", "sites.csv"), row.names = FALSE)
