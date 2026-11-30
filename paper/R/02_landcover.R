## ESA WorldCover 2021 (v200, 10 m) on the 30 m NDVI grid. The map is
## projected by nearest neighbour to a 10 m grid nested in the 30 m grid and
## aggregated to class fractions and the majority class of each 30 m cell.

library(terra)
library(here)

ndvi <- rast(here("data", "derived", "ndvi_2013.tif"))
wc <- rast(here("data", "raw", "worldcover",
                "ESA_WorldCover_10m_2021_v200_N30E051_Map_studyarea.tif"))
classes <- c("10" = "tree", "20" = "shrubland", "30" = "grassland", "40" = "cropland",
             "50" = "built-up", "60" = "bare", "70" = "snow", "80" = "water",
             "90" = "wetland", "95" = "mangrove", "100" = "moss")

fine <- disagg(rast(ndvi), 3)
wc10 <- project(wc, fine, method = "near")
present <- sort(unique(values(wc10, mat = FALSE)))
present <- present[!is.na(present)]
frac <- rast(lapply(present, function(k) aggregate(wc10 == k, 3, mean)))
names(frac) <- classes[as.character(present)]
frac <- mask(frac, ndvi)
major <- which.max(frac)
major <- mask(major, ndvi)
levels(major) <- data.frame(id = seq_along(present), class = classes[as.character(present)])
writeRaster(frac, here("data", "derived", "landcover_fractions.tif"), overwrite = TRUE,
            datatype = "FLT4S", gdal = "COMPRESS=DEFLATE")
writeRaster(major, here("data", "derived", "landcover_majority.tif"), overwrite = TRUE,
            datatype = "INT1U", gdal = "COMPRESS=DEFLATE")

v13 <- values(ndvi, mat = FALSE)
v23 <- values(rast(here("data", "derived", "ndvi_2023.tif")), mat = FALSE)
m <- values(major, mat = FALSE)
ok <- !is.na(v13) & !is.na(m)
tab <- do.call(rbind, lapply(sort(unique(m[ok])), function(k) {
  s <- ok & m == k
  data.frame(class = classes[as.character(present[k])], cells = sum(s),
             share = sum(s) / sum(ok), ndvi2013_mean = mean(v13[s]),
             ndvi2023_mean = mean(v23[s]), ndvi2013_sd = sd(v13[s]), ndvi2023_sd = sd(v23[s]))
}))
write.csv(tab, here("output", "tables", "landcover_summary.csv"), row.names = FALSE)
print(tab)
