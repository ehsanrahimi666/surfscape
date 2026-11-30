## Downloads the public inputs: the red, near-infrared and pixel quality bands
## and the metadata of the two Landsat 8 Collection 2 Level-2 scenes, from the
## Microsoft Planetary Computer copy of the USGS archive, and the part of the
## ESA WorldCover 2021 (v200) tile that covers the study area. Files that are
## already present are not downloaded again. SHA-256 checksums of all raw
## inputs are written to data/raw/SHA256SUMS.csv.

library(terra)
library(here)
library(jsonlite)
library(curl)

products <- c("LC08_L2SP_164037_20130730_20200912_02_T1",
              "LC08_L2SP_164037_20230811_20230818_02_T1")
item_ids <- sub("_\\d{8}_02_T1$", "_02_T1", products)
assets <- c(red = "SR_B4", nir08 = "SR_B5", qa_pixel = "QA_PIXEL",
            "mtl.txt" = "MTL", "mtl.xml" = "MTL")
stac <- "https://planetarycomputer.microsoft.com/api/stac/v1/search"
token_url <- "https://planetarycomputer.microsoft.com/api/sas/v1/token/landsat-c2-l2"
dir_ls <- here("data", "raw", "landsat")

need <- unlist(lapply(products, function(p) file.path(dir_ls, p, paste0(p, c(
  "_SR_B4.TIF", "_SR_B5.TIF", "_QA_PIXEL.TIF", "_MTL.txt", "_MTL.xml")))))
if (!all(file.exists(need))) {
  h <- new_handle()
  handle_setheaders(h, "Content-Type" = "application/json")
  handle_setopt(h, postfields = toJSON(list(collections = "landsat-c2-l2",
                                            ids = item_ids), auto_unbox = FALSE))
  items <- fromJSON(rawToChar(curl_fetch_memory(stac, handle = h)$content),
                    simplifyVector = FALSE)
  writeLines(toJSON(items, auto_unbox = TRUE, pretty = TRUE),
             file.path(dir_ls, "stac_items.json"))
  token <- fromJSON(rawToChar(curl_fetch_memory(token_url)$content))$token
  for (f in items$features) {
    for (a in names(assets)) {
      href <- f$assets[[a]]$href
      pid <- basename(dirname(href))
      dir.create(file.path(dir_ls, pid), showWarnings = FALSE, recursive = TRUE)
      out <- file.path(dir_ls, pid, basename(href))
      if (!file.exists(out)) curl_download(paste0(href, "?", token), out)
    }
  }
}
stopifnot(all(file.exists(need)))

dir_wc <- here("data", "raw", "worldcover")
dir.create(dir_wc, showWarnings = FALSE)
wc_file <- file.path(dir_wc, "ESA_WorldCover_10m_2021_v200_N30E051_Map_studyarea.tif")
if (!file.exists(wc_file)) {
  border <- vect(here("data", "raw", "border", "Border.shp"))
  wc <- rast(paste0("/vsicurl/https://esa-worldcover.s3.eu-central-1.amazonaws.com/",
                    "v200/2021/map/ESA_WorldCover_10m_2021_v200_N30E051_Map.tif"))
  wc <- crop(wc, ext(border) + 0.02, snap = "out")
  writeRaster(wc, wc_file, datatype = "INT1U", gdal = "COMPRESS=DEFLATE")
}

raw <- list.files(here("data", "raw"), recursive = TRUE, full.names = TRUE)
raw <- raw[!grepl("SHA256SUMS|stac_items", raw)]
sums <- data.frame(file = sub(paste0(here("data", "raw"), "/"), "", raw),
                   bytes = file.size(raw),
                   sha256 = vapply(raw, function(f) digest::digest(file = f, algo = "sha256"),
                                   character(1)), row.names = NULL)
write.csv(sums, here("data", "raw", "SHA256SUMS.csv"), row.names = FALSE)
print(sums)
