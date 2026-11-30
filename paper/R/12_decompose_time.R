## Decomposition of the 2013-2023 NDVI change. (1) Landscape level, each of
## the 26 landscapes as one window. (2) Windows of 15 cells in each landscape,
## summarised by landscape and by the land-cover stratum of the window.
## (3) Windows of 5-61 cells. (4) Maps of the whole study area, windows of 15
## cells. Run as: Rscript R/12_decompose_time.R [landscape|windows|scale|maps]

source(here::here("R", "common.R"))
source(here("R", "external_metrics.R"))
dir.create(here("output", "rasters"), showWarnings = FALSE)

parts <- commandArgs(trailingOnly = TRUE)
if (!length(parts)) parts <- c("landscape", "windows", "scale", "maps")
lands <- landscapes()
lcf <- rast(here("data", "derived", "landcover_fractions.tif"))
cls <- names(lcf)
comp_names <- c("_total", "_global", "_local", "_config")

## land-cover stratum of the window of w cells centred on each cell
window_stratum <- function(fr, w) {
  f <- focal(fr, w = w, fun = "mean", na.rm = FALSE)
  m <- as.matrix(f)
  k <- max.col(replace(m, is.na(m), -1), ties.method = "first")
  share <- m[cbind(seq_len(nrow(m)), k)]
  s <- ifelse(share >= 0.5 & cls[k] %in% c("cropland", "built-up", "bare"), cls[k], "mixed")
  s[is.na(share)] <- NA
  s
}

if ("landscape" %in% parts) {
  out <- list()
  for (i in seq_len(nrow(lands))) {
    id <- lands$landscape[i]
    z13 <- ndvi_landscape(id, "2013"); z23 <- ndvi_landscape(id, "2023")
    v13 <- values(z13)[, 1]; v23 <- values(z23)[, 1]
    ext_log_reset()
    d <- list(
      builtin = ss_decompose_landscape(z13, z23, metrics = ALL_BUILTIN),
      external = ss_decompose_landscape(z13, z23, fun = mixed_unbinned_metrics),
      glcmtex_fixed = ss_decompose_landscape(z13, z23, fun = function(r)
        glcm_texture_metrics(as.matrix(r, wide = TRUE), surface = c(v13, v23))),
      glcmtex_own = ss_decompose_landscape(z13, z23, fun = function(r)
        glcm_texture_metrics(as.matrix(r, wide = TRUE), surface = values(r)[, 1])))
    d$builtin$metric <- paste0("surfscape_", d$builtin$metric)
    d$glcmtex_own$metric <- sub("^glcmtex_", "glcmtexown_", d$glcmtex_own$metric)
    out[[i]] <- cbind(landscape = id, dominant = lands$dominant[i],
                      do.call(rbind, lapply(names(d), function(s) cbind(set = s, d[[s]]))))
    lg <- ext_log()
    if (nrow(lg)) message(id, ": ", paste(lg$metric, lg$type, lg$n, collapse = "; "))
  }
  write.csv(do.call(rbind, out), here("output", "tables", "decomposition_time_landscape.csv"),
            row.names = FALSE)
  message("landscape level done")
}

if ("windows" %in% parts) {
  rows <- list()
  for (i in seq_len(nrow(lands))) {
    id <- lands$landscape[i]
    z13 <- ndvi_landscape(id, "2013"); z23 <- ndvi_landscape(id, "2023")
    e <- ext(z13)
    st <- window_stratum(crop(lcf, e), 15L)
    d <- ss_decompose(z13, z23, metrics = ALL_BUILTIN, w = 15)
    keep <- c("smean", "sq", "sent", "sr1", "sdq", "slac", "gcon", "gcor")
    writeRaster(d[[paste0(rep(keep, each = 4), comp_names)]],
                here("output", "rasters", sprintf("decomposition_w15_%s.tif", id)),
                overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=DEFLATE")
    dv <- values(d)
    for (m in ALL_BUILTIN) {
      cm <- dv[, paste0(m, comp_names)]
      ok <- stats::complete.cases(cm) & !is.na(st)
      for (s in c("all", STRATA)) {
        sel <- ok & (s == "all" | st == s)
        if (sum(sel) < 100L) next
        x <- cm[sel, , drop = FALSE]
        rows[[length(rows) + 1L]] <- data.frame(
          landscape = id, dominant = lands$dominant[i], stratum = s, metric = m,
          n = nrow(x), max_residual = max(abs(x[, 1] - rowSums(x[, 2:4]))),
          mad_total = mean(abs(x[, 1])), mad_global = mean(abs(x[, 2])),
          mad_local = mean(abs(x[, 3])), mad_config = mean(abs(x[, 4])),
          mean_total = mean(x[, 1]), mean_config = mean(x[, 4]),
          sign_disagree = if (any(abs(x[, 4]) > 1e-12 * max(abs(x[, 1]))))
            mean(sign(x[abs(x[, 4]) > 1e-12 * max(abs(x[, 1])), 1]) !=
                   sign(x[abs(x[, 4]) > 1e-12 * max(abs(x[, 1])), 4])) else NA_real_)
      }
    }
    message(id, " windows done")
  }
  write.csv(do.call(rbind, rows), here("output", "tables", "decomposition_time_w15.csv"),
            row.names = FALSE)
}

if ("scale" %in% parts) {
  keep <- c("sq", "sent", "sr1", "sdq", "slac", "gcon", "gcor")
  sp <- list()
  for (i in seq_len(nrow(lands))) {
    id <- lands$landscape[i]
    p <- ss_scale_profile(ndvi_landscape(id, "2013"), ndvi_landscape(id, "2023"),
                          metrics = keep, w_seq = SIZES, progress = FALSE)
    sp[[i]] <- cbind(landscape = id, dominant = lands$dominant[i], p)
    message(id, " scale profile done")
  }
  write.csv(do.call(rbind, sp), here("output", "tables", "decomposition_time_scale.csv"),
            row.names = FALSE)
}

if ("maps" %in% parts) {
  z13 <- rast(here("data", "derived", "ndvi_2013.tif"))
  z23 <- rast(here("data", "derived", "ndvi_2023.tif"))
  d <- ss_decompose(z13, z23, metrics = c("sq", "sr1", "gcon"), w = 15)
  writeRaster(d, here("output", "rasters", "decomposition_w15_studyarea.tif"),
              overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=DEFLATE")
  st <- window_stratum(lcf, 15L)
  dv <- values(d)
  rows <- list()
  for (m in c("sq", "sr1", "gcon")) {
    cm <- dv[, paste0(m, comp_names)]
    ok <- stats::complete.cases(cm) & !is.na(st)
    for (s in c("all", STRATA)) {
      sel <- ok & (s == "all" | st == s)
      x <- cm[sel, , drop = FALSE]
      rows[[length(rows) + 1L]] <- data.frame(
        stratum = s, metric = m, n = nrow(x), mad_total = mean(abs(x[, 1])),
        mad_global = mean(abs(x[, 2])), mad_local = mean(abs(x[, 3])),
        mad_config = mean(abs(x[, 4])))
    }
  }
  write.csv(do.call(rbind, rows), here("output", "tables", "decomposition_time_studyarea.csv"),
            row.names = FALSE)
  message("study area maps done")
}
