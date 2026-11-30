## Settings and helpers shared by the analysis scripts.

suppressPackageStartupMessages({
  library(terra)
  library(here)
  library(surfscape)
})
terraOptions(progress = 0)

L_SIZE <- 200L
SIZES <- c(5L, 9L, 15L, 31L, 61L)
STRATA <- c("cropland", "built-up", "bare", "mixed")
NPERM <- 39L
ALL_BUILTIN <- ss_metric_list()$metric
NDVI_TESTS <- c("permute", "shift", "scale", "reshape", "target", "rearrange")
SIM_TESTS <- c("permute", "shift", "scale", "reshape", "rearrange")

landscapes <- function() read.csv(here("output", "tables", "landscapes.csv"))
window_samples <- function() read.csv(here("output", "tables", "window_samples.csv"))
sim_table <- function() read.csv(here("output", "tables", "simulated_landscapes.csv"))
sim_windows <- function() read.csv(here("output", "tables", "simulated_windows.csv"))

ndvi_landscape <- function(id, year, grain = 30L) {
  f <- if (grain == 30L) sprintf("%s_ndvi%s.tif", id, year) else
    sprintf("%s_ndvi%s_%dm.tif", id, year, grain)
  rast(here("data", "derived", "landscapes", f))
}

## worker number and number of workers from the command line
worker_args <- function() {
  a <- suppressWarnings(as.integer(commandArgs(trailingOnly = TRUE)))
  a <- a[!is.na(a)]
  if (length(a) < 2L) c(1L, 1L) else a[1:2]
}

unit_file <- function(name) here("output", "rds", "units", paste0(name, ".rds"))

## non-overlapping windows of w cells on a lattice over a grid of nr x nc
## cells, keeping every second window in each direction; centre cells
lattice_centres <- function(nr, nc, w) {
  h <- (w - 1L) %/% 2L
  keep_r <- seq(0L, nr %/% w - 1L, by = 2L)
  keep_c <- seq(0L, nc %/% w - 1L, by = 2L)
  g <- expand.grid(a = keep_r, b = keep_c)
  rr <- g$a * w + h + 1L
  cc <- g$b * w + h + 1L
  (rr - 1L) * nc + cc
}

psd <- function(v) sqrt(mean((v - mean(v))^2))

timed <- function(expr) {
  t0 <- proc.time()[3]
  out <- expr
  out$elapsed <- unname(proc.time()[3] - t0)
  out
}

## families of implementations, in the order used in tables and figures
FAMILIES <- c("Amplitude and moments", "Bearing area", "Information-theoretic",
              "Slope, surface area and summits", "Lacunarity", "Autocorrelation",
              "Autocorrelation length and spectrum", "GLCM, equal-range grey levels",
              "GLCM, equal-probability grey levels")
family_of <- function(m) {
  pkg <- sub("_.*$", "", m)
  nm <- sub("^[^_]+_", "", m)
  if (pkg == "surfscape") {
    if (nm %in% c("smean", "sa", "sq", "ssk", "sku", "sp", "sv", "sz", "s10z", "scv"))
      return("Amplitude and moments")
    if (nm %in% c("sent", "srao")) return("Information-theoretic")
    if (nm == "sr1") return("Autocorrelation")
    if (nm %in% c("sdq", "sdr")) return("Slope, surface area and summits")
    if (nm == "slac") return("Lacunarity")
    return("GLCM, equal-range grey levels")
  }
  if (pkg == "geodiv") {
    if (nm %in% c("sa", "sq", "ssk", "sku", "s10z", "smean", "sv", "sph"))
      return("Amplitude and moments")
    if (nm %in% c("sbi", "sci", "svi", "sk", "spk", "svk")) return("Bearing area")
    if (nm %in% c("sdq", "sdq6", "sdr", "sds", "ssc", "sfd")) return("Slope, surface area and summits")
    return("Autocorrelation length and spectrum")
  }
  if (pkg == "terra") return("Autocorrelation")
  if (pkg == "rasterdiv") return("Information-theoretic")
  if (grepl("^glcmtex_prob", m) || grepl("^glcmtexown_prob", m)) return("GLCM, equal-probability grey levels")
  "GLCM, equal-range grey levels"
}

## readable label of an implementation: package abbreviation and metric
impl_label <- function(m) {
  ss <- c(smean = "mean", sa = "Sa", sq = "Sq", ssk = "Ssk", sku = "Sku", sp = "Sp", sv = "Sv",
          sz = "Sz", s10z = "S10z", scv = "CV", sent = "Shannon entropy", srao = "Rao's Q",
          sr1 = "lag-1 autocorrelation", sdq = "Sdq", sdr = "Sdr", slac = "lacunarity",
          gcon = "GLCM contrast", gdis = "GLCM dissimilarity", ghom = "GLCM homogeneity",
          gasm = "GLCM ASM", gent = "GLCM entropy", gcor = "GLCM correlation")
  gd <- c(sa = "Sa", sq = "Sq", ssk = "Ssk", sku = "Sku", s10z = "S10z", smean = "mean",
          sv = "Sv", sph = "Sph", sbi = "Sbi", sci = "Sci", svi = "Svi", sk = "Sk", spk = "Spk",
          svk = "Svk", sdq = "Sdq", sdq6 = "Sdq6", sdr = "Sdr", sds = "Sds", ssc = "Ssc",
          sfd = "Sfd", scl20 = "Scl20", str20 = "Str20", srw = "Srw", srwi = "Srwi", shw = "Shw")
  tx <- c(contrast = "contrast", dissimilarity = "dissimilarity", homogeneity = "homogeneity",
          ASM = "ASM", entropy = "entropy", mean = "mean", variance = "variance",
          correlation = "correlation", second_moment = "second moment")
  vapply(m, function(x) {
    nm <- sub("^[^_]+_", "", x)
    if (grepl("^surfscape_", x)) return(paste0("ss: ", ss[[nm]]))
    if (grepl("^geodiv_", x)) return(paste0("gd: ", gd[[nm]]))
    if (x == "terra_moran") return("terra: Moran's I")
    if (x == "terra_geary") return("terra: Geary's C")
    if (grepl("^glcmtexown_prob_", x)) return(paste0("GT-p (own): ", tx[[sub("^glcmtexown_prob_", "", x)]]))
    if (grepl("^glcmtexown_range_", x)) return(paste0("GT-r (own): ", tx[[sub("^glcmtexown_range_", "", x)]]))
    if (grepl("^glcmtex_range_", x)) return(paste0("GT-r: ", tx[[sub("^glcmtex_range_", "", x)]]))
    if (grepl("^glcmtex_prob_", x)) return(paste0("GT-p: ", tx[[sub("^glcmtex_prob_", "", x)]]))
    if (grepl("^glcmpkg_", x)) return(paste0("glcm: ", tx[[sub("^glcmpkg_", "", x)]]))
    if (x == "rasterdiv_shannon") return("rd: Shannon entropy")
    if (x == "rasterdiv_rao") return("rd: Rao's Q")
    x
  }, "", USE.NAMES = FALSE)
}

## Units of work are not started after the time given in the environment
## variable UNIT_DEADLINE (seconds since the epoch), so that a run can be split
## into calls of limited duration; finished units are kept.
deadline_reached <- function(expected_seconds) {
  d <- suppressWarnings(as.numeric(Sys.getenv("UNIT_DEADLINE", "")))
  is.finite(d) && as.numeric(Sys.time()) + expected_seconds > d
}

## versions of R and of the packages used in the analyses, as given in their
## DESCRIPTION files
software_versions <- function() {
  pk <- c("surfscape", "terra", "geodiv", "GLCMTextures", "glcm", "rasterdiv", "gstat", "sf",
          "Rcpp", "here", "digest")
  data.frame(software = c("R", pk),
             version = c(paste(R.version$major, R.version$minor, sep = "."),
                         vapply(pk, function(p) utils::packageDescription(p)$Version, "")))
}
