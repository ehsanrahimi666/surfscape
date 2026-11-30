## Decomposition of differences between places. (1) Between landscapes: for
## every pair of the 26 landscapes in 2013, the difference in each
## landscape-level metric is split into the part due to the different values
## (composition) and the part due to their different arrangement
## (configuration). (2) Between windows: the same for 2000 random pairs of the
## 15-cell benchmark windows taken from different landscapes. Grey levels and
## bins are set on the joint values of the two members of a pair. Built-in
## metrics, GLCMTextures textures and the terra autocorrelation indices; the
## geodiv implementations are omitted because of their computing time.
## Run as: Rscript R/13_decompose_space.R [landscapes|windows]

source(here::here("R", "common.R"))
source(here("R", "external_metrics.R"))

parts <- commandArgs(trailingOnly = TRUE)
if (!length(parts)) parts <- c("landscapes", "windows")
lands <- landscapes()
glcm_joint <- function(a, b) {
  surf <- c(values(a)[, 1], values(b)[, 1])
  function(r) glcm_texture_metrics(as.matrix(r, wide = TRUE), surface = surf)
}
decomp_pair <- function(a, b) {
  d <- list(builtin = ss_decompose_landscape(a, b, metrics = ALL_BUILTIN, match = "dimensions"),
            glcmtex = ss_decompose_landscape(a, b, fun = glcm_joint(a, b), match = "dimensions"),
            terra = ss_decompose_landscape(a, b, fun = terra_metrics, match = "dimensions"))
  d$builtin$metric <- paste0("surfscape_", d$builtin$metric)
  do.call(rbind, d)
}

## ---- between landscapes ----------------------------------------------------
if ("landscapes" %in% parts) {
pairs <- t(combn(nrow(lands), 2))
z <- lapply(lands$landscape, ndvi_landscape, year = "2013")
ext_log_reset()
rows <- vector("list", nrow(pairs))
for (k in seq_len(nrow(pairs))) {
  i <- pairs[k, 1]; j <- pairs[k, 2]
  rows[[k]] <- cbind(a = lands$landscape[i], b = lands$landscape[j],
                     dominant_a = lands$dominant[i], dominant_b = lands$dominant[j],
                     decomp_pair(z[[i]], z[[j]]))
  if (k %% 25 == 0) message(k, " landscape pairs done")
}
write.csv(do.call(rbind, rows), here("output", "tables", "decomposition_space_landscapes.csv"),
          row.names = FALSE)
write.csv(ext_log(), here("logs", "decomposition_space_landscapes_external_log.csv"),
          row.names = FALSE)
}

## ---- between windows -------------------------------------------------------
if ("windows" %in% parts) {
ws <- window_samples()
ws <- ws[ws$set == "bench15", ]
set.seed(990001L)
cand <- t(combn(nrow(ws), 2))
cand <- cand[ws$landscape[cand[, 1]] != ws$landscape[cand[, 2]], ]
wp <- cand[sort(sample.int(nrow(cand), 2000L)), ]
win_rast <- function(r) {
  zz <- ndvi_landscape(ws$landscape[r], "2013")
  rc <- rowColFromCell(zz, ws$cell_in_landscape[r])
  zz[(rc[1] - 7L):(rc[1] + 7L), (rc[2] - 7L):(rc[2] + 7L), drop = FALSE]
}
wr <- lapply(seq_len(nrow(ws)), win_rast)
ext_log_reset()
rows <- vector("list", nrow(wp))
for (k in seq_len(nrow(wp))) {
  i <- wp[k, 1]; j <- wp[k, 2]
  rows[[k]] <- cbind(a = i, b = j, stratum_a = ws$stratum[i], stratum_b = ws$stratum[j],
                     decomp_pair(wr[[i]], wr[[j]]))
  if (k %% 250 == 0) message(k, " window pairs done")
}
write.csv(do.call(rbind, rows), here("output", "tables", "decomposition_space_windows.csv"),
          row.names = FALSE)
write.csv(ext_log(), here("logs", "decomposition_space_windows_external_log.csv"),
          row.names = FALSE)
}
