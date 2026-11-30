## Landscapes and analysis windows.
##
## Landscapes: non-overlapping blocks of 200 x 200 cells (6 x 6 km) on a
## lattice over the NDVI grid, keeping the blocks whose cells are all valid
## in both years. The lattice offset is the one, among offsets in steps of
## 10 cells, that gives the largest number of complete blocks.
##
## Windows: within each landscape, a lattice of non-overlapping square windows
## of w cells; only every second window in each direction is kept, so that
## two kept windows are separated by at least w cells. Each window is
## assigned to the land-cover class covering at least half of it (WorldCover
## 2021), or to "mixed". Windows are sampled at random within strata, with
## the number per landscape and stratum limited so that the sample is spread
## over the landscapes.

library(terra)
library(here)

L <- 200L
sizes <- c(5L, 9L, 15L, 31L, 61L)
z13 <- rast(here("data", "derived", "ndvi_2013.tif"))
z23 <- rast(here("data", "derived", "ndvi_2023.tif"))
lcf <- rast(here("data", "derived", "landcover_fractions.tif"))
valid <- as.matrix(!is.na(z13) & !is.na(z23), wide = TRUE)
valid[is.na(valid)] <- FALSE
nr <- nrow(valid); nc <- ncol(valid)

complete_blocks <- function(r0, c0) {
  out <- NULL
  for (r in seq(r0, nr - L, by = L)) for (cc in seq(c0, nc - L, by = L)) {
    if (all(valid[(r + 1L):(r + L), (cc + 1L):(cc + L)])) out <- rbind(out, c(r, cc))
  }
  out
}
grid <- expand.grid(r0 = seq(0L, L - 1L, by = 10L), c0 = seq(0L, L - 1L, by = 10L))
grid$n <- vapply(seq_len(nrow(grid)), function(i) {
  b <- complete_blocks(grid$r0[i], grid$c0[i]); if (is.null(b)) 0L else nrow(b)
}, integer(1))
best <- grid[order(-grid$n, grid$r0, grid$c0), ][1, ]
blk <- complete_blocks(best$r0, best$c0)
blocks <- data.frame(landscape = sprintf("L%02d", seq_len(nrow(blk))),
                     top = blk[, 1] + 1L, left = blk[, 2] + 1L)
blocks$xmin <- xFromCol(z13, blocks$left) - res(z13)[1] / 2
blocks$xmax <- blocks$xmin + L * res(z13)[1]
blocks$ymax <- yFromRow(z13, blocks$top) + res(z13)[2] / 2
blocks$ymin <- blocks$ymax - L * res(z13)[2]
lcm <- as.matrix(lcf)
cls <- names(lcf)
frac_block <- t(vapply(seq_len(nrow(blocks)), function(i) {
  cells <- cellFromRowColCombine(z13, blocks$top[i]:(blocks$top[i] + L - 1L),
                                 blocks$left[i]:(blocks$left[i] + L - 1L))
  colMeans(lcm[cells, , drop = FALSE], na.rm = TRUE)
}, numeric(length(cls))))
colnames(frac_block) <- paste0("frac_", cls)
blocks <- cbind(blocks, frac_block)
blocks$dominant <- cls[apply(frac_block, 1, which.max)]
write.csv(blocks, here("output", "tables", "landscapes.csv"), row.names = FALSE)
write.csv(data.frame(block_size = L, lattice_row_offset = best$r0,
                     lattice_col_offset = best$c0, n_blocks = nrow(blocks),
                     offsets_tested = nrow(grid)),
          here("output", "tables", "landscapes_rule.csv"), row.names = FALSE)

for (i in seq_len(nrow(blocks))) {
  rr <- blocks$top[i]:(blocks$top[i] + L - 1L)
  cc <- blocks$left[i]:(blocks$left[i] + L - 1L)
  e <- ext(blocks$xmin[i], blocks$xmax[i], blocks$ymin[i], blocks$ymax[i])
  for (yr in c("2013", "2023")) {
    z <- if (yr == "2013") z13 else z23
    b <- crop(z, e)
    stopifnot(nrow(b) == L, ncol(b) == L, !anyNA(values(b)))
    writeRaster(b, here("data", "derived", "landscapes",
                        sprintf("%s_ndvi%s.tif", blocks$landscape[i], yr)),
                overwrite = TRUE, datatype = "FLT8S")
  }
}

stratum_of <- function(f) {
  k <- which.max(f)
  if (length(k) && f[k] >= 0.5 && cls[k] %in% c("cropland", "built-up", "bare")) cls[k] else "mixed"
}
win <- list()
for (w in sizes) {
  nt <- L %/% w
  keep <- seq(0L, nt - 1L, by = 2L)
  for (i in seq_len(nrow(blocks))) {
    for (a in keep) for (b in keep) {
      top <- blocks$top[i] + a * w; left <- blocks$left[i] + b * w
      cells <- cellFromRowColCombine(z13, top:(top + w - 1L), left:(left + w - 1L))
      f <- colMeans(lcm[cells, , drop = FALSE], na.rm = TRUE)
      h <- (w - 1L) %/% 2L
      win[[length(win) + 1L]] <- data.frame(
        w = w, landscape = blocks$landscape[i],
        row_in_landscape = a * w + h + 1L, col_in_landscape = b * w + h + 1L,
        cell_in_landscape = (a * w + h) * L + b * w + h + 1L,
        x = xFromCol(z13, left + h), y = yFromRow(z13, top + h),
        stratum = stratum_of(f), share_major = max(f),
        t(setNames(f, paste0("frac_", cls))))
    }
  }
}
win <- do.call(rbind, win)
write.csv(win, here("output", "tables", "window_lattice.csv"), row.names = FALSE)

## stratified samples, spread over landscapes: within each stratum, windows
## are drawn in random order of landscapes, one per landscape per round
draw <- function(d, n, seed) {
  set.seed(seed)
  d <- d[sample.int(nrow(d)), ]
  d$round <- ave(seq_len(nrow(d)), d$landscape, FUN = seq_along)
  d <- d[order(d$round, sample.int(nrow(d))), ]
  head(d, n)
}
plan <- data.frame(set = c("bench15", rep("extent", length(sizes)), "grain60", "grain120"),
                   w = c(15L, sizes, 15L, 15L), n_per_stratum = c(40L, rep(25L, length(sizes)), 0L, 0L))
samp <- list()
strata <- c("cropland", "built-up", "bare", "mixed")
for (k in which(plan$n_per_stratum > 0)) {
  for (s in seq_along(strata)) {
    d <- win[win$w == plan$w[k] & win$stratum == strata[s], ]
    if (!nrow(d)) next
    x <- draw(d, plan$n_per_stratum[k], 800000L + 1000L * k + s)
    x$set <- plan$set[k]
    samp[[length(samp) + 1L]] <- x
  }
}
samp <- do.call(rbind, samp)
samp$round <- NULL
write.csv(samp, here("output", "tables", "window_samples.csv"), row.names = FALSE)
print(best)
print(table(blocks$dominant))
print(with(win, table(w, stratum)))
print(with(samp, table(set, w, stratum)))
