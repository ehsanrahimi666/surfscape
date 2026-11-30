## Figures, drawn from the saved outputs. Every figure is 6.5 inches wide at
## 300 dpi with an 8-point base font, so that text keeps its size in print.
## Run as: Rscript R/22_figures.R [fig1 fig2 ...] (all figures by default).

source(here::here("R", "common.R"))

fig_dir <- here("output", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
div <- hcl.colors(101, "Blue-Red 3")
ndvi_col <- hcl.colors(100, "YlGn", rev = TRUE)
cat_col <- c(compositional = "#1b9e77", configurational = "#d95f02", mixed = "#7570b3",
             unresponsive = "grey60")
lc_col <- c(tree = "#1a7a3a", shrubland = "#b5a642", grassland = "#e6e08c", cropland = "#f2a541",
            `built-up` = "#c0392b", bare = "#d9d4c7", water = "#2e86c1", wetland = "#76d7c4")
fig_open <- function(name, h) png(file.path(fig_dir, name), width = 6.5, height = h, units = "in",
                                  res = 300, pointsize = 8)
options(scipen = 10)
args <- commandArgs(trailingOnly = TRUE)
which_figs <- if (length(args)) args else paste0("fig", 1:8)

short <- function(m) {
  m <- sub("^surfscape_", "ss: ", m)
  m <- sub("^geodiv_", "gd: ", m)
  m <- sub("^terra_", "terra: ", m)
  m <- sub("^glcmtexown_prob_", "GT-p (own): ", m)
  m <- sub("^glcmtex_range_", "GT-r: ", m)
  m <- sub("^glcmtex_prob_", "GT-p: ", m)
  m <- sub("^glcmpkg_", "glcm: ", m)
  sub("^rasterdiv_", "rd: ", m)
}

## ---- Figure 1: the tests ------------------------------------------------------
if ("fig1" %in% which_figs) {
  sim <- sim_table()
  s <- sim[sim$range == 10 & sim$rep == 1, ]
  z <- rast(here(s$file_landscape))
  a <- rast(here(s$file_arrangement))
  pan <- list("(a) original" = z,
              "(b) shift" = ss_perturb(z, "shift", 0.5),
              "(c) stretch" = ss_perturb(z, "scale", 1.5),
              "(d) reshape" = ss_perturb(z, "reshape", 2),
              "(e) landscape-wide\nrearrangement" = ss_perturb(z, "rearrange", arrangement = a))
  rng <- range(vapply(pan, function(r) range(values(r)[, 1]), numeric(2)))
  m <- as.matrix(z, wide = TRUE)
  win <- m[94:108, 94:108]
  set.seed(2)
  pw <- matrix(sample(as.vector(win)), 15)
  part <- as.vector(win)
  sel <- sample.int(225, 45)
  part[sel] <- part[sel][sample.int(45)]
  pw20 <- matrix(part, 15)
  wr <- range(win)
  fig_open("Fig1_tests.png", 3.3)
  layout(matrix(c(1:5, 6, 7, 8, 9, 9), 2, byrow = TRUE), heights = c(1, 0.95))
  par(mar = c(0.3, 0.3, 2.3, 0.3))
  for (nm in names(pan)) {
    image(t(as.matrix(pan[[nm]], wide = TRUE))[, 201:1], col = hcl.colors(100, "viridis"),
          zlim = rng, axes = FALSE, asp = 1, main = nm, cex.main = 1, font.main = 1)
    if (nm == "(a) original") rect(93.5 / 201, 1 - 108.5 / 201, 108.5 / 201, 1 - 93.5 / 201,
                                   border = "white", lwd = 1.5)
  }
  for (k in 1:3) {
    mm <- list(win, pw20, pw)[[k]]
    image(t(mm)[, 15:1], col = hcl.colors(100, "viridis"), zlim = wr, axes = FALSE, asp = 1,
          main = c("(f) 15 × 15 window", "(g) 20% of cells\npermuted",
                   "(h) all cells\npermuted")[k], cex.main = 1, font.main = 1)
  }
  par(mar = c(3, 3.2, 2.3, 0.8), mgp = c(1.7, 0.45, 0), tcl = -0.2)
  dens <- lapply(pan[1:4], function(r) density(values(r)[, 1]))
  plot(NA, xlim = range(vapply(dens, function(d) range(d$x), numeric(2))),
       ylim = c(0, max(vapply(dens, function(d) max(d$y), numeric(1)))),
       xlab = "value", ylab = "density", main = "(i) value distributions", cex.main = 1,
       font.main = 1)
  lc <- c("black", "#e7298a", "#1b9e77", "#d95f02")
  for (i in seq_along(dens)) lines(dens[[i]], col = lc[i], lwd = 1.4)
  legend("topright", c("original (also permuted, rearranged)", "shift", "stretch", "reshape"),
         col = lc, lwd = 1.4, bty = "n", cex = 0.9)
  invisible(dev.off())
}

## ---- Figure 2: study area, landscapes and land cover --------------------------
if ("fig2" %in% which_figs) {
  r13 <- rast(here("data", "derived", "ndvi_2013.tif"))
  r23 <- rast(here("data", "derived", "ndvi_2023.tif"))
  lcm <- rast(here("data", "derived", "landcover_majority.tif"))
  lands <- landscapes()
  boxes <- vect(lapply(seq_len(nrow(lands)), function(i)
    as.polygons(ext(lands$xmin[i], lands$xmax[i], lands$ymin[i], lands$ymax[i]))))
  crs(boxes) <- crs(r13)
  border <- project(vect(here("data", "raw", "border", "Border.shp")), crs(r13))
  km <- function(r) {
    e <- ext(r)
    at_x <- pretty(c(e$xmin, e$xmax) / 1000)
    at_y <- pretty(c(e$ymin, e$ymax) / 1000)
    axis(1, at = at_x * 1000, labels = at_x, cex.axis = 0.9, mgp = c(1, 0.25, 0), tcl = -0.15)
    axis(2, at = at_y * 1000, labels = at_y, cex.axis = 0.9, mgp = c(1, 0.3, 0), tcl = -0.15,
         las = 1)
  }
  d <- r23 - r13
  rng <- c(0, 0.7)
  dl <- 0.3
  fig_open("Fig2_study_area.png", 4.9)
  par(mfrow = c(2, 2), mar = c(1.6, 2.6, 1.6, 0.4), oma = c(0.8, 0.6, 0, 0))
  plot(clamp(r13, rng[1], rng[2]), range = rng, col = ndvi_col, axes = FALSE, mar = c(1.6, 2.6, 1.6, 4.2),
       main = "(a) NDVI, 30 July 2013", cex.main = 1, font.main = 1, plg = list(cex = 0.9))
  lines(border, lwd = 0.6, col = "grey30"); km(r13)
  plot(clamp(r23, rng[1], rng[2]), range = rng, col = ndvi_col, axes = FALSE, mar = c(1.6, 2.6, 1.6, 4.2),
       main = "(b) NDVI, 11 August 2023", cex.main = 1, font.main = 1, plg = list(cex = 0.9))
  lines(border, lwd = 0.6, col = "grey30"); km(r23)
  plot(clamp(d, -dl, dl), range = c(-dl, dl), col = div, axes = FALSE, mar = c(1.6, 2.6, 1.6, 4.2),
       main = "(c) 2023 minus 2013", cex.main = 1, font.main = 1, plg = list(cex = 0.9))
  lines(border, lwd = 0.6, col = "grey30"); km(d)
  cls <- names(rast(here("data", "derived", "landcover_fractions.tif")))
  lcm <- rast(here("data", "derived", "landcover_majority.tif"))
  levels(lcm) <- NULL
  ids <- sort(unique(values(lcm, mat = FALSE)))
  plot(lcm, type = "classes", levels = cls[ids], col = unname(lc_col[cls[ids]]), axes = FALSE,
       mar = c(1.6, 2.6, 1.6, 4.2), main = "(d) land cover (WorldCover 2021) and landscapes",
       cex.main = 1, font.main = 1, plg = list(cex = 0.85))
  lines(boxes, lwd = 0.9)
  text(crds(centroids(boxes)), lands$landscape, cex = 0.7)
  km(lcm)
  mtext("Easting (km), WGS 84 / UTM zone 39N", side = 1, outer = TRUE, line = -0.2, cex = 0.9)
  mtext("Northing (km)", side = 2, outer = TRUE, line = -0.4, cex = 0.9)
  invisible(dev.off())
}

## ---- Figure 3: responses and classes of all implementations ------------------
## Two columns of families; in each, the standardised responses to the NDVI
## tests and the classes expected from the definitions and observed in each
## pool of windows. Drawn at its printed size, 7-point text.
if ("fig3" %in% which_figs) {
  cat_tab <- read.csv(here("output", "tables", "metric_catalogue.csv"))
  resp <- read.csv(here("output", "tables", "benchmark_main_responses.csv"))
  summ <- read.csv(here("output", "tables", "benchmark_main_summary.csv"))
  resp <- resp[resp$stratum == "all" & resp$protocol == "fixed" & resp$pool == "ndvi", ]
  summ <- summ[summ$stratum == "all", ]
  fam <- factor(vapply(cat_tab$implementation, family_of, ""), FAMILIES)
  halves <- list(FAMILIES[1:5], FAMILIES[6:9])
  tests <- c("permute", "shift", "scale", "reshape", "target", "rearrange")
  tlab <- c(permute = "permutation", shift = "shift", scale = "stretch", reshape = "reshape",
            target = "observed", rearrange = "rearrangement")
  ccol <- list(c("expected", NA, "fixed"), c("r03", "range 3", "fixed"),
               c("r10", "range 10", "fixed"), c("r30", "range 30", "fixed"),
               c("ndvi", "NDVI", "fixed"), c("expected", NA, "own"), c("ndvi", "NDVI", "own"))
  clab <- c("expected", "range 3", "range 10", "range 30", "NDVI", "expected", "NDVI")
  cls_of <- function(m, pool, protocol) {
    if (pool == "expected") {
      i <- match(m, cat_tab$implementation)
      if (protocol == "own" && !cat_tab$binned[i]) return(NA_character_)
      return(if (protocol == "fixed") cat_tab$expected_fixed[i] else cat_tab$expected_own[i])
    }
    if (protocol == "own" && !cat_tab$binned[match(m, cat_tab$implementation)]) return(NA_character_)
    x <- summ$category[summ$metric == m & summ$pool == pool & summ$protocol == protocol]
    if (length(x)) x[1] else NA_character_
  }
  brks <- seq(-3, 1, length.out = 101)
  pal <- colorRampPalette(c("#DCE9F5", "#9ECAE1", "#4292C6", "#08519C", "#08214A"))(100)
  W <- 6.5; H <- 8.7
  lab_ws <- c(1.12, 1.27); cw <- 0.16; gap <- 0.1; kw <- 0.125; hdr <- 0.95; leg <- 0.78; top <- 0.08
  half_x <- c(0.02, 0.02 + lab_ws[1] + 6 * cw + gap + 7 * kw + 0.02 + 0.08)
  fig_open("Fig3_benchmark.png", H)
  par(fig = c(0, 1, 0, 1), mai = c(0, 0, 0, 0), xpd = NA)
  plot.new()
  plot.window(c(0, W), c(0, H), xaxs = "i", yaxs = "i")
  nrow_half <- max(vapply(halves, function(f) sum(fam %in% f) + length(f), numeric(1)))
  rh <- (H - hdr - leg - top) / nrow_half
  y_top <- H - top - hdr
  for (hi in seq_along(halves)) {
    x0 <- half_x[hi]
    xh <- x0 + lab_ws[hi]
    xk <- xh + length(tests) * cw + gap
    ## column headers
    for (j in seq_along(tests)) text(xh + (j - 0.5) * cw, y_top + 0.05, tlab[[tests[j]]], srt = 90,
                                     adj = c(0, 0.5), cex = 1)
    for (j in seq_along(ccol)) text(xk + (j - 0.5) * kw, y_top + 0.05, clab[j], srt = 90,
                                    adj = c(0, 0.5), cex = 1)
    segments(xh, y_top + 0.86, xh + length(tests) * cw, y_top + 0.86, lwd = 0.6)
    text(xh + length(tests) * cw / 2, y_top + 0.9, "response, NDVI", adj = c(0.5, 0), cex = 1)
    segments(xk, y_top + 0.86, xk + 5 * kw, y_top + 0.86, lwd = 0.6)
    text(xk + 2.5 * kw, y_top + 0.9, "class, fixed", adj = c(0.5, 0), cex = 1)
    segments(xk + 5 * kw + 0.02, y_top + 0.86, xk + 7 * kw, y_top + 0.86, lwd = 0.6)
    text(xk + 6 * kw, y_top + 0.9, "own", adj = c(0.5, 0), cex = 1)
    y <- y_top
    for (f in halves[[hi]]) {
      y <- y - rh
      text(x0, y + rh / 2, f, adj = c(0, 0.5), font = 2, cex = 1)
      for (m in cat_tab$implementation[fam == f]) {
        y <- y - rh
        text(xh - 0.04, y + rh / 2, impl_label(m), adj = c(1, 0.5), cex = 1)
        for (j in seq_along(tests)) {
          r <- resp[resp$metric == m & resp$test == tests[j], ]
          col <- if (!nrow(r) || is.na(r$invariant[1]) || r$invariant[1] || is.na(r$response[1]))
            "white" else pal[findInterval(min(max(log10(r$response[1]), -3), 0.999), brks,
                                          all.inside = TRUE)]
          rect(xh + (j - 1) * cw, y, xh + j * cw, y + rh, col = col, border = "grey80", lwd = 0.4)
        }
        e_fixed <- cls_of(m, "expected", "fixed")
        e_own <- cls_of(m, "expected", "own")
        for (j in seq_along(ccol)) {
          k <- cls_of(m, ccol[[j]][1], ccol[[j]][3])
          xx <- xk + (j - 1) * kw + if (j >= 6) 0.02 else 0
          if (is.na(k)) next
          rect(xx, y, xx + kw, y + rh, col = cat_col[k], border = "white", lwd = 0.5)
          e <- if (ccol[[j]][3] == "fixed") e_fixed else e_own
          if (ccol[[j]][1] != "expected" && !is.na(e) && k != e)
            points(xx + kw / 2, y + rh / 2, pch = 19, cex = 0.55)
        }
      }
    }
  }
  ## legend
  yl <- leg - 0.36
  xs <- seq(0.35, 2.35, length.out = 101)
  rect(xs[-101], yl - 0.12, xs[-1], yl + 0.02, col = pal, border = NA)
  at <- c(-3, -2, -1, 0, 1)
  segments(0.35 + (at + 3) / 4 * 2, yl - 0.12, 0.35 + (at + 3) / 4 * 2, yl - 0.16, lwd = 0.6)
  text(0.35 + (at + 3) / 4 * 2, yl - 0.2, c("≤ 0.001", "0.01", "0.1", "1", "≥ 10"),
       adj = c(0.5, 1), cex = 1)
  text(1.35, yl + 0.08, "standardised response (SD among windows)", adj = c(0.5, 0), cex = 1)
  rect(2.6, yl - 0.12, 2.75, yl + 0.02, col = "white", border = "grey60", lwd = 0.5)
  text(2.8, yl - 0.05, "invariant", adj = c(0, 0.5), cex = 1)
  kx <- c(3.45, 4.55, 5.75)
  for (i in 1:3) {
    k <- names(cat_col)[i]
    rect(kx[i], yl - 0.12, kx[i] + 0.15, yl + 0.02, col = cat_col[k], border = NA)
    text(kx[i] + 0.2, yl - 0.05, k, adj = c(0, 0.5), cex = 1)
  }
  points(3.62, yl - 0.32, pch = 19, cex = 0.55)
  text(3.75, yl - 0.32, "observed class differs from the expected class", adj = c(0, 0.5), cex = 1)
  invisible(dev.off())
}

## ---- Figure 4: responses at graded strengths ---------------------------------
## (a-d) standardised response against test magnitude for four implementations
## (NDVI windows); (e) ratio of the response to composition to the response to
## permutation at magnitudes of 0.3 and 0.4 SD for every implementation that responds
## to arrangement; (f) Spearman correlation between the ranking of the
## implementations by this ratio at each combination of strengths and the
## reference ranking.
if ("fig4" %in% which_figs) {
  sr <- read.csv(here("output", "tables", "strength_responses.csv"))
  ra <- read.csv(here("output", "tables", "strength_ratios.csv"))
  rs <- read.csv(here("output", "tables", "strength_rank_stability.csv"))
  tcol <- c(permute = "black", shift = "#e7298a", scale = "#1b9e77", reshape = "#d95f02",
            observed = "#7570b3")
  tlab <- c(permute = "permutation", shift = "shift", scale = "stretch", reshape = "reshape",
            observed = "observed change")
  ex <- c("surfscape_sr1", "surfscape_gcon", "glcmtex_prob_correlation", "glcmtex_range_mean")
  fig_open("Fig4_strength.png", 7.6)
  layout(matrix(c(1, 2, 3, 4, 5, 5, 6, 6, 5, 5, 7, 7, 8, 8, 8, 8), 4, byrow = TRUE),
         heights = c(1.75, 2.75, 2.65, 0.45))
  for (i in seq_along(ex)) {
    par(mai = c(0.42, if (i == 1) 0.5 else 0.3, 0.32, 0.05), mgp = c(1.4, 0.35, 0), tcl = -0.15)
    x <- sr[sr$pool == "ndvi" & sr$metric == ex[i] & !sr$invariant & is.finite(sr$response) &
              sr$response > 0, ]
    plot(NA, xlim = c(0.02, 2), ylim = range(c(0.005, x$response, 20)), log = "xy", axes = FALSE,
         xlab = "magnitude (SD)", ylab = if (i == 1) "response (SD)" else "")
    axis(1, at = c(0.03, 0.1, 0.3, 1), labels = c("0.03", "0.1", "0.3", "1"), cex.axis = 0.9)
    axis(2, at = 10^(-2:1), labels = c("0.01", "0.1", "1", "10"), las = 1, cex.axis = 0.9)
    abline(v = c(0.3, 0.4), col = "grey70", lty = 3)
    for (tt in names(tcol)) {
      y <- x[x$test == tt, ]
      if (!nrow(y)) next
      y <- y[order(y$magnitude), ]
      lines(y$magnitude, y$response, col = tcol[[tt]], lwd = 1.2)
      points(y$magnitude, y$response, col = tcol[[tt]], pch = 16, cex = 0.55)
    }
    title(main = paste0("(", letters[i], ") ", impl_label(ex[i])), cex.main = 0.95, font.main = 1,
          adj = 0, line = 0.4)
    box(lwd = 0.6)
  }
  ## (e) ratios at 0.3 SD (filled) and 0.4 SD (open)
  r2 <- ra[abs(ra$magnitude - 0.3) < 1e-9 & is.finite(ra$ratio) & ra$ratio > 0, ]
  r5 <- ra[abs(ra$magnitude - 0.4) < 1e-9 & is.finite(ra$ratio) & ra$ratio > 0, ]
  mets <- unique(r2$metric[r2$pool == "ndvi"])
  mets <- mets[order(r2$ratio[r2$pool == "ndvi"][match(mets, r2$metric[r2$pool == "ndvi"])])]
  nm <- length(mets)
  par(mai = c(0.42, 1.5, 0.32, 0.1), mgp = c(1.4, 0.35, 0), tcl = -0.15)
  xr <- range(r2$ratio, r5$ratio, 0.001, 100)
  plot(NA, xlim = xr, ylim = c(0.5, nm + 0.5), log = "x", axes = FALSE, yaxs = "i",
       xlab = "response to composition / response to permutation", ylab = "")
  rect(xr[1] / 10, 0, 0.1, nm + 1, col = "#fdebdd", border = NA)
  rect(10, 0, xr[2] * 10, nm + 1, col = "#e3f1ea", border = NA)
  abline(v = 1, col = "grey60", lty = 3)
  abline(h = seq(1.5, nm - 0.5), col = "grey92", lwd = 0.5)
  at <- 10^(seq(floor(log10(xr[1])), ceiling(log10(xr[2]))))
  axis(1, at = at, labels = format(at, scientific = FALSE, drop0trailing = TRUE), cex.axis = 0.9)
  axis(2, at = nm:1, labels = impl_label(mets), las = 1, tick = FALSE, cex.axis = 0.85, line = -0.2)
  pcol <- c(ndvi = "#08519c", sim = "grey45")
  for (k in c("sim", "ndvi")) {
    y0 <- nm:1 + if (k == "ndvi") 0.14 else -0.14
    v <- r2$ratio[r2$pool == k][match(mets, r2$metric[r2$pool == k])]
    v5 <- r5$ratio[r5$pool == k][match(mets, r5$metric[r5$pool == k])]
    ok <- is.finite(v) & is.finite(v5)
    segments(v[ok], y0[ok], v5[ok], y0[ok], col = pcol[[k]], lwd = 0.7)
    points(v5, y0, pch = 1, cex = 0.65, col = pcol[[k]])
    points(v, y0, pch = 16, cex = 0.7, col = pcol[[k]])
  }
  text(xr[1] * 1.1, nm + 0.2, "configuration\ndominant", adj = c(0, 1), cex = 0.8, col = "#a6542b")
  text(xr[2] / 1.1, 1.2, "composition\ndominant", adj = c(1, 0), cex = 0.8, col = "#2b7a4b")
  title(main = "(e) Ratio at matched magnitudes", cex.main = 0.95, font.main = 1, adj = 0, line = 0.4)
  box(lwd = 0.6)
  ## (f) rank stability
  for (k in c("ndvi", "sim")) {
    x <- rs[rs$pool == k, ]
    if (!nrow(x)) {
      warning("no rank-stability results for pool ", k)
      plot.new()
      next
    }
    pl <- sort(unique(x$perm_level)); cl <- sort(unique(x$composition_level))
    M <- matrix(NA_real_, length(pl), length(cl))
    for (a in seq_along(pl)) for (b in seq_along(cl))
      M[a, b] <- x$spearman[x$perm_level == pl[a] & x$composition_level == cl[b]]
    par(mai = c(0.55, 0.62, 0.32, 0.25), mgp = c(1.6, 0.35, 0), tcl = -0.15)
    image(seq_along(pl), seq_along(cl), M, zlim = c(0.5, 1), col = hcl.colors(50, "Blues 3", rev = TRUE),
          axes = FALSE, xlab = "permuted cells (%)", ylab = "composition level")
    axis(1, at = seq_along(pl), labels = c(5, 10, 20, 50, 100)[seq_along(pl)], cex.axis = 0.9)
    axis(2, at = seq_along(cl), labels = seq_along(cl), las = 1, cex.axis = 0.9)
    text(rep(seq_along(pl), length(cl)), rep(seq_along(cl), each = length(pl)),
         formatC(M, format = "f", digits = 2), cex = 0.75,
         col = ifelse(M > 0.85, "white", "black"))
    title(main = paste0("(", c(ndvi = "f", sim = "g")[[k]], ") Rank stability, ",
                        c(ndvi = "NDVI", sim = "simulated")[[k]]),
          cex.main = 0.95, font.main = 1, adj = 0, line = 0.4)
    box(lwd = 0.6)
  }
  ## legend
  par(mai = c(0, 0, 0, 0))
  plot.new()
  legend(0, 0.9, legend = tlab, col = tcol, lwd = 1.2, pch = 16, pt.cex = 0.6, bty = "n",
         horiz = TRUE, title = "(a–d) test", title.adj = 0, cex = 0.9)
  legend(0.62, 0.9, legend = c("NDVI", "simulated, range 10", "0.3 SD", "0.4 SD"),
         pch = c(15, 15, 16, 1), col = c("#08519c", "grey45", "black", "black"), bty = "n",
         horiz = TRUE, title = "(e) windows and magnitude", title.adj = 0, cex = 0.9)
  invisible(dev.off())
}

## ---- Figure 6: composition and configuration in observed differences ---------
## Share of configuration in the 2013-2023 change of each landscape (a), in the
## differences between pairs of landscapes in 2013 (b) and between pairs of
## 15-cell windows from different landscapes (c); components of the 2013-2023
## change in 15-cell windows by land-cover stratum (d).
if ("fig6" %in% which_figs) {
  share <- function(comp, conf) ifelse(abs(comp) + abs(conf) > 0,
                                       abs(conf) / (abs(comp) + abs(conf)), NA_real_)
  lc3 <- c(bare = "#a89060", cropland = "#e08a1e", `built-up` = "#c0392b")
  pc2 <- c(same = "grey35", different = "#2c7fb8")
  ma <- c("surfscape_sr1", "terra_moran", "terra_geary", "surfscape_gcor",
          "glcmtex_prob_correlation", "surfscape_gcon", "glcmtex_prob_contrast",
          "surfscape_sdq", "surfscape_slac", "geodiv_scl20", "geodiv_srw")
  dt <- read.csv(here("output", "tables", "decomposition_time_landscape.csv"))
  dt$share <- share(dt$composition, dt$configuration)
  dp <- read.csv(here("output", "tables", "decomposition_space_landscapes.csv"))
  dp$share <- share(dp$composition, dp$configuration)
  dp$type <- ifelse(dp$dominant_a == dp$dominant_b, "same", "different")
  dwp <- read.csv(here("output", "tables", "decomposition_space_windows.csv"))
  dwp$share <- share(dwp$composition, dwp$configuration)
  dwp$type <- ifelse(dwp$stratum_a == dwp$stratum_b, "same", "different")
  dw <- read.csv(here("output", "tables", "decomposition_time_w15.csv"))
  fig_open("Fig6_decomposition.png", 7.4)
  layout(matrix(c(1, 2, 3, 4, 4, 4, 5, 5, 5), 3, byrow = TRUE), widths = c(3.1, 1.68, 1.72),
         heights = c(4.35, 2.45, 0.5))
  nm <- length(ma)
  strip_panel <- function(d, title, by, cols, left) {
    par(mai = c(0.42, left, 0.3, 0.05), mgp = c(1.5, 0.35, 0), tcl = -0.15)
    plot(NA, xlim = c(0, 1), ylim = c(0.5, nm + 0.5), axes = FALSE, yaxs = "i",
         xlab = "share of configuration", ylab = "")
    abline(h = seq(1.5, nm - 0.5), col = "grey85", lwd = 0.6)
    abline(v = 0.5, col = "grey70", lty = 3, lwd = 0.8)
    axis(1, at = c(0, 0.5, 1), labels = c("0", "0.5", "1"), cex.axis = 0.95)
    if (left > 0.5) axis(2, at = nm:1, labels = impl_label(ma), las = 1, tick = FALSE,
                         cex.axis = 0.95, line = -0.1)
    title(main = title, cex.main = 1, font.main = 1, adj = 0, line = 0.5)
    off <- seq(-0.24, 0.24, length.out = length(cols))
    for (i in seq_along(ma)) {
      x <- d[d$metric == ma[i], ]
      for (k in seq_along(cols)) {
        v <- x$share[x[[by]] == names(cols)[k]]
        v <- v[is.finite(v)]
        if (!length(v)) next
        y <- nm + 1 - i + off[k]
        if (length(v) <= 30) {
          set.seed(i * 10 + k)
          points(v, y + runif(length(v), -0.05, 0.05), pch = 16, cex = 0.55,
                 col = adjustcolor(cols[k], 0.6))
          segments(median(v), y - 0.1, median(v), y + 0.1, lwd = 2.2, col = cols[k])
        } else {
          q <- quantile(v, c(0.1, 0.25, 0.5, 0.75, 0.9))
          segments(q[1], y, q[5], y, col = cols[k], lwd = 0.8)
          rect(q[2], y - 0.09, q[4], y + 0.09, col = adjustcolor(cols[k], 0.3), border = cols[k],
               lwd = 0.6)
          segments(q[3], y - 0.11, q[3], y + 0.11, lwd = 2, col = cols[k])
        }
      }
    }
    box(lwd = 0.6)
  }
  strip_panel(dt, "(a) Change 2013–2023,\nlandscapes", "dominant", lc3, 1.5)
  strip_panel(dp, "(b) Between\nlandscapes, 2013", "type", pc2, 0.08)
  strip_panel(dwp, "(c) Between 15-cell\nwindows, 2013", "type", pc2, 0.08)
  ## (d) components of the change in 15-cell windows, by stratum
  mc <- c("sq", "sent", "sr1", "gcor", "gcon", "sdq", "slac")
  st <- c("bare", "cropland", "built-up", "mixed")
  ccol <- c(global = "#9ecae1", local = "#3182bd", config = "#d95f02")
  par(mai = c(0.42, 1.5, 0.42, 0.1), mgp = c(1.5, 0.35, 0), tcl = -0.15)
  gap <- 0.12
  plot(NA, xlim = c(0, 4 + 3 * gap), ylim = c(0.5, length(mc) + 0.5), axes = FALSE, yaxs = "i",
       xaxs = "i", xlab = "share of the mean absolute change, by land-cover stratum of the window",
       ylab = "")
  title(main = "(d) Change 2013–2023, 15-cell windows", cex.main = 1, font.main = 1, adj = 0,
        line = 1.5)
  axis(2, at = length(mc):1, labels = impl_label(paste0("surfscape_", mc)), las = 1, tick = FALSE,
       cex.axis = 0.95, line = -0.1)
  for (j in seq_along(st)) {
    x0 <- (j - 1) * (1 + gap)
    text(x0 + 0.5, length(mc) + 0.62, st[j], cex = 0.95, xpd = NA, adj = c(0.5, 0))
    axis(1, at = x0 + c(0, 0.5, 1), labels = c("0", "0.5", "1"), cex.axis = 0.9)
    for (i in seq_along(mc)) {
      x <- dw[dw$metric == mc[i] & dw$stratum == st[j], ]
      tot <- c(global = sum(x$n * x$mad_global), local = sum(x$n * x$mad_local),
               config = sum(x$n * x$mad_config))
      xl <- x0 + c(0, cumsum(tot / sum(tot)))
      y <- length(mc) + 1 - i
      rect(xl[-4], y - 0.33, xl[-1], y + 0.33, col = ccol, border = NA)
    }
  }
  ## legend
  par(mai = c(0, 0, 0, 0))
  plot.new()
  legend(0, 0.95, legend = names(lc3), pch = 16, col = lc3, bty = "n", horiz = TRUE,
         title = "(a) dominant land cover", title.adj = 0, cex = 0.95)
  legend(0.3, 0.95, legend = c("same land cover", "different land cover"), pch = 15, col = pc2,
         bty = "n", horiz = TRUE, title = "(b, c) pairs", title.adj = 0, cex = 0.95)
  legend(0.64, 0.95, legend = c("global comp.", "local comp.", "configuration"), fill = ccol,
         border = NA, bty = "n", horiz = TRUE, title = "(d) component", title.adj = 0, cex = 0.95)
  invisible(dev.off())
}

## ---- Figure 7: maps of the decomposed change ----------------------------------
## 2013-2023 change in lag-1 autocorrelation and GLCM contrast in 15-cell
## windows over the study area: total change, compositional part (global plus
## local) and configurational part. Colour scales are symmetric and clipped at
## the 1st and 99th percentiles of the three maps of each metric.
if ("fig7" %in% which_figs) {
  d <- rast(here("output", "rasters", "decomposition_w15_studyarea.tif"))
  border <- project(vect(here("data", "raw", "border", "Border.shp")), crs(d))
  fig_open("Fig7_decomposition_maps.png", 3.5)
  par(mfrow = c(2, 3), oma = c(0.2, 1.6, 0, 0))
  for (m in c("sr1", "gcon")) {
    tot <- d[[paste0(m, "_total")]]
    comp <- d[[paste0(m, "_global")]] + d[[paste0(m, "_local")]]
    conf <- d[[paste0(m, "_config")]]
    mx <- max(abs(quantile(c(values(tot, mat = FALSE), values(comp, mat = FALSE),
                             values(conf, mat = FALSE)), c(0.01, 0.99), na.rm = TRUE)))
    lab <- c(sr1 = "lag-1 autocorrelation", gcon = "GLCM contrast")[[m]]
    pan <- list(tot, comp, conf)
    ttl <- c("total change", "compositional part", "configurational part")
    for (k in 1:3) {
      plot(clamp(pan[[k]], -mx, mx, values = TRUE), range = c(-mx, mx) * 1.0001, col = div,
           axes = FALSE, mar = c(0.4, 0.2, 1.6, 3.6), plg = list(cex = 0.85),
           main = paste0("(", letters[(match(m, c("sr1", "gcon")) - 1) * 3 + k], ") ", ttl[k]),
           cex.main = 1, font.main = 1)
      lines(border, lwd = 0.5, col = "grey30")
      if (k == 1) sbar(10000, xy = "bottomright", type = "bar", divs = 2, below = "km",
                       labels = c(0, 5, 10), cex = 0.7)
      if (k == 1) mtext(lab, side = 2, line = 0.3, cex = 0.85, outer = TRUE,
                        at = c(sr1 = 0.75, gcon = 0.25)[[m]])
    }
  }
  invisible(dev.off())
}

## ---- Figure 5: extent and grain -------------------------------------------------
## Standardised responses by window size (L: landscape level) with 95%
## bootstrap intervals over landscapes, the proportion of windows in which the
## observed arrangement differed from random arrangements, the share of
## configuration in the 2013-2023 change by window size, and responses by grain.
if ("fig5" %in% which_figs) {
  eb <- read.csv(here("output", "tables", "extent_grain_bootstrap.csv"))
  es <- read.csv(here("output", "tables", "extent_grain_summary.csv"))
  sp <- read.csv(here("output", "tables", "decomposition_time_scale.csv"))
  mets <- c("surfscape_sr1", "terra_moran", "surfscape_gcor", "glcmtex_prob_correlation",
            "surfscape_gcon", "surfscape_sdq", "surfscape_slac")
  mcol <- setNames(c("#1b9e77", "#66a61e", "#666666", "#7570b3", "#d95f02", "#e7298a", "#a6761d"),
                   mets)
  log_ticks <- function(yl) {
    at <- 10^(floor(log10(yl[1])):ceiling(log10(yl[2])))
    if (sum(at >= yl[1] & at <= yl[2]) < 3) at <- as.vector(outer(c(1, 2, 5), at))
    sort(at[at >= yl[1] & at <= yl[2]])
  }
  scales <- c(paste0("w", SIZES), "landscape")
  xl <- c(as.character(SIZES), "L")
  fig_open("Fig5_extent_grain.png", 5.4)
  layout(matrix(c(1, 2, 3, 4, 5, 6, 7, 7, 7), 3, byrow = TRUE), heights = c(2.35, 2.35, 0.7))
  setup <- function(ylim, ylab, log = "y", title) {
    par(mai = c(0.42, 0.52, 0.3, 0.08), mgp = c(1.5, 0.35, 0), tcl = -0.15)
    plot(NA, xlim = c(0.7, length(scales) + 0.3), ylim = ylim, log = log, axes = FALSE,
         xlab = "window size (cells)", ylab = ylab)
    axis(1, at = seq_along(scales), labels = xl, cex.axis = 0.9)
    title(main = title, cex.main = 0.95, font.main = 1, adj = 0, line = 0.4)
    box(lwd = 0.6)
  }
  off <- seq(-0.24, 0.24, length.out = length(mets))
  resp_panel <- function(g, tests, title, ylab) {
    x <- eb[eb$group == g & eb$test %in% tests & eb$metric %in% mets & eb$set != "glcmtex_own", ]
    x <- do.call(rbind, lapply(split(x, list(x$metric, x$scale), drop = TRUE),
                               function(z) z[which.max(z$response), ]))
    yl <- range(c(x$lo, x$hi, x$response), na.rm = TRUE)
    yl <- c(max(yl[1], 1e-3), yl[2])
    setup(yl, ylab, "y", title)
    at <- log_ticks(yl)
    axis(2, at = at, labels = format(at, scientific = FALSE, drop0trailing = TRUE, trim = TRUE),
         las = 1, cex.axis = 0.85)
    for (k in seq_along(mets)) {
      y <- x[x$metric == mets[k], ]
      i <- match(y$scale, scales)
      o <- order(i)
      segments(i + off[k], pmax(y$lo, yl[1]), i + off[k], y$hi, col = mcol[k], lwd = 0.8)
      lines(i[o] + off[k], y$response[o], col = mcol[k], lwd = 1)
      points(i + off[k], y$response, col = mcol[k], pch = 16, cex = 0.6)
    }
  }
  resp_panel("ndvi", "permute", "(a) Permutation, NDVI", "response (SD)")
  resp_panel("r10", "permute", "(b) Permutation, simulated (range 10)", "response (SD)")
  ## (c) proportion of significant windows, NDVI
  setup(c(0, 1), "proportion significant", "", "(c) Significant arrangement, NDVI")
  axis(2, at = c(0, 0.5, 1), las = 1, cex.axis = 0.85)
  x <- es[es$pool == "ndvi" & es$grain == 30 & es$protocol == "fixed" & es$metric %in% mets, ]
  for (k in seq_along(mets)) {
    y <- x[x$metric == mets[k], ]
    i <- match(y$scale, scales)
    o <- order(i)
    lines(i[o] + off[k], y$signif[o], col = mcol[k], lwd = 1)
    points(i + off[k], y$signif, col = mcol[k], pch = 16, cex = 0.6)
  }
  resp_panel("ndvi", c("shift", "scale", "reshape", "target"),
             "(d) Largest composition test, NDVI", "response (SD)")
  ## (e) share of configuration in the 2013-2023 change
  par(mai = c(0.42, 0.52, 0.3, 0.08), mgp = c(1.5, 0.35, 0), tcl = -0.15)
  plot(NA, xlim = c(0.7, length(SIZES) + 0.3), ylim = c(0, 1), axes = FALSE,
       xlab = "window size (cells)", ylab = "share of configuration")
  axis(1, at = seq_along(SIZES), labels = SIZES, cex.axis = 0.9)
  axis(2, at = c(0, 0.5, 1), las = 1, cex.axis = 0.85)
  title(main = "(e) Change 2013–2023", cex.main = 0.95, font.main = 1, adj = 0, line = 0.4)
  for (k in seq_along(mets)) {
    m <- sub("^surfscape_", "", mets[k])
    y <- sp[sp$metric == m, ]
    if (!nrow(y)) next
    q <- t(vapply(SIZES, function(w) quantile(y$share_config[y$w == w], c(0.25, 0.5, 0.75),
                                             na.rm = TRUE), numeric(3)))
    i <- seq_along(SIZES) + off[k]
    segments(i, q[, 1], i, q[, 3], col = mcol[k], lwd = 0.8)
    lines(i, q[, 2], col = mcol[k], lwd = 1)
    points(i, q[, 2], col = mcol[k], pch = 16, cex = 0.6)
  }
  box(lwd = 0.6)
  ## (f) grain: response to permutation at 30, 60 and 120 m, in 15-cell windows and
  ## in windows of about 900 m (31 cells at 30 m, 15 at 60 m, 7 at 120 m)
  par(mai = c(0.42, 0.52, 0.3, 0.08), mgp = c(1.5, 0.35, 0), tcl = -0.15)
  gx <- list(c("ndvi", "w15"), c("grain", "g60_w15"), c("grain", "g120_w15"),
             c("ndvi", "w31"), c("grain", "g60_w15"), c("grain", "g120_w7"))
  gl <- c("30", "60", "120", "30", "60", "120")
  x <- do.call(rbind, lapply(seq_along(gx), function(j) {
    y <- eb[eb$group == gx[[j]][1] & eb$scale == gx[[j]][2] & eb$test == "permute" &
              eb$metric %in% mets & eb$set != "glcmtex_own", ]
    if (nrow(y)) cbind(y, pos = j) else NULL
  }))
  yl <- range(c(x$lo, x$hi), na.rm = TRUE)
  plot(NA, xlim = c(0.7, 6.3), ylim = yl, log = "y", axes = FALSE, xlab = "grain (m)",
       ylab = "response (SD)")
  axis(1, at = 1:6, labels = gl, cex.axis = 0.9)
  at <- log_ticks(yl)
  axis(2, at = at, labels = format(at, scientific = FALSE, drop0trailing = TRUE, trim = TRUE),
       las = 1, cex.axis = 0.85)
  abline(v = 3.5, col = "grey70")
  mtext(c("15 cells", "about 900 m"), side = 3, at = c(2, 5), line = -1, cex = 0.6)
  title(main = "(f) Permutation, by grain", cex.main = 0.95, font.main = 1, adj = 0, line = 0.4)
  for (k in seq_along(mets)) {
    y <- x[x$metric == mets[k], ]
    segments(y$pos + off[k], y$lo, y$pos + off[k], y$hi, col = mcol[k], lwd = 0.8)
    for (blk in list(1:3, 4:6)) {
      z <- y[y$pos %in% blk, ]
      z <- z[order(z$pos), ]
      lines(z$pos + off[k], z$response, col = mcol[k], lwd = 1)
    }
    points(y$pos + off[k], y$response, col = mcol[k], pch = 16, cex = 0.6)
  }
  box(lwd = 0.6)
  par(mai = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = impl_label(mets), col = mcol, lwd = 1, pch = 16, pt.cex = 0.6,
         bty = "n", ncol = 4, cex = 0.85, text.width = 1.15 * max(strwidth(impl_label(mets), cex = 0.85)))
  invisible(dev.off())
}

## ---- Figure 8: decision workflow ------------------------------------------------
if ("fig8" %in% which_figs) {
  status <- system2("mmdc", c("-i", here("R", "figures", "workflow.mmd"),
                              "-o", file.path(fig_dir, "Fig8_workflow.png"),
                              "-w", "1500", "-s", "2", "-b", "white"))
  if (status != 0) stop("mmdc failed")
}
