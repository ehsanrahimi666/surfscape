## (1) Responses to composition and to configuration at matched magnitude, and
## the stability of the ranking of implementations across test strengths.
## For every implementation that responds to arrangement, the response to
## each test is interpolated linearly in magnitude on log-log scales; the
## ratio of the response to composition (largest over the composition tests)
## to the response to permutation is computed at common magnitudes, provided
## that the permutation and the shift, stretch and reshape tests all reach the
## magnitude (the observed change, which is smaller, is used where it does).

source(here::here("R", "common.R"))

d <- read.csv(here("output", "tables", "strength_responses.csv"))
mags <- c(0.3, 0.4)
interp <- function(x, y, at) {
  ok <- is.finite(x) & is.finite(y) & x > 0 & y > 0
  if (sum(ok) < 2L) return(rep(NA_real_, length(at)))
  o <- order(x[ok])
  exp(stats::approx(log(x[ok][o]), log(y[ok][o]), xout = log(at), rule = 1)$y)
}

rows <- list()
for (pool in unique(d$pool)) for (m in unique(d$metric[d$pool == pool])) {
  x <- d[d$pool == pool & d$metric == m, ]
  p <- x[x$test == "permute", ]
  if (!nrow(p) || all(p$invariant)) next
  rp <- interp(p$magnitude, p$response, mags)
  comp <- setdiff(unique(x$test), "permute")
  rc <- sapply(comp, function(tt) {
    y <- x[x$test == tt, ]
    if (all(y$invariant)) return(rep(0, length(mags)))
    interp(y$magnitude, ifelse(y$invariant, 0, y$response), mags)
  })
  rc <- matrix(rc, nrow = length(mags), dimnames = list(NULL, comp))
  rows[[length(rows) + 1L]] <- data.frame(
    pool = pool, metric = m, magnitude = mags, response_permute = rp,
    rc, response_composition = apply(rc, 1, function(v) {
      core <- v[intersect(c("shift", "scale", "reshape"), names(v))]
      if (anyNA(core)) NA_real_ else max(v, na.rm = TRUE)
    }), check.names = FALSE)
}
ratios <- do.call(rbind, lapply(rows, function(r) {
  for (k in c("shift", "scale", "reshape", "observed")) if (is.null(r[[k]])) r[[k]] <- NA_real_
  r[, c("pool", "metric", "magnitude", "response_permute", "shift", "scale", "reshape", "observed",
        "response_composition")]
}))
ratios$ratio <- ratios$response_composition / ratios$response_permute
ratios$class_order_of_magnitude <- ifelse(is.na(ratios$ratio), NA,
  ifelse(ratios$ratio < 0.1, "configuration dominant",
         ifelse(ratios$ratio > 10, "composition dominant", "both")))
write.csv(ratios, here("output", "tables", "strength_ratios.csv"), row.names = FALSE)

## ranking of the implementations by the ratio of the response to composition
## (largest over the composition tests of one strength level) to the response to
## permutation, for every combination of a permutation strength and a
## composition strength level, against the ranking at complete permutation and
## composition level 3 (shift 0.5 SD, stretch 1.5, reshape and observed change
## at 75%), the level closest to the tests of the main benchmark
stab <- list()
for (pool in unique(d$pool)) {
  x <- d[d$pool == pool, ]
  mixed <- unique(x$metric[x$test == "permute" & !x$invariant])
  perm <- x[x$test == "permute" & x$metric %in% mixed, ]
  comp <- x[x$test != "permute" & x$metric %in% mixed, ]
  comp$response[comp$invariant] <- 0
  cmax <- aggregate(response ~ metric + level, comp, max)
  key <- function(pl, cl) {
    a <- perm[perm$level == pl, c("metric", "response")]
    b <- cmax[cmax$level == cl, c("metric", "response")]
    z <- merge(a, b, by = "metric", suffixes = c("_p", "_c"))
    z <- z[is.finite(z$response_p) & z$response_p > 0 & is.finite(z$response_c), ]
    stats::setNames(z$response_c / z$response_p, z$metric)
  }
  ref <- key(max(perm$level), 3L)
  for (pl in sort(unique(perm$level))) for (cl in sort(unique(cmax$level))) {
    r <- key(pl, cl)
    common <- intersect(names(ref), names(r))
    low_ref <- names(sort(ref[common]))[1:4]
    low_r <- names(sort(r[common]))[1:4]
    stab[[length(stab) + 1L]] <- data.frame(
      pool = pool, perm_level = pl, composition_level = cl, n = length(common),
      spearman = stats::cor(ref[common], r[common], method = "spearman"),
      lowest4_same = length(intersect(low_ref, low_r)))
  }
}
stab <- do.call(rbind, stab)
write.csv(stab, here("output", "tables", "strength_rank_stability.csv"), row.names = FALSE)
print(aggregate(spearman ~ pool, stab, function(v) c(min = min(v), median = median(v))))
print(table(ratios$pool, ratios$class_order_of_magnitude, ratios$magnitude))

## (2) Extent and grain: standardised responses by window size and grain, with
## 95% intervals from a bootstrap over landscapes (999 resamples), because the
## windows of a landscape are not independent. The response is the mean
## absolute change divided by the standard deviation among windows, computed
## from per-landscape sums so that each resample pools the windows of the
## landscapes drawn.
eu_files <- list.files(here("output", "rds", "units"), pattern = "^(extent|grain)_",
                       full.names = TRUE)
if (length(eu_files)) {
  eu <- lapply(eu_files, readRDS)
  grp <- vapply(eu, function(u) if (u$unit$type == "sim")
    sprintf("r%02d", sim_table()$range[sim_table()$id == u$unit$id]) else u$unit$type,
    character(1))
  sums <- function(o, D) {
    o <- o[is.finite(o)]
    D <- D[is.finite(D)]
    c(nD = length(D), sD = sum(abs(D)), no = length(o), so = sum(o), so2 = sum(o^2))
  }
  resp_from <- function(S) {
    v <- (S[, "so2"] - S[, "so"]^2 / S[, "no"]) / (S[, "no"] - 1)
    out <- (S[, "sD"] / S[, "nD"]) / sqrt(pmax(v, 0))
    out[!is.finite(out) | S[, "no"] < 2 | v <= 0] <- NA_real_
    out
  }
  rows <- list()
  set.seed(1102)
  for (g in unique(grp)) {
    ug <- eu[grp == g]
    L <- length(ug)
    draws <- matrix(sample.int(L, L * 999L, replace = TRUE), 999L)
    counts <- t(apply(draws, 1, tabulate, nbins = L))
    scales <- unique(unlist(lapply(ug, function(u) names(u$results))))
    for (sc in scales) for (s in names(ug[[1]]$results[[1]])) {
      parts <- lapply(ug, function(u) u$results[[sc]][[s]]$values)
      keep <- !vapply(parts, is.null, logical(1))
      if (!any(keep)) next
      v1 <- parts[[which(keep)[1]]]
      for (m in v1$metrics) for (tt in c("permute", names(v1$tests))) {
        S <- t(vapply(parts, function(v) {
          if (is.null(v)) return(c(nD = 0, sD = 0, no = 0, so = 0, so2 = 0))
          if (tt == "permute") {
            o <- v$obs[, m]
            sums(o, matrix(v$perm[, , m], nrow = length(o)) - o)
          } else sums(v$tests[[tt]]$obs[, m], v$tests[[tt]]$pert[, m] - v$tests[[tt]]$obs[, m])
        }, numeric(5)))
        est <- resp_from(matrix(colSums(S), 1, dimnames = list(NULL, colnames(S))))
        bt <- resp_from(counts %*% S)
        rows[[length(rows) + 1L]] <- data.frame(
          group = g, scale = sc, set = s, metric = m, test = tt, response = est,
          lo = unname(quantile(bt, 0.025, na.rm = TRUE)),
          hi = unname(quantile(bt, 0.975, na.rm = TRUE)), n_landscapes = sum(keep))
      }
    }
  }
  ext <- do.call(rbind, rows)
  ext$metric[grepl("^builtin", ext$set)] <- paste0("surfscape_", ext$metric[grepl("^builtin", ext$set)])
  write.csv(ext, here("output", "tables", "extent_grain_bootstrap.csv"), row.names = FALSE)
  message("extent and grain bootstrap: ", nrow(ext), " rows")
}

## (3) Share of configuration in the differences between landscapes against
## that in the 2013-2023 change, at the landscape level, for every
## implementation with a configurational component in either comparison
pooled_share <- function(comp, conf) {
  ok <- is.finite(comp) & is.finite(conf)
  mean(abs(conf[ok])) / (mean(abs(conf[ok])) + mean(abs(comp[ok])))
}
has_config <- function(x) any(abs(x$configuration) > 1e-9 * pmax(abs(x$total), 1e-300))
dtime <- read.csv(here("output", "tables", "decomposition_time_landscape.csv"))
dspace <- read.csv(here("output", "tables", "decomposition_space_landscapes.csv"))
tsc <- do.call(rbind, lapply(intersect(unique(dtime$metric), unique(dspace$metric)), function(m) {
  a <- dtime[dtime$metric == m, ]
  b <- dspace[dspace$metric == m, ]
  if (!has_config(a) && !has_config(b)) return(NULL)
  data.frame(metric = m, share_time = pooled_share(a$composition, a$configuration),
             share_space = pooled_share(b$composition, b$configuration))
}))
write.csv(tsc, here("output", "tables", "decomposition_share_time_space.csv"), row.names = FALSE)
print(tsc)

## (4) Extent and grain: classes at every window size and grain compared with
## the class in the 15-cell benchmark windows, and the change of the responses
## from the smallest to the largest window
es_file <- here("output", "tables", "extent_grain_summary.csv")
if (file.exists(es_file)) {
  es <- read.csv(es_file)
  bm <- read.csv(here("output", "tables", "benchmark_main_summary.csv"))
  bm <- bm[bm$stratum == "all", ]
  main_class <- function(pool, metric, protocol) {
    x <- bm$category[bm$pool == pool & bm$metric == metric & bm$protocol == protocol]
    if (length(x)) x[1] else NA_character_
  }
  es$main_category <- mapply(main_class, es$pool, es$metric, es$protocol)
  cc <- es[!is.na(es$main_category) & es$category != es$main_category,
           c("pool", "grain", "scale", "protocol", "metric", "main_category", "category", "n_windows",
             "permute_invariant", "shift_invariant", "scale_invariant", "reshape_invariant",
             "target_invariant")]
  write.csv(cc, here("output", "tables", "extent_class_changes.csv"), row.names = FALSE)
  print(cc)
  ## responses of the implementations that are mixed in the main benchmark, by window size
  if (exists("ext")) {
    ex <- ext[ext$set != "glcmtex_own" & ext$scale %in% paste0("w", SIZES), ]
    ex$w <- as.integer(sub("^w", "", ex$scale))
    mixed <- unique(bm$metric[bm$protocol == "fixed" & bm$category == "mixed"])
    tr <- do.call(rbind, lapply(intersect(unique(ex$group), c("ndvi", "r03", "r10", "r30")), function(g) {
      do.call(rbind, lapply(intersect(unique(ex$metric), mixed), function(m) {
        x <- ex[ex$group == g & ex$metric == m, ]
        p <- x[x$test == "permute", ]
        p <- p[order(p$w), ]
        cmp <- x[x$test != "permute", ]
        if (nrow(p) < 2 || !nrow(cmp)) return(NULL)
        cm <- tapply(cmp$response, cmp$w, max, na.rm = TRUE)
        data.frame(group = g, metric = m,
                   perm_first = p$response[1], perm_last = p$response[nrow(p)],
                   perm_monotone = !is.unsorted(p$response),
                   comp_first = cm[1], comp_last = cm[length(cm)])
      }))
    }))
    tr$perm_fold <- tr$perm_last / tr$perm_first
    tr$comp_fold <- tr$comp_last / tr$comp_first
    write.csv(tr, here("output", "tables", "extent_response_trends.csv"), row.names = FALSE)
    print(tr)
  }
}

## (5) Equal-probability GLCM textures with grey levels set for each surface
## (own-range protocol) at the landscape level: change caused by the observed
## distribution change, which keeps the order of the values except among ties
eg_files <- list.files(here("output", "rds", "units"), pattern = "^extent_ndvi_", full.names = TRUE)
if (length(eg_files)) {
  gt <- do.call(rbind, lapply(eg_files, function(p) {
    u <- readRDS(p)
    v <- u$results$landscape$glcmtex_own$values
    m <- grep("_prob_", colnames(v$tests$target$obs), value = TRUE)
    o <- v$tests$target$obs[, m, drop = FALSE]
    d <- v$tests$target$pert[, m, drop = FALSE] - o
    data.frame(landscape = u$unit$id, max_rel_change = max(abs(d) / pmax(abs(o), 1e-300)))
  }))
  write.csv(gt, here("output", "tables", "extent_gtp_target_check.csv"), row.names = FALSE)
  print(gt[gt$max_rel_change > 0, ])
}

## (6) Study-area maps of the decomposition (15-cell windows): proportion of
## cells in which the configurational part of the change is larger in absolute
## value than the compositional part (global plus local)
map_file <- here("output", "rasters", "decomposition_w15_studyarea.tif")
if (file.exists(map_file)) {
  dv <- terra::values(terra::rast(map_file))
  dom <- do.call(rbind, lapply(c("sr1", "gcon"), function(m) {
    comp <- dv[, paste0(m, "_global")] + dv[, paste0(m, "_local")]
    conf <- dv[, paste0(m, "_config")]
    ok <- is.finite(comp) & is.finite(conf)
    data.frame(metric = m, n_cells = sum(ok), share_config_larger = mean(abs(conf[ok]) > abs(comp[ok])))
  }))
  write.csv(dom, here("output", "tables", "decomposition_studyarea_dominance.csv"), row.names = FALSE)
  print(dom)
}
