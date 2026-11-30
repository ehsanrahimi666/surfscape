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
mags <- c(0.25, 0.5)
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
