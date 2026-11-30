## Checks of the decomposition. (1) Implementation check on simulated
## landscapes: the second date is built from the first with a known change in
## composition (kappa) and in arrangement (lambda); the limiting cases and the
## additivity of the components must hold exactly. (2) Sensitivity of the
## landscape-level components of the NDVI change to the ordering of tied
## values in the rank transfer (cell order against ten random orders).

source(here::here("R", "common.R"))

sim <- sim_table()
sim <- sim[sim$range == 10, ]
kappa <- c(0, 1, 2)
lambda <- c(0, 0.5, 1)

## composition change of strength k: the mean moves by 0.5 k SD, the SD is
## multiplied by 1 + 0.5 k and the skewness becomes k; k = 0 keeps the values
new_values <- function(v, k) {
  if (k == 0) return(v)
  u <- (rank(v, ties.method = "average") - 0.5) / length(v)
  q <- stats::qgamma(u, shape = 4 / k^2)
  q <- (q - mean(q)) / psd(q)
  mean(v) + 0.5 * k * psd(v) + (1 + 0.5 * k) * psd(v) * q
}

rows <- list()
for (i in seq_len(nrow(sim))) {
  z1 <- rast(here(sim$file_landscape[i]))
  y <- rast(here(sim$file_arrangement[i]))
  v1 <- values(z1)[, 1]
  for (k in kappa) {
    v2 <- new_values(v1, k)
    for (l in lambda) {
      a <- rast(z1, vals = (1 - l) * v1 + l * values(y)[, 1])
      z2 <- ss_rank_transfer(a, rast(z1, vals = v2))
      dv <- values(ss_decompose(z1, z2, metrics = ALL_BUILTIN, w = 15L))
      ok <- stats::complete.cases(dv)
      for (m in ALL_BUILTIN) {
        cm <- dv[ok, paste0(m, c("_total", "_global", "_local", "_config"))]
        rows[[length(rows) + 1L]] <- data.frame(
          landscape = sim$id[i], kappa = k, lambda = l, metric = m, n = nrow(cm),
          mad_total = mean(abs(cm[, 1])), mad_global = mean(abs(cm[, 2])),
          mad_local = mean(abs(cm[, 3])), mad_config = mean(abs(cm[, 4])),
          max_abs_global = max(abs(cm[, 2])), max_abs_local = max(abs(cm[, 3])),
          max_abs_config = max(abs(cm[, 4])),
          max_residual = max(abs(cm[, 1] - rowSums(cm[, 2:4]))))
      }
    }
  }
  message("landscape ", sim$id[i], " done")
}
write.csv(do.call(rbind, rows), here("output", "tables", "decomposition_check_simulated.csv"),
          row.names = FALSE)

lands <- landscapes()
tie <- list()
for (i in seq_len(nrow(lands))) {
  z13 <- ndvi_landscape(lands$landscape[i], "2013")
  z23 <- ndvi_landscape(lands$landscape[i], "2023")
  ref <- ss_decompose_landscape(z13, z23, metrics = ALL_BUILTIN)
  for (s in 1:10) {
    set.seed(990100L + 10L * i + s)
    d <- ss_decompose_landscape(z13, z23, metrics = ALL_BUILTIN, ties = "random")
    tie[[length(tie) + 1L]] <- data.frame(
      landscape = lands$landscape[i], seed = s, metric = d$metric,
      config_first = ref$configuration, config_random = d$configuration,
      comp_first = ref$composition, total = ref$total,
      ties_2013 = sum(duplicated(values(z13)[, 1])),
      ties_2023 = sum(duplicated(values(z23)[, 1])))
  }
}
write.csv(do.call(rbind, tie), here("output", "tables", "decomposition_check_ties.csv"),
          row.names = FALSE)
