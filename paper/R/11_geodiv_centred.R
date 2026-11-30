## geodiv computes the areal autocorrelation function from the Fourier
## transform of the window values without removing their mean. This analysis
## repeats the benchmark of the autocorrelation and spectral metrics on windows
## from which the window mean has been subtracted, in the NDVI benchmark
## windows. One unit of work per landscape; finished units are skipped, and
## the summary is written when every unit is present.
## Run as: Rscript R/11_geodiv_centred.R [<worker> <nworkers>]

source(here::here("R", "common.R"))
source(here("R", "external_metrics.R"))
wa <- worker_args()

ws <- window_samples()
ws <- ws[ws$set == "bench15", ]

spectral_metrics <- function(r, centre) {
  if (centre) r <- r - mean(values(r)[, 1])
  scl <- .guard("geodiv_scl", unlist(geodiv::scl(r)), n = 4L)
  stx <- .guard("geodiv_stxr", unlist(geodiv::stxr(r)), n = 2L)
  srw <- .guard("geodiv_srw", unlist(geodiv::srw(r)), n = 3L)
  c(geodiv_scl20 = as.numeric(scl)[1], geodiv_str20 = as.numeric(stx)[1],
    geodiv_srw = as.numeric(srw)[1], geodiv_srwi = as.numeric(srw)[2],
    geodiv_shw = as.numeric(srw)[3])
}

ids <- sort(unique(ws$landscape))
for (k in seq(wa[1], length(ids), by = wa[2])) {
  f_out <- unit_file(paste0("geodivc_", ids[k]))
  if (file.exists(f_out)) next
  if (deadline_reached(170)) break
  z <- ndvi_landscape(ids[k], "2013")
  z23 <- ndvi_landscape(ids[k], "2023")
  ext_log_reset()
  res <- lapply(c(raw = FALSE, centred = TRUE), function(centre)
    ss_benchmark(z, fun = function(r) spectral_metrics(r, centre), fun_input = "raster",
                 w = 15L, nperm = NPERM, tests = NDVI_TESTS, skew = 0, target = z23,
                 arrangement = z23, cells = sort(ws$cell_in_landscape[ws$landscape == ids[k]]),
                 seed = 800000L + k, details = TRUE))
  saveRDS(list(id = ids[k], results = res, log = ext_log()), f_out)
  message(format(Sys.time()), " geodivc_", ids[k], " done")
}

f_all <- vapply(ids, function(id) unit_file(paste0("geodivc_", id)), "")
if (all(file.exists(f_all))) {
  units <- lapply(f_all, readRDS)
  res <- lapply(c(raw = "raw", centred = "centred"), function(v)
    ss_benchmark_combine(lapply(units, function(u) u$results[[v]])))
  tab <- do.call(rbind, lapply(names(res), function(k) cbind(variant = k, res[[k]]$summary)))
  write.csv(tab, here("output", "tables", "benchmark_geodiv_centred_summary.csv"), row.names = FALSE)
  rsp <- do.call(rbind, lapply(names(res), function(k) cbind(variant = k, res[[k]]$responses)))
  write.csv(rsp, here("output", "tables", "benchmark_geodiv_centred_responses.csv"),
            row.names = FALSE)
  lg <- do.call(rbind, lapply(units, function(u) if (nrow(u$log)) cbind(landscape = u$id, u$log)))
  write.csv(if (is.null(lg)) data.frame() else lg,
            here("logs", "benchmark_geodiv_centred_external_log.csv"), row.names = FALSE)
  print(tab[, c("variant", "metric", "category", "configuration_response",
                "composition_response", "shift_invariant", "scale_invariant")])
}
