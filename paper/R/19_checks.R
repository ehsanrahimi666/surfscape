## Two checks. (1) Number of distinct 8-bit values in the NDVI benchmark
## windows, relevant to the class limit of rasterdiv::Shannon(), which
## tabulates values with summary() and so lists at most 100 classes.
## (2) Tied values and the observed-distribution (target) test: rank transfer
## breaks ties by cell order, so cells with equal 2013 values can receive
## different 2023 values and cells with different 2013 values equal ones; the
## cells whose equal-probability grey level (16 levels) differs between a 2013
## landscape and its target-test counterpart are counted.

source(here::here("R", "common.R"))
source(here("R", "external_metrics.R"))

ws <- window_samples()
ws <- ws[ws$set == "bench15", ]
n_distinct <- vapply(seq_len(nrow(ws)), function(i) {
  z <- ndvi_landscape(ws$landscape[i], "2013")
  z23 <- ndvi_landscape(ws$landscape[i], "2023")
  rng <- range(c(values(z)[, 1], values(z23)[, 1]))
  rc <- rowColFromCell(z, ws$cell_in_landscape[i])
  w <- as.matrix(z, wide = TRUE)[(rc[1] - 7):(rc[1] + 7), (rc[2] - 7):(rc[2] + 7)]
  length(unique(as.integer(round(255 * (w - rng[1]) / (rng[2] - rng[1])))))
}, integer(1))
write.csv(data.frame(n_windows = length(n_distinct), max_distinct = max(n_distinct),
                     median_distinct = stats::median(n_distinct),
                     n_over_100 = sum(n_distinct > 100)),
          here("output", "tables", "rasterdiv_class_check.csv"), row.names = FALSE)

lands <- landscapes()
res <- list()
for (g in c(30L, 60L, 120L)) for (id in lands$landscape) {
  z <- ndvi_landscape(id, "2013", g)
  z23 <- ndvi_landscape(id, "2023", g)
  v <- values(z)[, 1]
  v23 <- values(z23)[, 1]
  vt <- values(ss_perturb(z, "target", target = z23))[, 1]
  o <- order(v)
  g0 <- .quantize(matrix(v), .prob_breaks(v, glcm_levels))
  g1 <- .quantize(matrix(vt), .prob_breaks(vt, glcm_levels))
  res[[length(res) + 1L]] <- data.frame(
    grain = g, landscape = id, cells = length(v),
    distinct_2013 = length(unique(v)), distinct_2023 = length(unique(v23)),
    cells_tied_2013 = sum(duplicated(v) | duplicated(v, fromLast = TRUE)),
    target_has_2023_values = identical(sort(vt), sort(v23)),
    target_nondecreasing = !is.unsorted(vt[o]),
    ties_split = sum(diff(v[o]) == 0 & diff(vt[o]) != 0),
    ties_created = sum(diff(v[o]) != 0 & diff(vt[o]) == 0),
    cells_grey_level_changed = sum(g0 != g1))
}
res <- do.call(rbind, res)
write.csv(res, here("output", "tables", "target_ties_check.csv"), row.names = FALSE)
print(aggregate(cbind(cells_tied_2013, ties_split, ties_created, cells_grey_level_changed) ~ grain,
                res, sum))
