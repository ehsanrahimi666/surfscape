## Every number quoted in the manuscript and the response letter, with the
## file it comes from. The manuscript sources refer to these numbers by key.

source(here::here("R", "common.R"))
tab <- function(f) read.csv(here("output", "tables", f))
nums <- list()
add <- function(key, value, source, description = "") {
  nums[[length(nums) + 1L]] <<- data.frame(key = key, value = as.character(value),
                                           source = source, description = description)
}
f0 <- function(x) format(round(x), big.mark = ",", trim = TRUE)
f1 <- function(x, d = 1) gsub("-", "\u2212", formatC(x, format = "f", digits = d), fixed = TRUE)
s2 <- function(x, d = 2) {
  out <- formatC(signif(x, d), format = "fg", digits = d, flag = "#")
  out <- sub("\\.$", "", out)
  gsub("-", "−", out, fixed = TRUE)
}
pct <- function(x, d = 1) formatC(100 * x, format = "f", digits = d)

## ---- data ----------------------------------------------------------------------
mk <- tab("ndvi_masking.csv")
add("masked_qa_2013", f0(mk$masked_qa[mk$year == 2013]), "ndvi_masking.csv")
add("masked_qa_2023", f0(mk$masked_qa[mk$year == 2023]), "ndvi_masking.csv")
add("valid_cells", f0(mk$valid_both_years[1]), "ndvi_masking.csv")
ns <- tab("ndvi_summary.csv")
add("ndvi_mean_2013", f1(ns$mean[ns$year == 2013], 3), "ndvi_summary.csv")
add("ndvi_mean_2023", f1(ns$mean[ns$year == 2023], 3), "ndvi_summary.csv")
add("ndvi_sd_2013", f1(ns$sd[ns$year == 2013], 3), "ndvi_summary.csv")
add("ndvi_sd_2023", f1(ns$sd[ns$year == 2023], 3), "ndvi_summary.csv")
lc <- tab("landcover_summary.csv")
for (k in c(bare = "bare", crop = "cropland", built = "built-up", grass = "grassland", tree = "tree")) {
  add(paste0("lc_", names(which(c(bare = "bare", crop = "cropland", built = "built-up",
                                  grass = "grassland", tree = "tree") == k))),
      f1(100 * lc$share[lc$class == k], 1), "landcover_summary.csv")
}
for (k in c("bare", "cropland", "built-up", "tree", "grassland")) {
  key <- gsub("-", "", k)
  add(paste0("lc_ndvi13_", key), f1(lc$ndvi2013_mean[lc$class == k], 3), "landcover_summary.csv")
  add(paste0("lc_ndvi23_", key), f1(lc$ndvi2023_mean[lc$class == k], 3), "landcover_summary.csv")
}
ls <- landscapes()
add("n_landscapes", nrow(ls), "landscapes.csv")
add("n_land_bare", sum(ls$dominant == "bare"), "landscapes.csv")
add("n_land_crop", sum(ls$dominant == "cropland"), "landscapes.csv")
add("n_land_built", sum(ls$dominant == "built-up"), "landscapes.csv")
add("n_landscape_pairs", choose(nrow(ls), 2), "landscapes.csv")
vg <- tab("variograms.csv")
q <- quantile(vg$practical_range_m, c(0.25, 0.5, 0.75), na.rm = TRUE)
add("vg_range_median", f0(q[2]), "variograms.csv")
add("vg_range_q1", f0(q[1]), "variograms.csv")
add("vg_range_q3", f0(q[3]), "variograms.csv")
add("vg_n_fitted", sum(vg$fitted), "variograms.csv")
add("r_version", paste(R.version$major, R.version$minor, sep = "."), "R session")

## ---- previous NDVI surfaces (Appendix F) -----------------------------------------
pf <- tab("previous_ndvi_formula.csv")
add("prev_exact_dn_2013", pct(pf$exact[pf$year == 2013 & pf$formula == "dn"]), "previous_ndvi_formula.csv")
add("prev_exact_dn_2023", pct(pf$exact[pf$year == 2023 & pf$formula == "dn"]), "previous_ndvi_formula.csv")
add("prev_exact_sr_2013", formatC(100 * pf$exact[pf$year == 2013 & pf$formula == "sr"], format = "f", digits = 4),
    "previous_ndvi_formula.csv")
add("prev_exact_sr_2023", formatC(100 * pf$exact[pf$year == 2023 & pf$formula == "sr"], format = "f", digits = 4),
    "previous_ndvi_formula.csv")
pg <- tab("previous_ndvi_geometry.csv")
add("prev_matched_2013", pct(pg$matched[pg$year == 2013]), "previous_ndvi_geometry.csv")
add("prev_matched_2023", pct(pg$matched[pg$year == 2023]), "previous_ndvi_geometry.csv")
add("prev_dx_2013", f1(pg$mean_dx[pg$year == 2013], 2), "previous_ndvi_geometry.csv")
add("prev_dy_2013", f1(pg$mean_dy[pg$year == 2013], 2), "previous_ndvi_geometry.csv")
add("prev_dx_2023", f1(pg$mean_dx[pg$year == 2023], 2), "previous_ndvi_geometry.csv")
add("prev_dy_2023", f1(pg$mean_dy[pg$year == 2023], 2), "previous_ndvi_geometry.csv")
pr <- tab("previous_ndvi_registration.csv")
same <- pr$share[pr$ddx == 0 & pr$ddy == 0]
add("prev_same_pixel_pct", pct(same), "previous_ndvi_registration.csv")
add("prev_misregistered_pct", pct(1 - same, 0), "previous_ndvi_registration.csv")
add("prev_row_offset_pct", pct(pr$share[pr$ddx == 0 & pr$ddy == -1]), "previous_ndvi_registration.csv")
pp <- tab("previous_ndvi_properties.csv")
add("prev_identical_pct", f1(100 * pp$identical_neighbours[pp$year == 2013 & grepl("^previous", pp$surface)], 1),
    "previous_ndvi_properties.csv")
add("native_identical_pct", formatC(100 * pp$identical_neighbours[pp$year == 2013 & grepl("new", pp$surface)],
                                    format = "f", digits = 4), "previous_ndvi_properties.csv")
for (y in c(2013, 2023)) for (s in c("previous", "integer", "new")) {
  r <- pp[pp$year == y & grepl(s, pp$surface), ]
  add(sprintf("prop_%s_%d_mean", s, y), f1(r$mean, 3), "previous_ndvi_properties.csv")
  add(sprintf("prop_%s_%d_lag1", s, y), f1(r$lag1, 3), "previous_ndvi_properties.csv")
  add(sprintf("prop_%s_%d_moran", s, y), f1(r$moran, 3), "previous_ndvi_properties.csv")
}
add("rho_integer_reflectance_2013", f1(pp$spearman_with_integer_ndvi[pp$year == 2013 & grepl("new", pp$surface)], 3),
    "previous_ndvi_properties.csv")

## ---- survey (Appendix E) -----------------------------------------------------------
sf <- read.csv(here("output", "survey", "survey_flow.csv"))
add("survey_records", sf$n[1], "survey_flow.csv")
add("survey_articles", sf$n[2], "survey_flow.csv")
add("survey_abstracts", sf$n[3], "survey_flow.csv")
add("survey_screened", sf$n[4], "survey_flow.csv")
add("survey_date", "30 November 2026", "survey_flow.csv (retrieved)")
sc <- read.csv(here("output", "survey", "survey_coded.csv"))
inc <- sc[sc$included == "yes", ]
add("survey_included", nrow(inc), "survey_coded.csv")
add("survey_excluded", sum(sc$included != "yes"), "survey_coded.csv")
add("survey_unnamed", sum(grepl("not named", inc$metrics_in_abstract)), "survey_coded.csv")
add("survey_config_terms", sum(grepl("^configurational term \\(", inc$interpretation)), "survey_coded.csv")
add("survey_undiff", sum(grepl("^undifferentiated", inc$interpretation)), "survey_coded.csv")

## ---- results -------------------------------------------------------------------------
sci <- function(x, d = 2) {
  if (!is.finite(x) || x == 0) return("0")
  e <- floor(log10(abs(x)))
  m <- formatC(x / 10^e, format = "f", digits = d - 1)
  sprintf("%s × 10^−%d^", m, -e)
}
pc <- function(x) formatC(100 * x, format = "f", digits = 0)
catalogue <- tab("metric_catalogue.csv")
summ <- tab("benchmark_main_summary.csv")
cls <- function(m, pool, protocol = "fixed", stratum = "all") {
  x <- summ$category[summ$metric == m & summ$pool == pool & summ$protocol == protocol &
                       summ$stratum == stratum]
  if (length(x)) x[1] else NA_character_
}
pools <- c("r03", "r10", "r30", "ndvi")
for (p in pools) for (k in c(c = "compositional", k = "configurational", m = "mixed")) {
  v <- vapply(catalogue$implementation, cls, "", pool = p)
  add(sprintf("obs_%s_%s", p, names(which(c(c = "compositional", k = "configurational",
                                                m = "mixed") == k))), sum(v == k, na.rm = TRUE),
      "benchmark_main_summary.csv")
}
for (k in c(c = "compositional", k = "configurational", m = "mixed")) {
  nk <- names(which(c(c = "compositional", k = "configurational", m = "mixed") == k))
  add(paste0("exp_fixed_", nk), sum(catalogue$expected_fixed == k), "metric_catalogue.csv")
  add(paste0("exp_own_", nk), sum(catalogue$expected_own[catalogue$binned] == k), "metric_catalogue.csv")
  v <- vapply(catalogue$implementation[catalogue$binned], cls, "", pool = "ndvi", protocol = "own")
  add(paste0("obs_ndvi_own_", nk), sum(v == k, na.rm = TRUE), "benchmark_main_summary.csv")
}
add("n_binned", sum(catalogue$binned), "metric_catalogue.csv")
match_all <- vapply(seq_len(nrow(catalogue)), function(i) all(vapply(pools, function(p)
  identical(cls(catalogue$implementation[i], p), catalogue$expected_fixed[i]), logical(1))), logical(1))
add("n_match_all", sum(match_all), "benchmark_main_summary.csv; metric_catalogue.csv")
resp <- tab("benchmark_main_responses.csv")
r_of <- function(m, test, pool = "ndvi") {
  x <- resp[resp$metric == m & resp$test == test & resp$pool == pool & resp$stratum == "all" &
              resp$protocol == "fixed", ]
  if (x$invariant[1]) 0 else x$response[1]
}
add("resp_sdq6_shift_ndvi", s2(r_of("geodiv_sdq6", "shift")), "benchmark_main_responses.csv")
add("resp_scl20_shift_ndvi", s2(r_of("geodiv_scl20", "shift")), "benchmark_main_responses.csv")
add("n_bench_ndvi", unique(summ$n_windows[summ$pool == "ndvi" & summ$stratum == "all"])[1],
    "benchmark_main_summary.csv")
rd <- tab("rasterdiv_class_check.csv")
add("rd_n_over100", rd$n_over_100, "rasterdiv_class_check.csv")
add("rd_max_distinct", rd$max_distinct, "rasterdiv_class_check.csv")
dev <- tab("classification_deviations.csv")
add("n_dev_impl", length(unique(dev$implementation)), "classification_deviations.csv")

## graded strengths
ra <- tab("strength_ratios.csv")
rs <- tab("strength_rank_stability.csv")
ref_mag <- 0.25
add("ratio_ref_mag", "0.25", "R/21_summaries.R")
add("ratio_hi_mag", "0.5", "R/21_summaries.R")
for (p in c("ndvi", "sim")) {
  x <- ra[ra$pool == p & abs(ra$magnitude - ref_mag) < 1e-9 & is.finite(ra$ratio), ]
  add(paste0("n_ratio_", p), nrow(x), "strength_ratios.csv")
  add(paste0("n_conf_dom_", p), sum(x$ratio < 0.1), "strength_ratios.csv")
  add(paste0("n_comp_dom_", p), sum(x$ratio > 10), "strength_ratios.csv")
  add(paste0("n_both_", p), sum(x$ratio >= 0.1 & x$ratio <= 10), "strength_ratios.csv")
  add(paste0("ratio_orders_", p), round(log10(max(x$ratio) / min(x$ratio[x$ratio > 0]))),
      "strength_ratios.csv")
  add(paste0("ratio_min_", p), s2(min(x$ratio[x$ratio > 0])), "strength_ratios.csv")
  add(paste0("ratio_max_", p), s2(max(x$ratio)), "strength_ratios.csv")
  for (m in c("surfscape_sr1", "terra_moran", "terra_geary", "surfscape_gcor", "surfscape_gcon",
              "glcmtex_prob_correlation", "glcmtex_range_mean", "glcmtex_range_variance",
              "surfscape_slac", "surfscape_sdq", "geodiv_scl20")) {
    v <- x$ratio[x$metric == m]
    add(sprintf("ratio_%s_%s", p, m), if (length(v)) s2(v) else "NA", "strength_ratios.csv")
  }
  y <- rs[rs$pool == p, ]
  add(paste0("rank_min_", p), f1(min(y$spearman), 2), "strength_rank_stability.csv")
  add(paste0("rank_median_", p), f1(median(y$spearman), 2), "strength_rank_stability.csv")
  add(paste0("rank_n_", p), round(median(y$n)), "strength_rank_stability.csv")
}
add("n_strength_combos", nrow(rs[rs$pool == "ndvi", ]), "strength_rank_stability.csv")

## evenness and the room for arrangement
ev <- tab("evenness_configuration_room.csv")
for (m in ev$metric) {
  add(paste0("even_sd_", m), f1(ev$rho_evenness_sdperm[ev$metric == m], 2), "evenness_configuration_room.csv")
  add(paste0("even_ses_", m), f1(ev$rho_evenness_abs_ses[ev$metric == m], 2), "evenness_configuration_room.csv")
}
add("even_sq", f1(ev$rho_evenness_sq[1], 2), "evenness_configuration_room.csv")

## decomposition of the 2013-2023 change and of differences between places
share <- function(comp, conf) ifelse(abs(comp) + abs(conf) > 0, abs(conf) / (abs(comp) + abs(conf)), NA)
pooled <- function(comp, conf) mean(abs(conf)) / (mean(abs(conf)) + mean(abs(comp)))
dt <- tab("decomposition_time_landscape.csv")
dt$share <- share(dt$composition, dt$configuration)
for (m in unique(dt$metric)) {
  x <- dt[dt$metric == m, ]
  if (all(abs(x$configuration) <= 1e-9 * pmax(abs(x$total), 1e-300))) next
  key <- sub("^surfscape_", "", m)
  add(paste0("share_time_", key), pc(pooled(x$composition, x$configuration)),
      "decomposition_time_landscape.csv")
  for (k in c(bare = "bare", crop = "cropland", built = "built-up"))
    add(sprintf("share_time_%s_%s", key, names(which(c(bare = "bare", crop = "cropland",
                                                        built = "built-up") == k))),
        pc(median(x$share[x$dominant == k], na.rm = TRUE)), "decomposition_time_landscape.csv")
}
xm <- dt[dt$metric == "terra_moran", ]
add("moran_comp_pct", pc(1 - pooled(xm$composition, xm$configuration)), "decomposition_time_landscape.csv")
dw <- tab("decomposition_time_w15.csv")
w_share <- function(m, st) {
  x <- dw[dw$metric == m & dw$stratum == st, ]
  tot <- c(sum(x$n * x$mad_global), sum(x$n * x$mad_local), sum(x$n * x$mad_config))
  tot / sum(tot)
}
for (m in c("sr1", "gcor", "gcon", "sdq", "slac", "sq", "sent")) for (st in c("all", STRATA)) {
  v <- w_share(m, st)
  k <- gsub("-", "", st)
  add(sprintf("w15_%s_%s_config", m, k), pc(v[3]), "decomposition_time_w15.csv")
  add(sprintf("w15_%s_%s_global", m, k), pc(v[1]), "decomposition_time_w15.csv")
  add(sprintf("w15_%s_%s_local", m, k), pc(v[2]), "decomposition_time_w15.csv")
}
add("sr1_w15_comp_pct", pc(1 - w_share("sr1", "all")[3]), "decomposition_time_w15.csv")
add("w15_max_residual", sci(max(dw$max_residual)), "decomposition_time_w15.csv")
dsp <- tab("decomposition_space_landscapes.csv")
dsp$same <- dsp$dominant_a == dsp$dominant_b
for (m in c("surfscape_sr1", "terra_moran", "terra_geary", "surfscape_gcor", "surfscape_gcon",
            "glcmtex_prob_correlation", "glcmtex_prob_contrast", "surfscape_sdq", "surfscape_slac")) {
  x <- dsp[dsp$metric == m, ]
  key <- sub("^surfscape_", "", m)
  add(paste0("share_space_", key), pc(pooled(x$composition, x$configuration)),
      "decomposition_space_landscapes.csv")
  add(paste0("share_space_same_", key), pc(pooled(x$composition[x$same], x$configuration[x$same])),
      "decomposition_space_landscapes.csv")
  add(paste0("share_space_diff_", key), pc(pooled(x$composition[!x$same], x$configuration[!x$same])),
      "decomposition_space_landscapes.csv")
}
dsw <- tab("decomposition_space_windows.csv")
dsw$same <- dsw$stratum_a == dsw$stratum_b
for (m in c("surfscape_sr1", "terra_moran", "surfscape_gcor", "surfscape_gcon",
            "glcmtex_prob_correlation", "surfscape_sdq", "surfscape_slac")) {
  x <- dsw[dsw$metric == m, ]
  key <- sub("^surfscape_", "", m)
  add(paste0("share_wpairs_", key), pc(pooled(x$composition, x$configuration)),
      "decomposition_space_windows.csv")
}
add("n_window_pairs", length(unique(paste(dsw$a, dsw$b))), "decomposition_space_windows.csv")
sc <- tab("decomposition_time_scale.csv")
for (m in c("sr1", "gcor", "gcon", "sdq", "slac")) for (w in c(5, 61)) {
  add(sprintf("scale_%s_w%d", m, w), pc(median(sc$share_config[sc$metric == m & sc$w == w],
                                               na.rm = TRUE)), "decomposition_time_scale.csv")
}

## checks of the decomposition
ck <- tab("decomposition_check_simulated.csv")
rel <- ck$max_residual / ck$mad_total
add("decomp_max_rel_residual", sci(max(rel[is.finite(rel) & ck$mad_total > 0])),
    "decomposition_check_simulated.csv")
lim1 <- ck[ck$lambda == 0, ]
add("decomp_lim_config_max", sci(max(lim1$max_abs_config / pmax(lim1$mad_total, 1e-300))),
    "decomposition_check_simulated.csv")
tie <- tab("decomposition_check_ties.csv")
trel <- abs(tie$config_random - tie$config_first) / abs(tie$total)
add("ties_max_rel", sci(max(trel[is.finite(trel)])), "decomposition_check_ties.csv")
add("ties_median_2013", round(median(tie$ties_2013[!duplicated(tie$landscape)])), "decomposition_check_ties.csv")

out <- do.call(rbind, nums)
stopifnot(!anyDuplicated(out$key))
write.csv(out, here("output", "tables", "numbers.csv"), row.names = FALSE, fileEncoding = "UTF-8")
message(nrow(out), " numbers written")
