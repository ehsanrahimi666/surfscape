## Tables for the manuscript, written as CSV files and as Markdown tables
## (output/manuscript_tables) that are inserted into the manuscript source.

source(here::here("R", "common.R"))

tab_dir <- here("output", "tables")
md_dir <- here("output", "manuscript_tables")
dir.create(md_dir, showWarnings = FALSE, recursive = TRUE)

fmt_sig <- function(x, d = 2) {
  out <- ifelse(is.na(x), "", formatC(signif(x, d), format = "fg", digits = d, flag = "#"))
  out[!is.na(x) & x == 0] <- "0"
  out <- sub("\\.$", "", trimws(out))
  gsub("-", "−", out, fixed = TRUE)
}
fmt_f <- function(x, d = 2) {
  out <- ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
  gsub("-", "−", trimws(out), fixed = TRUE)
}
fmt_pct <- function(x, d = 0) ifelse(is.na(x), "", formatC(100 * x, format = "f", digits = d))
md_table <- function(df, file) {
  writeLines(md_lines(df), file.path(md_dir, file), useBytes = TRUE)
  write.csv(df, file.path(tab_dir, sub("\\.md$", ".csv", paste0("ms_", file))), row.names = FALSE)
}
md_lines <- function(df) {
  df[] <- lapply(df, function(v) gsub("|", "/", trimws(as.character(v)), fixed = TRUE))
  stopifnot(!any(grepl("|", names(df), fixed = TRUE)))
  hdr <- paste0("| ", paste(names(df), collapse = " | "), " |")
  ## relative column widths in the Word file follow the number of dashes: the
  ## approximate width in points of the longest header word, or of the longest
  ## cell up to 80 points, plus the cell margins
  pt <- function(x) vapply(strsplit(x, ""), function(ch)
    sum(ifelse(grepl("[A-Z0-9]", ch), 6.5, ifelse(grepl("[a-z]", ch), 4.8, 3))), 0)
  widths <- vapply(seq_along(df), function(j) {
    hw <- max(pt(strsplit(names(df)[j], " ", fixed = TRUE)[[1]]))
    cw <- min(80, max(pt(df[[j]]), 0))
    as.integer(ceiling(max(hw + 20, cw + 12) / 4))
  }, 1L)
  sep <- paste0("|", paste(strrep("-", widths), collapse = "|"), "|")
  body <- apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  c(hdr, sep, body)
}
need <- function(f) {
  p <- file.path(tab_dir, f)
  if (!file.exists(p)) stop("missing input: ", f)
  read.csv(p)
}

catalogue <- need("metric_catalogue.csv")
catalogue$family <- factor(vapply(catalogue$implementation, family_of, ""), FAMILIES)
catalogue <- catalogue[order(catalogue$family, seq_len(nrow(catalogue))), ]
write.csv(catalogue, file.path(tab_dir, "metric_catalogue_families.csv"), row.names = FALSE)

summ <- need("benchmark_main_summary.csv")
resp <- need("benchmark_main_responses.csv")
abbr <- c(compositional = "C", configurational = "K", mixed = "M", unresponsive = "U")
cls_of <- function(m, pool, protocol = "fixed", stratum = "all") {
  x <- summ$category[summ$metric == m & summ$pool == pool & summ$protocol == protocol &
                       summ$stratum == stratum]
  if (length(x)) x[1] else NA_character_
}
count_cks <- function(v) {
  v <- v[!is.na(v)]
  sprintf("%d / %d / %d", sum(v == "compositional"), sum(v == "configurational"), sum(v == "mixed"))
}
pools <- c("r03", "r10", "r30", "ndvi")
pool_lab <- c(r03 = "Simulated, range 3", r10 = "Simulated, range 10", r30 = "Simulated, range 30",
              ndvi = "NDVI")

## ---- Table 2: expected and observed classification by family -----------------
t2 <- do.call(rbind, lapply(FAMILIES, function(f) {
  sel <- catalogue$family == f
  m <- catalogue$implementation[sel]
  binned <- any(catalogue$binned[sel])
  row <- data.frame(Family = f, n = length(m),
                    `Expected, fixed range` = count_cks(catalogue$expected_fixed[sel]),
                    check.names = FALSE)
  for (p in pools) row[[pool_lab[[p]]]] <- count_cks(vapply(m, cls_of, "", pool = p))
  row[["Expected, own range"]] <- if (binned)
    count_cks(catalogue$expected_own[sel & catalogue$binned]) else "–"
  row[["NDVI, own range"]] <- if (binned)
    count_cks(vapply(m[catalogue$binned[sel]], cls_of, "", pool = "ndvi", protocol = "own")) else "–"
  row
}))
tot <- data.frame(Family = "All", n = nrow(catalogue),
                  `Expected, fixed range` = count_cks(catalogue$expected_fixed), check.names = FALSE)
for (p in pools) tot[[pool_lab[[p]]]] <- count_cks(vapply(catalogue$implementation, cls_of, "", pool = p))
tot[["Expected, own range"]] <- count_cks(catalogue$expected_own[catalogue$binned])
tot[["NDVI, own range"]] <- count_cks(vapply(catalogue$implementation[catalogue$binned], cls_of, "",
                                             pool = "ndvi", protocol = "own"))
md_table(rbind(t2, tot), "table2.md")

## implementations whose observed class differs from the expected class
dev <- list()
for (i in seq_len(nrow(catalogue))) {
  m <- catalogue$implementation[i]
  for (p in pools) for (pr in c("fixed", "own")) {
    if (pr == "own" && !catalogue$binned[i]) next
    strata <- if (p == "ndvi") c("all", STRATA) else "all"
    for (st in strata) {
      o <- cls_of(m, p, pr, st)
      e <- if (pr == "fixed") catalogue$expected_fixed[i] else catalogue$expected_own[i]
      if (!is.na(o) && o != e) dev[[length(dev) + 1L]] <- data.frame(
        implementation = m, pool = p, protocol = pr, stratum = st, expected = e, observed = o)
    }
  }
}
dev <- if (length(dev)) do.call(rbind, dev) else
  data.frame(implementation = character(), pool = character(), protocol = character(),
             stratum = character(), expected = character(), observed = character())
write.csv(dev, file.path(tab_dir, "classification_deviations.csv"), row.names = FALSE)

## ---- Table A1: catalogue ---------------------------------------------------------
a1 <- data.frame(Implementation = impl_label(catalogue$implementation),
                 Function = catalogue$call, Settings = catalogue$settings,
                 Basis = catalogue$basis,
                 `Expected class (fixed / own range)` = ifelse(
                   !catalogue$binned, catalogue$expected_fixed,
                   paste(catalogue$expected_fixed, "/", catalogue$expected_own)),
                 check.names = FALSE)
md_table(a1, "tableA1.md")

## ---- Table A2: classes of every implementation ----------------------------------
a2 <- data.frame(Implementation = impl_label(catalogue$implementation), check.names = FALSE)
a2[["Exp."]] <- abbr[catalogue$expected_fixed]
for (p in c("r03", "r10", "r30")) a2[[p]] <- abbr[vapply(catalogue$implementation, cls_of, "", pool = p)]
a2[["NDVI"]] <- abbr[vapply(catalogue$implementation, cls_of, "", pool = "ndvi")]
for (st in STRATA) a2[[st]] <- abbr[vapply(catalogue$implementation, cls_of, "", pool = "ndvi",
                                           stratum = st)]
a2[["Exp. (own)"]] <- ifelse(catalogue$binned, abbr[catalogue$expected_own], "")
a2[["NDVI (own)"]] <- ifelse(catalogue$binned, abbr[vapply(catalogue$implementation, cls_of, "",
                                                           pool = "ndvi", protocol = "own")], "")
a2[is.na(a2)] <- ""
md_table(a2, "tableA2.md")

## ---- Table A3: responses and ratios at matched magnitude ----------------------------
r_of <- function(m, pool, test, stratum = "all") {
  x <- resp[resp$metric == m & resp$pool == pool & resp$protocol == "fixed" &
              resp$stratum == stratum & resp$test == test, ]
  if (!nrow(x)) return(NA_real_)
  if (x$invariant[1]) 0 else x$response[1]
}
cmax_of <- function(m, pool) {
  v <- vapply(c("shift", "scale", "reshape", "target"), function(t) r_of(m, pool, t), 0)
  if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
}
ratios <- if (file.exists(file.path(tab_dir, "strength_ratios.csv"))) need("strength_ratios.csv") else NULL
ratio_of <- function(m, pool, mag = 0.3) {
  if (is.null(ratios)) return(NA_real_)
  x <- ratios$ratio[ratios$metric == m & ratios$pool == pool & abs(ratios$magnitude - mag) < 1e-9]
  if (length(x)) x[1] else NA_real_
}
sig <- summ[summ$protocol == "fixed" & summ$stratum == "all", ]
a3 <- data.frame(Implementation = impl_label(catalogue$implementation), check.names = FALSE)
a3[["Perm., r10"]] <- fmt_sig(vapply(catalogue$implementation, r_of, 0, pool = "r10", test = "permute"))
a3[["Comp., r10"]] <- fmt_sig(vapply(catalogue$implementation, cmax_of, 0, pool = "r10"))
a3[["Perm., NDVI"]] <- fmt_sig(vapply(catalogue$implementation, r_of, 0, pool = "ndvi", test = "permute"))
a3[["Comp., NDVI"]] <- fmt_sig(vapply(catalogue$implementation, cmax_of, 0, pool = "ndvi"))
a3[["Signif., NDVI"]] <- fmt_f(sig$signif[match(paste("ndvi", catalogue$implementation),
                                                paste(sig$pool, sig$metric))], 2)
a3[["Ratio 0.3, r10"]] <- fmt_sig(vapply(catalogue$implementation, ratio_of, 0, pool = "sim"))
a3[["Ratio 0.4, r10"]] <- fmt_sig(vapply(catalogue$implementation, ratio_of, 0, pool = "sim", mag = 0.4))
a3[["Ratio 0.3, NDVI"]] <- fmt_sig(vapply(catalogue$implementation, ratio_of, 0, pool = "ndvi"))
a3[["Ratio 0.4, NDVI"]] <- fmt_sig(vapply(catalogue$implementation, ratio_of, 0, pool = "ndvi", mag = 0.4))
md_table(a3, "tableA3.md")

## ---- Table A4: key subset -----------------------------------------------------------
if (file.exists(file.path(tab_dir, "subset_selected.csv"))) {
  ks <- need("subset_selected.csv")
  role_names <- c(location = "Location of values", spread = "Spread of values",
                  shape = "Shape of the distribution", diversity = "Diversity of values",
                  configuration_autocorrelation = "Arrangement: autocorrelation",
                  configuration_texture = "Arrangement: texture")
  cls <- c(compositional = "C", configurational = "K", mixed = "M")
  a4 <- data.frame(
    Role = role_names[ks$role],
    Implementation = impl_label(ks$metric),
    "Class, fixed range (NDVI / simulated)" = paste(cls[ks$category_ndvi], cls[ks$category_r10], sep = " / "),
    "Class, own range (NDVI / simulated)" = ifelse(is.na(ks$category_ndvi_own), "–",
      paste(cls[ks$category_ndvi_own], cls[ks$category_r10_own], sep = " / ")),
    "Largest absolute ρ, NDVI" = sprintf("%.2f", ks$max_abs_rho_ndvi),
    "Largest absolute ρ, simulated" = sprintf("%.2f", ks$max_abs_rho_sim),
    "Redundant with, NDVI" = vapply(ks$redundant_with_ndvi, function(x)
      if (is.na(x) || !nzchar(x)) "–" else paste(impl_label(strsplit(x, ";")[[1]]), collapse = ", "), ""),
    "Redundant with, simulated" = vapply(ks$redundant_with_sim, function(x)
      if (is.na(x) || !nzchar(x)) "–" else paste(impl_label(strsplit(x, ";")[[1]]), collapse = ", "), ""),
    check.names = FALSE)
  md_table(a4, "tableA4.md")
}

## ---- Table C1: extent (NDVI and simulated, range 10) ---------------------------------
ext_metrics <- c("surfscape_sr1", "terra_moran", "terra_geary", "surfscape_gcor",
                 "glcmtex_prob_correlation", "surfscape_gcon", "glcmtex_prob_contrast",
                 "glcmtex_range_mean", "surfscape_sdq", "surfscape_slac")
if (file.exists(file.path(tab_dir, "extent_grain_bootstrap.csv"))) {
  eb <- need("extent_grain_bootstrap.csv")
  eb <- eb[eb$set != "glcmtex_own", ]
  cell <- function(x) if (!nrow(x) || is.na(x$response[1])) "" else
    sprintf("%s (%s–%s)", fmt_sig(x$response[1]), fmt_sig(x$lo[1]), fmt_sig(x$hi[1]))
  scales <- c(paste0("w", SIZES), "landscape")
  slab <- c(paste(SIZES, "cells"), "landscape")
  c1_part <- function(g) do.call(rbind, lapply(ext_metrics, function(m) {
    row <- data.frame(Implementation = impl_label(m), check.names = FALSE)
    for (k in seq_along(scales)) row[[slab[k]]] <- cell(eb[eb$group == g & eb$scale == scales[k] &
                                                         eb$metric == m & eb$test == "permute", ])
    row
  }))
  c1n <- c1_part("ndvi")
  c1s <- c1_part("r10")
  writeLines(c("(a) NDVI windows", "", md_lines(c1n), "",
               "(b) Simulated landscapes with a range of 10 cells", "", md_lines(c1s)),
             file.path(md_dir, "tableC1.md"), useBytes = TRUE)
  write.csv(rbind(cbind(Data = "NDVI", c1n), cbind(Data = "Simulated, range 10", c1s)),
            file.path(tab_dir, "ms_tableC1.csv"), row.names = FALSE)
  ## grain: 15-cell windows at 30, 60 and 120 m, windows of about 900 m (31 cells
  ## at 30 m, 15 at 60 m, 7 at 120 m) and 7-cell windows at 60 m
  gcols <- list(c(30L, 15L), c(60L, 15L), c(120L, 15L), c(30L, 31L), c(120L, 7L), c(60L, 7L))
  c2 <- do.call(rbind, lapply(ext_metrics, function(m) {
    row <- data.frame(Implementation = impl_label(m), check.names = FALSE)
    for (gw in gcols) {
      g <- gw[1]
      w <- gw[2]
      x <- if (g == 30L) eb[eb$group == "ndvi" & eb$scale == paste0("w", w), ] else
        eb[eb$group == "grain" & eb$scale == sprintf("g%d_w%d", g, w), ]
      row[[sprintf("%d m, %d cells (%s m)", g, w, format(g * w, big.mark = ","))]] <-
        cell(x[x$metric == m & x$test == "permute", ])
    }
    row
  }))
  md_table(c2, "tableC2.md")
}

## ---- Table C3: decomposition of differences at the landscape level ------------------------
share <- function(comp, conf) ifelse(abs(comp) + abs(conf) > 0,
                                     abs(conf) / (abs(comp) + abs(conf)), NA_real_)
dt <- need("decomposition_time_landscape.csv")
dt$share <- share(dt$composition, dt$configuration)
pooled <- function(comp, conf) {
  ok <- is.finite(comp) & is.finite(conf)
  a <- mean(abs(conf[ok])); b <- mean(abs(comp[ok]))
  if (a + b > 0) a / (a + b) else NA_real_
}
dp <- if (file.exists(file.path(tab_dir, "decomposition_space_landscapes.csv")))
  need("decomposition_space_landscapes.csv") else NULL
c3_metrics <- unique(dt$metric[!is.na(dt$share) & dt$share > 1e-6])
c3 <- do.call(rbind, lapply(c3_metrics, function(m) {
  x <- dt[dt$metric == m, ]
  row <- data.frame(Implementation = impl_label(m),
                    `Change, all` = fmt_pct(pooled(x$composition, x$configuration)),
                    check.names = FALSE)
  for (k in c("bare", "cropland", "built-up"))
    row[[paste0("Change, ", k)]] <- fmt_pct(median(x$share[x$dominant == k], na.rm = TRUE))
  if (!is.null(dp)) {
    y <- dp[dp$metric == m, ]
    row[["Between landscapes"]] <- if (nrow(y)) fmt_pct(pooled(y$composition, y$configuration)) else ""
  }
  row
}))
md_table(c3, "tableC3.md")

## ---- Table C4: decomposition across window sizes ------------------------------------------
if (file.exists(file.path(tab_dir, "decomposition_time_scale.csv"))) {
  sp <- need("decomposition_time_scale.csv")
  c4 <- do.call(rbind, lapply(unique(sp$metric), function(m) {
    row <- data.frame(Implementation = impl_label(paste0("surfscape_", m)), check.names = FALSE)
    for (w in SIZES) {
      x <- sp[sp$metric == m & sp$w == w, ]
      row[[paste(w, "cells")]] <- fmt_pct(median(x$share_config, na.rm = TRUE))
    }
    row
  }))
  md_table(c4, "tableC4.md")
}

## ---- Table D2 and D3: messages of other packages, software versions ------------------------
lg <- here("logs", "benchmark_main_external_log.csv")
if (file.exists(lg)) {
  d2 <- read.csv(lg)
  lab <- vapply(d2$metric, function(m) tryCatch(unname(impl_label(m)), error = function(e) m), "")
  if (nrow(d2)) md_table(data.frame(Implementation = lab, Type = d2$type, Message = d2$message,
                                    Occurrences = format(d2$n, big.mark = ","), check.names = FALSE),
                         "tableD2.md")
}
md_table(setNames(software_versions(), c("Software", "Version")), "tableD3.md")

## ---- Table E1: literature survey -------------------------------------------------------------
sc <- read.csv(here("output", "survey", "survey_coded.csv"))
inc <- sc[sc$included == "yes", ]
inc <- inc[order(inc$year, inc$first_author), ]
## citation labels of the included studies (references checked against Crossref)
cite <- c("10.1111/mec.13819" = "Abdel Moniem et al. (2016)",
          "10.1002/ecs2.2189" = "Gallardo-Cruz et al. (2018)",
          "10.3389/fgene.2020.00307" = "Borthwick et al. (2020)",
          "10.1111/2041-210x.13677" = "Smith et al. (2021)",
          "10.1016/j.ecolind.2023.110190" = "Espriella et al. (2023)",
          "10.1016/j.ecolind.2024.112268" = "Guo et al. (2024)",
          "10.1016/j.ecolind.2024.112456" = "Chen et al. (2024)",
          "10.3390/land14020244" = "Rahimi and Jung (2025)",
          "10.1002/ecs2.70172" = "LaRue et al. (2025)",
          "10.1093/jmammal/gyaf057" = "Inman et al. (2025)",
          "10.1007/s10531-026-03421-w" = "Estrada-Villegas et al. (2026)")
doi <- tolower(sub("^https://doi.org/", "", inc$doi))
if (!all(doi %in% names(cite))) stop("survey study without citation label: ",
                                     paste(doi[!doi %in% names(cite)], collapse = ", "))
e1 <- data.frame(Study = unname(cite[doi]),
                 Journal = inc$source, `Metrics named in the abstract` = inc$metrics_in_abstract,
                 `Component to which results are attributed` = inc$interpretation,
                 check.names = FALSE)
md_table(e1, "tableE1.md")

## ---- Table F1: previous and new NDVI surfaces ------------------------------------------------
pp <- need("previous_ndvi_properties.csv")
f1 <- data.frame(Year = pp$year, Surface = pp$surface, Cells = format(pp$n, big.mark = ","),
                 Mean = fmt_f(pp$mean, 3), SD = fmt_f(pp$sd, 3), Skewness = fmt_f(pp$skewness, 2),
                 `Identical neighbours (%)` = fmt_f(100 * pp$identical_neighbours, 4),
                 `Lag-1 autocorrelation` = fmt_f(pp$lag1, 3), `Moran's I` = fmt_f(pp$moran, 3),
                 check.names = FALSE)
md_table(f1, "tableF1.md")

message("tables written to ", md_dir)
