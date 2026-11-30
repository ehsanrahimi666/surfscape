## Pools the units of work of the benchmark (08), the graded tests (09) and
## the extent and grain analysis (10) and writes tidy tables. Responses are
## recomputed on the pooled windows; per-stratum results use the windows of
## each land-cover stratum.

source(here::here("R", "common.R"))

read_units <- function(pattern) {
  f <- list.files(here("output", "rds", "units"), pattern = pattern, full.names = TRUE)
  lapply(f, readRDS)
}

## keep a subset of the windows of a benchmark computed with details = TRUE
subset_bench <- function(b, keep) {
  v <- b$values
  v$obs <- v$obs[keep, , drop = FALSE]
  if (!is.null(v$perm)) v$perm <- v$perm[keep, , , drop = FALSE]
  for (tt in names(v$tests)) {
    v$tests[[tt]]$obs <- v$tests[[tt]]$obs[keep, , drop = FALSE]
    v$tests[[tt]]$pert <- v$tests[[tt]]$pert[keep, , drop = FALSE]
  }
  for (tt in names(v$magnitude)) v$magnitude[[tt]] <- v$magnitude[[tt]][keep]
  s <- b$settings
  r <- surfscape:::.ss_bench_stats(v, s$tests, s$tol, s$alpha)
  s$n <- sum(keep)
  out <- list(summary = surfscape:::.ss_bench_summary(r, s$tests), responses = r,
              cells = b$cells[keep], settings = s, values = v)
  class(out) <- "ss_benchmark"
  out
}
prefix <- function(d, set) {
  if (grepl("^builtin", set)) d$metric <- paste0("surfscape_", d$metric)
  d
}
bind_fill <- function(lst) {
  lst <- lst[!vapply(lst, is.null, logical(1))]
  cols <- unique(unlist(lapply(lst, names)))
  do.call(rbind, lapply(lst, function(d) {
    for (k in setdiff(cols, names(d))) d[[k]] <- NA
    d[cols]
  }))
}
tidy <- function(b, set, ...) {
  lab <- list(...)
  list(responses = cbind(as.data.frame(lab), set = set, protocol = b$settings$protocol,
                         prefix(b$responses, set)),
       summary = cbind(as.data.frame(lab), set = set, protocol = b$settings$protocol,
                       prefix(b$summary, set)))
}

## ---- main benchmark ---------------------------------------------------------
ws <- window_samples()
ws <- ws[ws$set == "bench15", ]
bu <- read_units("^bench_")
type <- vapply(bu, function(u) u$unit$type, character(1))
sim_range <- vapply(bu, function(u) if (u$unit$type == "sim")
  sprintf("r%02d", sim_table()$range[sim_table()$id == u$unit$id]) else "ndvi", character(1))
sets <- names(bu[[1]]$results)
res <- list(); summ <- list(); obs <- list()
for (pool in sort(unique(sim_range))) {
  idx <- which(sim_range == pool)
  for (s in sets) {
    cb <- ss_benchmark_combine(lapply(bu[idx], function(u) u$results[[s]]))
    t1 <- tidy(cb, s, pool = pool, stratum = "all", n_windows = cb$settings$n)
    res[[length(res) + 1L]] <- t1$responses; summ[[length(summ) + 1L]] <- t1$summary
    if (cb$settings$protocol == "fixed") {
      o <- cb$values$obs
      colnames(o) <- if (grepl("^builtin", s)) paste0("surfscape_", colnames(o)) else colnames(o)
      obs[[pool]] <- if (is.null(obs[[pool]])) o else cbind(obs[[pool]], o)
    }
    if (pool == "ndvi") {
      st <- unlist(lapply(bu[idx], function(u)
        ws$stratum[match(paste(u$unit$id, u$cells), paste(ws$landscape, ws$cell_in_landscape))]))
      if (anyNA(st)) stop("windows without stratum")
      for (k in STRATA) {
        if (sum(st == k) < 2L) next
        sb <- subset_bench(cb, st == k)
        t2 <- tidy(sb, s, pool = pool, stratum = k, n_windows = sum(st == k))
        res[[length(res) + 1L]] <- t2$responses; summ[[length(summ) + 1L]] <- t2$summary
      }
      if (s == sets[1]) {
        win_ids <- unlist(lapply(bu[idx], function(u) paste(u$unit$id, u$cells)))
        saveRDS(data.frame(window = win_ids, stratum = st),
                here("output", "rds", "benchmark_ndvi_window_ids.rds"))
      }
    }
  }
}
write.csv(bind_fill(res), here("output", "tables", "benchmark_main_responses.csv"), row.names = FALSE)
write.csv(bind_fill(summ), here("output", "tables", "benchmark_main_summary.csv"), row.names = FALSE)
saveRDS(obs, here("output", "rds", "benchmark_main_observed.rds"))
logs <- bind_fill(lapply(bu, function(u) if (nrow(u$log)) cbind(unit = u$unit$unit, u$log)))
if (!is.null(logs)) write.csv(aggregate(n ~ metric + type + message, logs, sum),
                              here("logs", "benchmark_main_external_log.csv"), row.names = FALSE)
timing <- do.call(rbind, lapply(bu, function(u)
  data.frame(unit = u$unit$unit, set = names(u$results),
             seconds = vapply(u$results, `[[`, numeric(1), "elapsed"))))
write.csv(timing, here("logs", "benchmark_main_timing.csv"), row.names = FALSE)

## ---- graded tests -------------------------------------------------------------
su <- read_units("^strength_")
if (length(su)) {
  lv <- su[[1]]$levels
  rows <- list()
  kinds <- unique(vapply(su[[1]]$results, function(r) paste(r$set, r$kind, r$level), character(1)))
  for (pool in c("ndvi", "sim")) {
    us <- su[vapply(su, function(u) u$unit$type == pool, logical(1))]
    if (!length(us)) next
    for (key in kinds) {
      parts <- lapply(us, function(u) {
        k <- which(vapply(u$results, function(r) paste(r$set, r$kind, r$level), character(1)) == key)
        if (length(k)) u$results[[k]]$b else NULL
      })
      parts <- parts[!vapply(parts, is.null, logical(1))]
      if (!length(parts)) next
      first <- us[[1]]$results[[which(vapply(us[[1]]$results, function(r)
        paste(r$set, r$kind, r$level), character(1)) == key)]]
      cb <- ss_benchmark_combine(parts)
      r <- prefix(cb$responses, first$set)
      r$test[first$kind == "composition" & r$test == "target"] <- "reshape"
      r$test[first$kind == "observed"] <- "observed"
      r$strength <- NA_real_
      r$strength[r$test == "permute"] <- first$level
      r$strength[r$test == "shift"] <- lv$shift[first$level]
      r$strength[r$test == "scale"] <- lv$scale[first$level]
      r$strength[r$test %in% c("reshape", "observed")] <- lv$weight[first$level]
      r$level <- if (first$kind == "permute") match(first$level, lv$perm) else first$level
      rows[[length(rows) + 1L]] <- cbind(pool = pool, set = first$set, n_windows = cb$settings$n, r)
    }
  }
  write.csv(do.call(rbind, rows), here("output", "tables", "strength_responses.csv"), row.names = FALSE)
}

## ---- extent and grain ---------------------------------------------------------
eu <- read_units("^(extent|grain)_")
if (length(eu)) {
  rows <- list(); srows <- list()
  grp <- vapply(eu, function(u) if (u$unit$type == "sim")
    sprintf("r%02d", sim_table()$range[sim_table()$id == u$unit$id]) else u$unit$type, character(1))
  for (g in unique(grp)) {
    ug <- eu[grp == g]
    scales <- unique(unlist(lapply(ug, function(u) names(u$results))))
    for (sc in scales) {
      for (s in names(ug[[1]]$results[[1]])) {
        parts <- lapply(ug, function(u) u$results[[sc]][[s]])
        parts <- parts[!vapply(parts, is.null, logical(1))]
        cb <- ss_benchmark_combine(parts)
        pool <- if (g == "ndvi" || g == "grain") "ndvi" else g
        grain <- if (g == "grain") as.integer(sub("^g(\\d+)_.*", "\\1", sc)) else 30L
        wlab <- if (g == "grain") sub("^g\\d+_", "", sc) else sc
        t1 <- tidy(cb, s, pool = pool, grain = grain, scale = wlab, n_windows = cb$settings$n)
        rows[[length(rows) + 1L]] <- t1$responses; srows[[length(srows) + 1L]] <- t1$summary
      }
    }
  }
  write.csv(bind_fill(rows), here("output", "tables", "extent_grain_responses.csv"), row.names = FALSE)
  write.csv(bind_fill(srows), here("output", "tables", "extent_grain_summary.csv"), row.names = FALSE)
}
message("combined: ", length(bu), " benchmark units, ", length(su), " strength units, ",
        length(eu), " extent/grain units")
