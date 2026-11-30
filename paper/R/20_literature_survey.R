## Survey of how surface metrics are interpreted in the literature: all works
## in OpenAlex that cite McGarigal et al. (2009), which introduced surface
## metrics to landscape ecology, or Smith et al. (2021), the geodiv package.
## The records and their abstracts are saved with the date of retrieval; the
## abstracts are screened by keyword and the screened abstracts are coded by
## hand (output/survey/survey_coding.csv, see the codebook in that file).

library(here)
library(jsonlite)
library(curl)

dir.create(here("output", "survey"), showWarnings = FALSE)
dir.create(here("data", "raw", "survey"), showWarnings = FALSE)
raw_file <- here("data", "raw", "survey", "openalex_citing_works.rds")
anchors <- c(mcgarigal2009 = "W2161992104", smith2021 = "W3186333680")

if (!file.exists(raw_file)) {
  sel <- "id,doi,display_name,publication_year,type,language,primary_location,authorships,abstract_inverted_index"
  recs <- list()
  for (a in names(anchors)) {
    page <- 1L
    repeat {
      url <- sprintf("https://api.openalex.org/works?filter=cites:%s&per-page=200&page=%d&select=%s",
                     anchors[[a]], page, sel)
      res <- fromJSON(rawToChar(curl_fetch_memory(url)$content), simplifyVector = FALSE)
      if (!is.null(res$error)) stop("OpenAlex: ", res$error, " - ", res$message)
      for (w in res$results) { w$anchor <- a; recs[[length(recs) + 1L]] <- w }
      if (!length(res$results) || page * 200L >= res$meta$count) break
      page <- page + 1L
      Sys.sleep(0.2)
    }
  }
  saveRDS(list(retrieved = format(Sys.time(), "%Y-%m-%d %H:%M %Z"), records = recs), raw_file)
}
raw <- readRDS(raw_file)

abstract_of <- function(ii) {
  if (is.null(ii) || !length(ii)) return(NA_character_)
  pos <- unlist(lapply(names(ii), function(wd) setNames(unlist(ii[[wd]]), rep(wd, length(ii[[wd]])))))
  paste(names(pos)[order(pos)], collapse = " ")
}
nz <- function(x) if (is.null(x)) NA else x
tab <- do.call(rbind, lapply(raw$records, function(w) data.frame(
  id = sub("https://openalex.org/", "", w$id), doi = nz(w$doi), year = nz(w$publication_year),
  type = nz(w$type), language = nz(w$language),
  source = nz(w$primary_location$source$display_name), title = nz(w$display_name),
  first_author = if (length(w$authorships)) nz(w$authorships[[1]]$author$display_name) else NA,
  n_authors = length(w$authorships),
  anchor = w$anchor, abstract = abstract_of(w$abstract_inverted_index))))
tab <- aggregate(anchor ~ id + doi + year + type + language + source + title + first_author +
                   n_authors + abstract,
                 data = transform(tab, abstract = ifelse(is.na(abstract), "", abstract),
                                  first_author = ifelse(is.na(first_author), "", first_author),
                                  source = ifelse(is.na(source), "", source),
                                  doi = ifelse(is.na(doi), "", doi),
                                  language = ifelse(is.na(language), "", language)),
                 FUN = function(x) paste(sort(unique(x)), collapse = "+"))
## abstracts missing from OpenAlex are taken from Crossref where the
## publisher has deposited one
cr_file <- here("data", "raw", "survey", "crossref_abstracts.rds")
if (!file.exists(cr_file)) {
  need <- tab$doi[!nzchar(tab$abstract) & nzchar(tab$doi)]
  cr <- lapply(need, function(d) {
    u <- paste0("https://api.crossref.org/works/", sub("^https://doi.org/", "", d))
    r <- tryCatch(curl_fetch_memory(u), error = function(e) NULL)
    if (is.null(r) || r$status_code != 200) return(NA_character_)
    a <- fromJSON(rawToChar(r$content))$message$abstract
    Sys.sleep(0.1)
    if (is.null(a)) NA_character_ else a
  })
  saveRDS(list(retrieved = format(Sys.time(), "%Y-%m-%d %H:%M %Z"),
               doi = need, abstract = unlist(cr)), cr_file)
}
cr <- readRDS(cr_file)
clean_jats <- function(x) trimws(gsub("\\s+", " ", gsub("<[^>]+>", " ", x)))
k <- match(tab$doi, cr$doi)
fill <- !nzchar(tab$abstract) & !is.na(k) & !is.na(cr$abstract[k])
tab$abstract_source <- ifelse(nzchar(tab$abstract), "OpenAlex", "")
tab$abstract[fill] <- clean_jats(cr$abstract[k[fill]])
tab$abstract_source[fill] <- "Crossref"
tab$abstract <- sub("^(Abstract|ABSTRACT)\\s*", "", tab$abstract)

comp_terms <- c("\\bSa\\b", "\\bSq\\b", "\\bSsk\\b", "\\bSku\\b", "\\bS10z\\b", "\\bSz\\b",
                "\\bSbi\\b", "\\bSci\\b", "\\bSvi\\b", "\\bSpk\\b", "\\bSvk\\b",
                "amplitude", "roughness", "skewness", "kurtosis")
conf_terms <- c("configur", "arrangement", "fragment", "spatial pattern", "spatial structure",
                "aggregat", "clump", "connectiv", "spatial organi", "patchiness", "texture")
hit <- function(x, terms) vapply(x, function(s) any(vapply(terms, function(t)
  grepl(t, s, ignore.case = !grepl("^\\\\b", t), perl = TRUE), logical(1))), logical(1))
tab$has_abstract <- nchar(tab$abstract) > 100
tab$surface_metric_term <- grepl("surface metric|gradient surface|surface metrolog", tab$abstract,
                                 ignore.case = TRUE)
tab$compositional_metric_named <- hit(tab$abstract, comp_terms)
tab$configuration_term <- hit(tab$abstract, conf_terms)
tab$screened <- tab$has_abstract & tab$type == "article" &
  (tab$surface_metric_term | tab$compositional_metric_named)
write.csv(tab, here("output", "survey", "survey_records.csv"), row.names = FALSE)
flow <- data.frame(
  step = c("records retrieved (both anchors, deduplicated)", "journal articles",
           "with abstract", "abstract mentions surface metrics or names a compositional metric",
           "of which also a configurational term"),
  n = c(nrow(tab), sum(tab$type == "article"), sum(tab$type == "article" & tab$has_abstract),
        sum(tab$screened), sum(tab$screened & tab$configuration_term)))
flow$retrieved <- raw$retrieved
write.csv(flow, here("output", "survey", "survey_flow.csv"), row.names = FALSE)
print(flow)

## coded abstracts (coding by hand, data/survey/survey_coding.csv); every
## excerpt must occur verbatim in the abstract
cod <- read.csv(here("data", "survey", "survey_coding.csv"))
stopifnot(setequal(cod$id, tab$id[tab$screened]))
cod <- merge(cod, tab[, c("id", "doi", "year", "source", "first_author", "n_authors", "abstract")],
             by = "id")
inc <- cod$included == "yes"
cod$excerpt_verbatim <- NA
cod$excerpt_verbatim[inc] <- mapply(function(e, a) grepl(e, a, fixed = TRUE),
                                    cod$excerpt[inc], cod$abstract[inc])
stopifnot(all(cod$excerpt_verbatim[inc]))
cod$abstract <- NULL
write.csv(cod[order(cod$included != "yes", cod$year), ],
          here("output", "survey", "survey_coded.csv"), row.names = FALSE)
print(table(cod$interpretation[inc]))
