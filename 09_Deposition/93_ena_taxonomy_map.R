#!/usr/bin/env Rscript
# 93_ena_taxonomy_map.R
#
# Resolve an ENA-submittable taxon for every genome in the catalogue.
#
# Why this is needed
#   ENA refuses a MAG whose sample carries a metagenome taxon: "Assembly type:
#   MAG cannot reference a sample having a metagenome taxonomy". The source
#   sample keeps `human gut metagenome`; each MAG needs the taxon of the
#   organism it represents, linked back through `sample derived from`.
#
# The convention, taken from MAGs already deposited in ENA, is to name the genus
# rather than the species: `uncultured Faecalibacterium sp.`, and where the genus
# has no such entry, to climb to family or above: `uncultured Eubacteriales
# bacterium`. Species names are not used.
#
# GTDB names do not map to NCBI directly. Suffixed genera such as Blautia_A are
# splits of one NCBI genus and lose the suffix; placeholder lineages such as
# CAG-170 or UBA6448 have no NCBI counterpart at all and have to climb.
#
# Every lookup is cached, so rerunning is cheap and a failed run resumes.
#
# usage: Rscript 93_ena_taxonomy_map.R
# output: submission/taxon_map.csv          genome_id -> tax_id, scientific_name
#         submission/taxon_lookup_cache.csv  name -> result, reusable

suppressPackageStartupMessages({
  library(data.table)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
SUB  <- file.path(ROOT, "submission")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

CACHE <- file.path(SUB, "taxon_lookup_cache.csv")
FALLBACK_NAME <- "uncultured bacterium"
FALLBACK_TAX  <- "77133"
FALLBACK_ARCH <- c(name = "uncultured archaeon", tax = "115547")

## ------------------------------------------------------------- 조회 ----
cache <- data.table(query = character(), tax_id = character(),
                    sci_name = character(), submittable = character())
if (file.exists(CACHE)) {
  cache <- fread(CACHE, colClasses = "character")
  say("캐시 %d 건", nrow(cache))
}

# a cached miss has to stay a miss for the caller, but it must not be handed back
# as if it were an answer: the caller only climbs to the next rank when tax is
# NA, and a cached empty string is not NA. blanks are normalised here.
blank <- function(x) is.na(x) || !nzchar(x) || identical(x, "NA")

lookup <- function(nm) {
  hit <- cache[query == nm]
  if (nrow(hit) > 0) {
    tx <- hit$tax_id[1]; sc <- hit$sci_name[1]
    if (blank(tx)) {
      return(list(tax = NA_character_, sci = NA_character_))
    }
    return(list(tax = tx, sci = sc))
  }
  u <- sprintf("https://www.ebi.ac.uk/ena/taxonomy/rest/scientific-name/%s",
               URLencode(nm, reserved = TRUE))
  txt <- tryCatch(paste(readLines(u, warn = FALSE), collapse = " "),
                  error = function(e) "", warning = function(w) "")
  tax <- NA_character_; sci <- NA_character_; sub_ <- NA_character_
  if (nzchar(txt) && grepl("taxId", txt)) {
    tax  <- sub('.*"taxId"\\s*:\\s*"([^"]+)".*', "\\1", txt)
    sci  <- sub('.*"scientificName"\\s*:\\s*"([^"]+)".*', "\\1", txt)
    sub_ <- sub('.*"submittable"\\s*:\\s*"([^"]+)".*', "\\1", txt)
    # a taxon that is not submittable is no better than no taxon at all
    if (!identical(sub_, "true") || blank(tax)) {
      tax <- NA_character_; sci <- NA_character_
    }
  }
  cache <<- rbind(cache, data.table(query = nm, tax_id = tax, sci_name = sci,
                                    submittable = sub_))
  Sys.sleep(0.1)
  list(tax = tax, sci = sci)
}

## ------------------------------------------------------------- 입력 ----
hr("1. 카탈로그")
t <- fread(file.path(FUN, "tableS_catalog_9999.csv"))
say("유전체 %d 개", nrow(t))

# GTDB splits one NCBI genus into several and marks them with a suffix, so
# Blautia_A and Blautia_B both resolve to Blautia. placeholder lineages such as
# CAG-170 and UBA6448 are not NCBI names at all and are dropped from the genus
# attempt so the climb starts one rank higher.
strip_gtdb <- function(x) sub("_[A-Z]+$", "", x)
is_placeholder <- function(x) {
  grepl("^(CAG|UBA|UMGS|GCA|CAZ|QAM|DTU|Ga[0-9])", x) | grepl("^[A-Z]+[0-9]", x)
}

for (cc in c("genus", "family", "order", "class", "phylum")) {
  t[[paste0(cc, "_clean")]] <- strip_gtdb(t[[cc]])
}

## ---------------------------------------------------- 후보 이름 만들기 ----
hr("2. 조회할 이름")

# each rank is tried in turn and the first submittable hit wins. the rank that
# succeeded is recorded so the table shows how far each genome had to climb.
cand <- function(row) {
  out <- character(0)
  g <- row$genus_clean
  if (nzchar(g) && !is.na(g) && !is_placeholder(g)) {
    out <- c(out, sprintf("uncultured %s sp.", g))
  }
  for (r in c("family_clean", "order_clean", "class_clean", "phylum_clean")) {
    v <- row[[r]]
    if (nzchar(v) && !is.na(v) && !is_placeholder(v)) {
      out <- c(out, sprintf("uncultured %s bacterium", v))
    }
  }
  out
}

uk <- unique(t[, .(domain, genus_clean, family_clean, order_clean,
                   class_clean, phylum_clean)])
say("고유한 분류 조합 %d 개", nrow(uk))

## ------------------------------------------------------------ 조회 ----
hr("3. ENA taxonomy 조회")
res <- vector("list", nrow(uk))
for (i in seq_len(nrow(uk))) {
  row <- as.list(uk[i])
  got <- NULL
  for (nm in cand(row)) {
    r <- lookup(nm)
    if (!blank(r$tax)) {
      got <- list(tax_id = r$tax, sci_name = r$sci,
                  resolved_rank = sub("uncultured ([^ ]+).*", "\\1", nm))
      break
    }
  }
  if (is.null(got)) {
    fb <- if (identical(row$domain, "Archaea")) FALLBACK_ARCH else
      c(name = FALLBACK_NAME, tax = FALLBACK_TAX)
    got <- list(tax_id = unname(fb["tax"]), sci_name = unname(fb["name"]),
                resolved_rank = "fallback")
  }
  res[[i]] <- cbind(uk[i], as.data.table(got))
  if (i %% 25 == 0) {
    say("  %d / %d", i, nrow(uk))
    fwrite(cache, CACHE)
  }
}
uk <- rbindlist(res)
fwrite(cache, CACHE)

# nothing may leave this step without a taxon. ENA rejects a sample with an empty
# scientific name, and an empty value is harder to notice than a wrong one.
bad <- uk[is.na(tax_id) | tax_id == "" | is.na(sci_name) | sci_name == ""]
if (nrow(bad) > 0) {
  say("*** taxon 이 비어 있는 분류 조합 %d 개. fallback 으로 채운다 ***", nrow(bad))
  uk[is.na(tax_id) | tax_id == "" | is.na(sci_name) | sci_name == "",
     `:=`(tax_id = fifelse(domain == "Archaea", unname(FALLBACK_ARCH["tax"]), FALLBACK_TAX),
          sci_name = fifelse(domain == "Archaea", unname(FALLBACK_ARCH["name"]), FALLBACK_NAME),
          resolved_rank = "fallback")]
}

say("\n해결된 계급")
print(uk[, .N, by = resolved_rank][order(-N)])

## ------------------------------------------------------------ 출력 ----
hr("4. 유전체별 배정")
t <- merge(t, uk[, .(domain, genus_clean, family_clean, order_clean,
                     class_clean, phylum_clean,
                     tax_id, sci_name, resolved_rank)],
           by = c("domain", "genus_clean", "family_clean", "order_clean",
                  "class_clean", "phylum_clean"), all.x = TRUE)

say("유전체별 해결 계급")
print(t[, .N, by = resolved_rank][order(-N)])
say("서로 다른 taxon %d 개", uniqueN(t$tax_id))
say("fallback 으로 간 유전체 %d 개 (%.1f%%)",
    t[resolved_rank == "fallback", .N],
    100 * mean(t$resolved_rank == "fallback"))

say("\n가장 많이 쓰인 taxon 15")
print(t[, .N, by = .(sci_name, tax_id)][order(-N)][1:15])

n_bad <- t[is.na(tax_id) | tax_id == "" | is.na(sci_name) | sci_name == "", .N]
say("")
if (n_bad > 0) {
  say("*** taxon 이 비어 있는 유전체 %d 개. 제출하면 거부된다 ***", n_bad)
  print(t[is.na(tax_id) | tax_id == "", .N, by = .(genus, family)][order(-N)][1:10])
}
if (n_bad == 0) {
  say("모든 유전체에 taxon 이 배정되었다")
}

out <- t[, .(genome_id, tax_id, scientific_name = sci_name, resolved_rank,
             gtdb_genus = genus, gtdb_species = species)]
fwrite(out, file.path(SUB, "taxon_map.csv"))
say("\n저장: taxon_map.csv")

say("")
say("다음: 92_catalog_table_and_ena.R 이 이 표를 읽어 tax_id 와")
say("      scientific_name 을 채우도록 고친 뒤 다시 실행한다")
say("이미 등록한 5 건은 Webin 에서 taxon 을 수정해 재사용한다")
