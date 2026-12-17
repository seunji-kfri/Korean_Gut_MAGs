#!/usr/bin/env Rscript
# 90_ena_inventory.R
#
# What is already registered in ENA under our study, and how is it organised.
#
# This has to run before anything is prepared for submission. A MAG record
# carries a "sample derived from" field pointing at the metagenome sample it was
# assembled from, and that pointer has to be a real accession. Two layouts are
# possible and they lead to different submissions:
#
#   one sample per subject, two runs (Illumina and Nanopore)
#     the MAG points at that single sample. clean.
#
#   two samples per subject, one per platform
#     a hybrid MAG derives from both, and ENA takes one pointer. we then have to
#     decide which, and say so in the paper.
#
# The script also builds the map from our subject IDs to ENA sample accessions,
# which does not currently exist anywhere.
#
# Needs network access to www.ebi.ac.uk. Run it on a machine that has it.
#
# usage: Rscript 90_ena_inventory.R PRJEBxxxxx

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
STUDY <- args[1]
if (is.na(STUDY) || !nzchar(STUDY)) {
  stop("usage: Rscript 90_ena_inventory.R PRJEBxxxxx")
}

ROOT <- path.expand("~/Analysis/CRISPRome")
INP  <- file.path(ROOT, "inputs")
SUB  <- file.path(ROOT, "submission")
dir.create(SUB, showWarnings = FALSE, recursive = TRUE)
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ------------------------------------------------------------- 1. 조회 ----
hr(paste("ENA 조회:", STUDY))

fields <- paste(c("run_accession", "sample_accession", "secondary_sample_accession",
                  "sample_alias", "sample_title", "experiment_accession",
                  "instrument_platform", "instrument_model", "library_layout",
                  "library_strategy", "library_source", "read_count",
                  "base_count", "fastq_ftp", "scientific_name",
                  "collection_date", "country"), collapse = ",")

url <- sprintf(
  "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=%s&result=read_run&fields=%s&format=tsv&limit=0",
  STUDY, fields)

dest <- file.path(SUB, "ena_read_run.tsv")
ok <- tryCatch({
  download.file(url, dest, quiet = TRUE)
  TRUE
}, error = function(e) {
  say("조회 실패: %s", conditionMessage(e))
  FALSE
})
if (!ok || !file.exists(dest) || file.size(dest) < 100) {
  say("이 기계에서 www.ebi.ac.uk 에 못 붙는 것 같다.")
  say("브라우저에서 아래를 열어 저장한 뒤 %s 에 두고 다시 실행할 것", dest)
  say("")
  say("%s", url)
  quit(status = 1)
}

r <- fread(dest)
say("run %d 건", nrow(r))

## --------------------------------------------------------- 2. 구조 판정 ----
hr("2. sample 과 run 의 관계")

say("플랫폼별 run 수")
print(r[, .N, by = .(instrument_platform, instrument_model)])

per_sample <- r[, .(n_run = .N,
                    platforms = paste(sort(unique(instrument_platform)), collapse = "+")),
                by = .(sample_accession, sample_alias)]
say("\nsample %d 개", nrow(per_sample))
print(per_sample[, .N, by = .(n_run, platforms)])

both <- per_sample[grepl("\\+", platforms)]
say("\n한 sample 아래 두 플랫폼이 함께: %d 개", nrow(both))
if (nrow(both) > 0) {
  say("구조 A. MAG 의 sample derived from 은 그 sample 하나를 가리키면 된다")
}
if (nrow(both) == 0) {
  say("구조 B. 플랫폼마다 sample 이 따로다.")
  say("  하이브리드 MAG 은 두 리드 세트에서 나왔으므로 어느 쪽을 가리킬지 정해야 한다.")
  say("  관행은 short read sample 을 쓰고 Methods 에 두 accession 을 모두 적는 것이다.")
}

## --------------------------------------------- 3. 우리 ID 와 맞춰보기 ----
hr("3. 우리 subject ID 와 대조")

meta <- fread(file.path(INP, "sample_meta.csv"))
setnames(meta, names(meta)[1], "sample_id")
excl <- trimws(readLines(file.path(ROOT, "excluded_20_pooled.txt")))
excl <- excl[nzchar(excl)]
ours <- setdiff(as.character(meta$sample_id), excl)
say("분석에 쓴 subject %d 명", length(ours))

# the alias is whatever was typed at submission time, so the subject ID may sit
# inside it rather than equal it. both are tried before giving up.
r[, alias_chr := as.character(sample_alias)]
exact <- intersect(ours, unique(r$alias_chr))
say("alias 가 subject ID 와 정확히 같은 것: %d", length(exact))

hit <- sapply(ours, function(s) {
  any(grepl(s, r$alias_chr, fixed = TRUE)) ||
    any(grepl(s, as.character(r$sample_title), fixed = TRUE))
})
say("alias 나 title 어딘가에 subject ID 가 들어 있는 것: %d", sum(hit))

if (sum(hit) < length(ours)) {
  say("\n찾지 못한 subject (앞 20개)")
  print(head(names(hit)[!hit], 20))
  say("직접 대조표를 만들어야 한다. ENA 의 alias 규칙을 확인할 것")
}

## ------------------------------------------------------------ 4. 대조표 ----
hr("4. subject 와 accession 대조표")

# built one subject at a time so that a subject matching several samples is
# visible as several rows rather than silently collapsing
mapl <- rbindlist(lapply(ours, function(s) {
  idx <- grepl(s, r$alias_chr, fixed = TRUE) |
    grepl(s, as.character(r$sample_title), fixed = TRUE)
  if (!any(idx)) {
    return(data.table(subject = s, sample_accession = NA_character_,
                      secondary_sample_accession = NA_character_,
                      sample_alias = NA_character_,
                      instrument_platform = NA_character_,
                      run_accession = NA_character_))
  }
  cbind(subject = s, r[idx, .(sample_accession, secondary_sample_accession,
                              sample_alias, instrument_platform, run_accession)])
}))

fwrite(mapl, file.path(SUB, "subject_to_ena_run.csv"))
say("run 수준 대조표: %s (%d 행)",
    file.path(SUB, "subject_to_ena_run.csv"), nrow(mapl))

samp <- unique(mapl[!is.na(sample_accession),
                    .(subject, sample_accession, secondary_sample_accession,
                      sample_alias, instrument_platform)])
wide <- dcast(samp, subject ~ instrument_platform,
              value.var = "sample_accession",
              fun.aggregate = function(x) paste(unique(x), collapse = ";"))
fwrite(wide, file.path(SUB, "subject_to_ena_sample.csv"))
say("sample 수준 대조표: %s (%d 행)",
    file.path(SUB, "subject_to_ena_sample.csv"), nrow(wide))
print(head(wide, 5))

miss <- mapl[is.na(sample_accession), unique(subject)]
if (length(miss) > 0) {
  say("\n*** accession 을 못 찾은 subject %d 명 ***", length(miss))
  say("이 사람들의 MAG 은 sample derived from 을 채울 수 없다.")
  writeLines(miss, file.path(SUB, "subjects_without_accession.txt"))
  say("목록: %s", file.path(SUB, "subjects_without_accession.txt"))
}
if (length(miss) == 0) {
  say("\n204 명 모두 accession 이 있다. MAG 기탁 준비로 넘어갈 수 있다")
}

say("")
say("다음: Rscript 91_ena_mag_manifest.R")
