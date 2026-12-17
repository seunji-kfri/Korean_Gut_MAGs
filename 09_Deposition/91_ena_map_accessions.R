#!/usr/bin/env Rscript
# 91_ena_map_accessions.R
#
# Build the map from our subject IDs to ENA sample accessions, from the Webin
# reports rather than the Portal API. The study is still private, so the Portal
# API returns nothing.
#
# Inputs, downloaded from Webin Reports and placed in submission/:
#   samples-*.csv   id, alias, ..., secondaryId
#   runs-*.csv      id, alias, instrumentModel, studyId, experimentId, sampleId
#
# The reports cover the whole Webin account, so they carry other projects too.
# Runs are filtered by studyId; samples have no study column and are filtered by
# the sample accessions the runs point at.
#
# What this settles
#   whether each subject has one sample carrying both platforms, or one sample
#   per platform. A MAG record takes a single "sample derived from" pointer, so
#   the answer decides what goes in it.
#
# usage: Rscript 91_ena_map_accessions.R ERP176772

suppressPackageStartupMessages({
  library(data.table)
})

args  <- commandArgs(trailingOnly = TRUE)
STUDY <- args[1]
if (is.na(STUDY) || !nzchar(STUDY)) {
  stop("usage: Rscript 91_ena_map_accessions.R ERP176772  (또는 PRJEB93893)")
}

ROOT <- path.expand("~/Analysis/CRISPRome")
INP  <- file.path(ROOT, "inputs")
SUB  <- file.path(ROOT, "submission")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

pick <- function(pat) {
  f <- sort(list.files(SUB, pattern = pat, full.names = TRUE), decreasing = TRUE)
  if (length(f) == 0) {
    stop(sprintf("%s 에 %s 파일이 없다", SUB, pat))
  }
  say("사용: %s", basename(f[1]))
  f[1]
}

## ------------------------------------------------------------- 1. 입력 ----
hr("1. Webin 보고서")
runs <- fread(pick("^runs-.*[.]csv$"))
samp <- fread(pick("^samples-.*[.]csv$"))
say("runs %d, samples %d (계정 전체)", nrow(runs), nrow(samp))

r <- runs[studyId == STUDY]
if (nrow(r) == 0) {
  say("studyId 에 '%s' 가 없다. 파일에 있는 study 는 아래와 같다", STUDY)
  print(runs[, .N, by = studyId][order(-N)])
  quit(status = 1)
}
say("%s 의 run: %d 건", STUDY, nrow(r))
print(r[, .N, by = instrumentModel][order(-N)])

## ------------------------------------------------- 2. run 을 sample 에 ----
hr("2. sample 별 플랫폼 구성")

# GridION and PromethION are Nanopore; anything else here is short read. the
# model list is printed above so an unexpected value is visible rather than
# silently binned as short read.
r[, platform := fifelse(grepl("GridION|PromethION|MinION", instrumentModel),
                        "nanopore", "illumina")]

per <- r[, .(n_run = .N,
             platforms = paste(sort(unique(platform)), collapse = "+")),
         by = sampleId]
say("sample %d 개", nrow(per))
print(per[, .N, by = .(platforms, n_run)][order(-N)])

both <- per[platforms == "illumina+nanopore"]
say("")
say("두 플랫폼이 한 sample 아래: %d", nrow(both))
if (nrow(both) > 0) {
  say("구조 A. MAG 의 sample derived from 은 그 sample 하나를 가리키면 된다")
}
if (nrow(both) == 0) {
  say("구조 B. 플랫폼마다 sample 이 따로다")
  say("  하이브리드 MAG 은 둘 다에서 나왔으나 ENA 는 포인터 하나만 받는다")
  say("  short read sample 을 쓰고 Methods 에 두 accession 을 모두 적는다")
}

## ----------------------------------------------- 3. subject 와 이어붙임 ----
hr("3. subject 와 대조")

meta <- fread(file.path(INP, "sample_meta.csv"))
setnames(meta, names(meta)[1], "sample_id")
excl <- trimws(readLines(file.path(ROOT, "excluded_20_pooled.txt")))
excl <- excl[nzchar(excl)]
ours <- setdiff(as.character(meta$sample_id), excl)
say("분석 대상 subject %d 명", length(ours))

# samples has no study column, so it is restricted to the accessions the runs of
# this study point at
s <- samp[id %in% unique(r$sampleId)]
say("이 study 에 쓰인 sample %d 개", nrow(s))

# the alias carries a suffix describing the material rather than being the bare
# subject ID: SVH5272_metagenome. it is stripped before matching, and what was
# stripped is printed so an unexpected suffix is visible instead of silently
# turning into a failed match.
s[, subject := sub("_[A-Za-z].*$", "", as.character(alias))]
sfx <- unique(sub("^[^_]*", "", as.character(s$alias)))
say("alias 접미사: %s", paste(head(sfx, 5), collapse = ", "))

hit <- s[subject %in% ours]
say("alias 에서 접미사를 뗀 값이 subject ID 와 일치: %d", uniqueN(hit$subject))
if (uniqueN(hit$subject) == 0) {
  say("일치가 없다. 이 study 의 alias 예시는 아래와 같다")
  print(head(s[, .(id, alias, subject)], 10))
}

missing <- setdiff(ours, hit$subject)
if (length(missing) > 0) {
  say("*** 찾지 못한 subject %d 명 ***", length(missing))
  print(head(missing, 20))
  writeLines(missing, file.path(SUB, "subjects_without_accession.txt"))
}
if (length(missing) == 0) {
  say("204 명 전원 확인")
}

## ------------------------------------------------------------ 4. 대조표 ----
hr("4. 대조표")

m <- merge(r[, .(run = id, experiment = experimentId, sampleId,
                 instrumentModel, platform)],
           hit[, .(sampleId = id, subject, biosample = secondaryId,
                   sample_alias = alias)],
           by = "sampleId")
setnames(m, "sampleId", "sample")
setcolorder(m, c("subject", "sample", "biosample", "sample_alias",
                 "platform", "instrumentModel", "experiment", "run"))
setorder(m, subject, platform, run)
fwrite(m, file.path(SUB, "subject_to_ena_run.csv"))
say("run 수준: subject_to_ena_run.csv (%d 행)", nrow(m))

w <- dcast(unique(m[, .(subject, platform, sample, biosample)]),
           subject + sample + biosample ~ platform,
           value.var = "sample", fun.aggregate = length)
fwrite(w, file.path(SUB, "subject_to_ena_sample.csv"))
say("sample 수준: subject_to_ena_sample.csv (%d 행)", nrow(w))
print(head(w, 5))

say("")
say("subject 당 sample 수 분포")
print(m[, .(n_sample = uniqueN(sample)), by = subject][, .N, by = n_sample])

say("")
say("subject 당 플랫폼 구성")
print(m[, .(p = paste(sort(unique(platform)), collapse = "+")),
        by = subject][, .N, by = p])

## ------------------------------------------------------ 5. 빠진 롱리드 ----
hr("5. 롱리드 확인")
nano <- m[platform == "nanopore", uniqueN(subject)]
illu <- m[platform == "illumina", uniqueN(subject)]
say("illumina run 을 가진 subject: %d", illu)
say("nanopore run 을 가진 subject: %d", nano)
no_long <- setdiff(unique(m$subject), m[platform == "nanopore", unique(subject)])
if (length(no_long) > 0) {
  say("*** 롱리드가 없는 subject %d 명 ***", length(no_long))
  say("하이브리드 조립 논문이므로 이들의 롱리드도 같은 study 에 올려야 한다")
  writeLines(no_long, file.path(SUB, "subjects_without_longread.txt"))
  say("목록: subjects_without_longread.txt")
}
if (length(no_long) == 0) {
  say("204 명 모두 롱리드가 등록되어 있다")
}

say("")
say("다음: MAG 기탁 준비")
