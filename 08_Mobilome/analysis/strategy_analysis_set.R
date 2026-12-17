#!/usr/bin/env Rscript
# strategy_analysis_set.R
#
# Applies the rule that defines the analysis set to all three assembly strategies,
# so that the catalogue and the analysis set can be compared between them.
#
# The same 204 subjects were assembled three ways and each assembly was
# dereplicated with the same thresholds and the same quality table, so this is a
# matter of counting rather than of estimation:
#
#   drep_99_checkm2_204 / _long / _short   strain level (9,999 in the hybrid)
#   drep_95_checkm2_204 / _long / _short   species level (1,383 in the hybrid)
#
# The rule, as the paper applies it:
#   1. one representative per 99% cluster, which defines a strain-level genome
#   2. the 95% cluster of that genome, which defines its species
#   3. N50 of at least 500 kb
#   4. species holding at least five such strains, which is the analysis set
#
# The hybrid column must reproduce the published counts: 9,999 genomes, 2,549
# above the contiguity threshold, and an analysis set of 1,909 strains in 138
# species. If it does, the long-read-only and short-read-only counts come from
# the same rule and can be quoted. If it does not, the rule has drifted and the
# absolute counts must not be used, although the ordering between strategies
# still holds, since the same rule is applied to all three. That check is printed
# at the end, and collect_final_numbers.R repeats it before registering anything.
#
# This script only reads. It writes one summary table and changes nothing else.
#
# output: analysis/rework/function_204/strategy_analysis_set.csv
#   collect_final_numbers.R reads this file. Having the registry recompute the
#   three strategies itself would tie it to a mounted filesystem and put the same
#   sixty lines in two places.
#
# usage:  Rscript strategy_analysis_set.R
#   environment: R44_env

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
INP  <- file.path(ROOT, "inputs")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
CAT  <- "/kcgmSTO/userdata/MAGs_bigliver/catalog_checkm2_204"
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

N50_MIN     <- 5e5
MIN_STRAINS <- 5

CFG <- list(
  hybrid = list(d99 = file.path(CAT, "drep_99_checkm2_204"),
                d95 = file.path(CAT, "drep_95_checkm2_204"),
                bs  = file.path(INP, "bin_summary_HaLD_hybrid.txt"),
                cm  = file.path(INP, "checkm2_quality_204.csv")),
  long   = list(d99 = file.path(CAT, "drep_99_checkm2_long"),
                d95 = file.path(CAT, "drep_95_checkm2_long"),
                bs  = file.path(INP, "bin_summary_HaLD_long.txt"),
                cm  = file.path(ROOT, "checkm2_longshort/checkm2_quality_long.tsv")),
  short  = list(d99 = file.path(CAT, "drep_99_checkm2_short"),
                d95 = file.path(CAT, "drep_95_checkm2_short"),
                bs  = file.path(INP, "bin_summary_HaLD_short.txt"),
                cm  = file.path(ROOT, "checkm2_longshort/checkm2_quality_short.tsv")))

nid <- function(x) sub("\\.(fa|fna|fasta)$", "", basename(as.character(x)))
pick_sec <- function(nms) {
  if ("secondary_cluster" %in% nms) return("secondary_cluster")
  grep("secondary_cluster", nms, value = TRUE)[1]
}

meta <- fread(file.path(INP, "sample_meta.csv"))
setnames(meta, 1, "sample_id")
excl <- trimws(readLines(file.path(ROOT, "excluded_20_pooled.txt")))
excl <- excl[nzchar(excl)]
S204 <- setdiff(as.character(meta$sample_id), excl)

# genome 이름에서 피험자를 뗀다. 15b 와 같은 방식으로 가장 긴 id 부터 맞춘다.
# 접미사 규칙(C1, C2 ...)이 전략마다 다를 수 있어 접두사 매칭이 안전하다
ids <- as.character(meta$sample_id)
ids <- ids[order(-nchar(ids))]
g2s <- function(v) {
  v <- as.character(v); out <- rep(NA_character_, length(v))
  for (id in ids) {
    hit <- is.na(out) & startsWith(v, id)
    out[hit] <- id
  }
  out
}

hr("0. 코호트")
say("  분석 코호트 %d 명 (제외 %d 명)", length(S204), length(excl))

## ------------------------------------------------------------ 전략별 ----
build <- function(tag) {
  p <- CFG[[tag]]
  f99c <- file.path(p$d99, "data_tables", "Cdb.csv")
  f99w <- file.path(p$d99, "data_tables", "Wdb.csv")
  f95c <- file.path(p$d95, "data_tables", "Cdb.csv")
  for (f in c(f99c, f95c, p$bs)) if (!file.exists(f)) {
    say("[%s] 없다: %s", tag, f); return(NULL)
  }

  c99 <- fread(f99c); s99 <- pick_sec(names(c99))
  c99 <- data.table(genome = nid(c99$genome), cl99 = as.character(c99[[s99]]))

  # 대표는 dRep 이 고른 것(Wdb)을 쓴다. 없으면 품질 점수로 고른다
  if (file.exists(f99w)) {
    w <- fread(f99w)
    reps <- nid(w$genome)
    src <- "Wdb.csv (dRep 가 고른 대표)"
  } else if (file.exists(p$cm)) {
    cm <- fread(p$cm)
    ic <- intersect(c("Name", "bin_id", "genome"), names(cm))[1]
    cc <- intersect(c("Completeness", "comp", "completeness"), names(cm))[1]
    tc <- intersect(c("Contamination", "cont", "contamination"), names(cm))[1]
    q <- data.table(genome = nid(cm[[ic]]), score = as.numeric(cm[[cc]]) -
                      5 * as.numeric(cm[[tc]]))
    z <- merge(c99, q, by = "genome", all.x = TRUE)
    setorder(z, cl99, -score)
    reps <- z[, .SD[1], by = cl99]$genome
    src <- "품질 점수로 직접 선택 (Wdb.csv 없음)"
  } else {
    say("[%s] Wdb.csv 도 checkm2 표도 없다", tag); return(NULL)
  }

  c95 <- fread(f95c); s95 <- pick_sec(names(c95))
  c95 <- data.table(genome = nid(c95$genome), species = as.character(c95[[s95]]))

  bs <- fread(p$bs, check.names = TRUE)
  bs <- data.table(genome = nid(bs$bin_id), N50 = bs$N50)

  d <- data.table(genome = reps)
  n_rep <- nrow(d)
  d <- merge(d, c95, by = "genome", all.x = TRUE)
  n_nosp <- d[is.na(species), .N]
  d <- merge(d, bs, by = "genome", all.x = TRUE)
  n_non50 <- d[is.na(N50), .N]
  d[, sample := g2s(genome)]
  n_nosub <- d[is.na(sample), .N]
  d <- d[!is.na(sample) & sample %in% S204]

  list(tag = tag, src = src, d = d, n_rep = n_rep,
       n_nosp = n_nosp, n_non50 = n_non50, n_nosub = n_nosub)
}

hr("1. 전략별 준비")
B <- lapply(names(CFG), build)
names(B) <- names(CFG)
B <- B[!vapply(B, is.null, TRUE)]
if (!length(B)) stop("읽을 수 있는 전략이 없다")
for (b in B) {
  say("  [%-6s] 99%% 대표 %6d   대표 출처: %s", b$tag, b$n_rep, b$src)
  if (b$n_nosp)  say("            species 미매칭 %d (95%% Cdb 에 없다)", b$n_nosp)
  if (b$n_non50) say("            N50 결측 %d", b$n_non50)
  if (b$n_nosub) say("            피험자 미매칭 %d", b$n_nosub)
  say("            코호트 안 %6d, species %5d, 피험자 %3d",
      nrow(b$d), uniqueN(b$d$species), uniqueN(b$d$sample))
}

## -------------------------------------------------------------- 집합 ----
hr("2. 분석 집합")
res <- rbindlist(lapply(B, function(b) {
  d <- b$d
  v <- d[!is.na(N50) & N50 >= N50_MIN]
  keep <- v[, .N, by = species][N >= MIN_STRAINS, species]
  w <- v[species %in% keep]
  data.table(strategy = b$tag,
             strains = nrow(d),
             species_all = uniqueN(d$species),
             n50_median_kb = round(median(d$N50, na.rm = TRUE) / 1e3),
             pass_n50 = nrow(v),
             pass_pct = round(100 * nrow(v) / nrow(d), 1),
             set_strains = nrow(w),
             set_species = uniqueN(w$species),
             set_subjects = uniqueN(w$sample))
}))
print(res)

fo <- file.path(FUN, "strategy_analysis_set.csv")
fwrite(res, fo)
say("")
say("  쓴 파일: %s  (%d 행)", fo, nrow(res))

## -------------------------------------------------------------- 판정 ----
hr("3. hybrid 가 논문 수치를 재현하는가")
EXP <- c(strains = 9999, pass_n50 = 2549, set_strains = 1909, set_species = 138)
h <- res[strategy == "hybrid"]
ok <- TRUE
if (nrow(h) == 1L) {
  for (nm in names(EXP)) {
    got <- h[[nm]]
    hit <- isTRUE(got == EXP[[nm]])
    if (!hit) ok <- FALSE
    say("  %-12s %6d   논문 %6d   %s", nm, got, EXP[[nm]],
        if (hit) "일치" else "*** 다르다 ***")
  }
} else {
  ok <- FALSE
  say("  hybrid 행이 없다")
}
say("")
if (ok) {
  say("  네 수가 모두 맞는다. long 과 short 의 수도 같은 규칙에서 나온 것이므로")
  say("  본문과 보충자료에 그대로 쓸 수 있다.")
} else {
  say("  아직 규칙이 다르다. **절대 수를 본문에 쓰지 말 것.**")
  say("  어느 수가 어긋나는지가 위에 있다. strains 가 어긋나면 99%% 대표 선택이,")
  say("  pass_n50 만 어긋나면 N50 출처(bin_summary 대 다른 표)가 원인이다.")
  say("  그 경우에도 세 전략의 대소 관계는 같은 규칙을 공유하므로 유효하다.")
}

hr("읽는 법")
say("핵심은 long 의 set_strains 와 set_species 가 hybrid 보다 큰가이다.")
say("앞 판에서는 세 품질 문턱 모두에서 컸다. 이 판이 그것을 논문 규칙으로 확인한다.")
say("")
say("크다면 본문은 그 사실을 먼저 인정하고, hybrid 를 고른 이유를 유전체 수와")
say("species 수(카탈로그의 폭)에서 대야 한다. 집합 크기로 대면 반박당한다.")
cat("\n")
