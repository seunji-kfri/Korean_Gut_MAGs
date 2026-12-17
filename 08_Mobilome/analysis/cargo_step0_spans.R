#!/usr/bin/env Rscript
# cargo_step0_spans.R   (2026-10-24)
#
# 접합 시스템 구간을 만든다. 이 논문의 R3 과 R4 가 전부 이 구간에 기대고 있다.
#
# 왜 이 스크립트가 생겼나. 지금까지 bakta_ice_intervals.csv 를 만든 것은
# weekend_analyses.R 이었다. 그 파일은 MANUSCRIPT_PLAN 이 "버린 분석, 출처가
# 파일이 아니라 로그" 로 분류한 스크립트이고 공개 저장소 목록에도 없었다. 결과가
# 틀린 것은 아니지만, 논문의 중심 정의가 버린 것으로 적힌 스크립트 안에 있으면
# 재현이 끊긴다. 그래서 생성 절차만 떼어 여기로 옮긴다.
#
# 절차 (weekend_analyses.R 114, 136-160 행과 같다)
#   1. CONJScan 시스템 중 wholeness >= ICE_WHOLENESS 인 것만 남긴다
#   2. 유전체마다 best_solution.tsv 에서 그 시스템에 속한 hit 의 locus 를 모은다
#   3. locus 를 CDS 좌표에 붙이고, sys_id 와 contig 마다 최소 start 와 최대 end 로
#      구간을 만든다
#   4. 길이가 ICE_MAX_SPAN 을 넘는 구간은 잘라내지 않고 통째로 버린다
#
# 모형은 가리지 않는다. 따라서 구간에는 T4SS(접합 기구 완비), MOB(relaxase 만
# 있어 스스로 옮겨가지 못함), dCONJ(기구 손상)가 모두 들어간다. 2026-10-24 기준
# 구간 850 개의 구성은 T4SS 530, MOB 229, dCONJ 91 이다. 이 사실은 Methods 에
# 적는다.
#
# 기존 파일을 덮어쓰지 않는다. bakta_ice_intervals_v2.csv 에 쓰고 기존 파일과
# 대조한 보고를 남긴다.
#
# 2026-10-26. 대조가 행 단위로 완전히 같았고, 정본은 bakta_ice_intervals.csv 를
# 그대로 두기로 했다. 교체하면 그 파일을 읽는 스크립트를 모두 다시 돌려 같은 값이
# 나오는 것을 또 확인해야 하는데 얻는 것이 없다. 재현 경로는 이 스크립트가 공개
# 저장소에 들어가는 것으로 충분하다. v2 는 대조용 산출물이지 입력이 아니므로 다른
# 스크립트가 읽지 않는다.
#
# output (function_204/)
#   bakta_ice_intervals_v2.csv       genome_id, sys_id, contig, start, end, model, grp
#   bakta_ice_intervals_diff.csv     기존 파일과 다른 구간 (있으면)
#
# usage: conda activate R44_env ; Rscript cargo_step0_spans.R

suppressPackageStartupMessages(library(data.table))
ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
P2   <- file.path(ROOT, "phase2")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

source(file.path(ROOT, "cargo_classes.R"))
say("정의: wholeness >= %.2f, 구간 <= %s bp", ICE_WHOLENESS, format(ICE_MAX_SPAN, big.mark = ","))

## ------------------------------------------------------------ 1. 시스템 ----
hr("1. 시스템")
sys <- fread(file.path(P2, "conjscan_bakta_systems.tsv"))[wholeness >= ICE_WHOLENESS]
sys[, grp := fifelse(grepl("/MOB$", model), "MOB",
           fifelse(grepl("/T4SS_", model), "T4SS",
           fifelse(grepl("/dCONJ_", model), "dCONJ", "other")))]
say("시스템 %d 건, 유전체 %d 개", nrow(sys), uniqueN(sys$genome_id))
print(sys[, .N, by = grp][order(-N)])

## -------------------------------------------------------------- 2. 좌표 ----
hr("2. CDS 좌표")
posf <- file.path(FUN, "bakta_cds_positions.csv")
if (!file.exists(posf)) stop("없음: ", posf)
pos <- fread(posf, select = c("genome_id", "contig", "start", "end", "locus"))
say("%s 행", format(nrow(pos), big.mark = ","))
dup <- pos[, .N, by = .(genome_id, locus)][N > 1]
if (nrow(dup) > 0) {
  say("*** 같은 유전체에서 locus 가 중복된 경우 %d 건 ***", nrow(dup))
  say("*** 구간 경계가 흔들릴 수 있으므로 아래 대조에서 확인할 것 ***")
}

## -------------------------------------------------------------- 3. 구간 ----
hr("3. 구간")
sp <- rbindlist(lapply(unique(sys$genome_id), function(g) {
  f <- file.path(P2, "conjscan_bakta", g, "best_solution.tsv")
  if (!file.exists(f)) return(NULL)
  ln <- readLines(f, warn = FALSE)
  ln <- ln[!startsWith(ln, "#") & nzchar(ln)]
  if (length(ln) < 2) return(NULL)
  b <- fread(text = paste(ln, collapse = "\n"), sep = "\t", quote = "",
             header = TRUE, fill = TRUE)
  if (!"hit_id" %in% names(b)) return(NULL)
  b <- b[sys_id %in% sys[genome_id == g, sys_id]]
  if (!nrow(b)) return(NULL)
  m <- merge(unique(b[, .(sys_id, locus = hit_id)]),
             pos[genome_id == g, .(locus, contig, start, end)], by = "locus")
  if (!nrow(m)) return(NULL)
  m[, .(start = min(start), end = max(end)), by = .(sys_id, contig)][
    , .(genome_id = g, sys_id, contig, start, end)]
}))
n0 <- nrow(sp)
sp <- sp[(end - start) <= ICE_MAX_SPAN]
say("구간 %d 개 (%d 개 중 %d 개가 길이 상한에 걸려 버려짐), 유전체 %d 개",
    nrow(sp), n0, n0 - nrow(sp), uniqueN(sp$genome_id))

sp <- merge(sp, unique(sys[, .(genome_id, sys_id, model, grp, wholeness)]),
            by = c("genome_id", "sys_id"), all.x = TRUE)
r <- sp[, .(spans = .N, genomes = uniqueN(genome_id),
            median_kb = round(as.numeric(median((end - start + 1) / 1000)), 1)), by = grp]
r[, pct := round(100 * spans / sum(spans))]
print(r[order(-spans)])

## ------------------------------------------------------------ 4. 대조 ----
hr("4. 기존 파일과 대조")
old <- file.path(FUN, "bakta_ice_intervals.csv")
if (!file.exists(old)) {
  say("기존 파일이 없다. 대조를 건너뛴다")
} else {
  iv <- fread(old)
  say("기존 %d 구간 / %d 유전체,  새로 %d 구간 / %d 유전체",
      nrow(iv), uniqueN(iv$genome_id), nrow(sp), uniqueN(sp$genome_id))
  kn <- sp[, paste(genome_id, contig, start, end)]
  ko <- iv[, paste(genome_id, contig, start, end)]
  same <- length(intersect(kn, ko))
  say("좌표가 일치하는 구간 %d / %d (%.1f%%)", same, nrow(iv), 100 * same / nrow(iv))
  if (same < nrow(iv)) {
    d1 <- sp[!kn %in% ko][, src := "new"]
    d2 <- iv[!ko %in% kn][, src := "old"]
    dd <- rbind(d1[, .(genome_id, contig, start, end, src, sys_id, grp)],
                d2[, .(genome_id, contig, start, end, src, sys_id = NA_character_,
                       grp = NA_character_)])
    setorder(dd, genome_id, contig, start)
    fwrite(dd, file.path(FUN, "bakta_ice_intervals_diff.csv"))
    say("다른 구간을 bakta_ice_intervals_diff.csv 에 적었다. 눈으로 확인할 것")
    print(head(dd, 10))
  }
  if (same == nrow(iv)) say("완전히 같다. v2 를 정본으로 써도 된다")
}

fwrite(sp, file.path(FUN, "bakta_ice_intervals_v2.csv"))
hr("끝")
say("written: bakta_ice_intervals_v2.csv")
say("기존 파일이 정본이다 (2026-10-26 결정). v2 는 대조용이며 아무도 읽지 않는다")
