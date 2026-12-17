#!/usr/bin/env Rscript
# 32_catalog_overlap.R
#
# 30/31 스크립트의 compare 단계에서 R 블록에 인자가 제대로 넘어가지 않아
# 출력 경로가 NA 가 되었다. skani 결과 파일은 이미 만들어져 있으므로
# 이 스크립트로 집계만 다시 한다.
#
# v2 변경점
#   판정 기준을 AF 85% (query 한쪽) 에서 AF 30% (양방향 중 한쪽 이상) 로 바꿨다.
#   UHGG 가 자기 종을 정의할 때 쓰는 기준을 그대로 적용하는 것이다.
#
#   85% 기준은 종 경계가 아니라 유전체 완결성을 재고 있었다. 양쪽 다 MAG 이라
#   불완전하므로 정렬 비율이 낮게 나오고, 그 결과 best_hits 가 290 / 346 쌍으로
#   줄어 짝지은 비교의 검정력을 4분의 1로 떨어뜨렸다. 30% 기준에서는
#   1,196 / 1,185 쌍이 된다.
#
#   기존 85% 기준 결과도 함께 저장한다. 민감도 분석으로 보고할 것이다.
#
# 실행: conda activate R44_env ; Rscript 32_catalog_overlap.R
#
# 찾는 파일 (있는 것만 처리)
#   ~/database/UHGG/skani_hits.tsv
#   ~/Analysis/CRISPRome/catalog_rebuild/uhgg_skani_hits.tsv
#   ~/database/HRGM2/skani_hits.tsv
#   ~/Analysis/CRISPRome/catalog_rebuild/hrgm2_skani_hits.tsv

suppressPackageStartupMessages(library(data.table))
BASE <- path.expand("~/Analysis/CRISPRome")
OUT  <- file.path(BASE, "catalog_rebuild")
REPD <- file.path(OUT, "representative_genomes")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

ANI_MIN  <- 95
AF_MAIN  <- 30    # either direction
AF_SENS  <- 85    # kept for the sensitivity comparison

allq <- sub("\\.fna$", "", basename(list.files(REPD, pattern = "\\.fna$")))
say("우리 대표 %d개", length(allq))
say("판정 기준: ANI >= %d%%, AF >= %d%% (양방향 중 한쪽 이상)", ANI_MIN, AF_MAIN)

cands <- list(
  UHGG  = c(path.expand("~/database/UHGG/skani_hits.tsv"),
            file.path(OUT, "uhgg_skani_hits.tsv")),
  HRGM2 = c(path.expand("~/database/HRGM2/skani_hits.tsv"),
            file.path(OUT, "hrgm2_skani_hits.tsv")))

res <- list()
for (nm in names(cands)) {
  f <- cands[[nm]][file.exists(cands[[nm]])][1]
  if (is.na(f)) { say("\n[%s] skani 결과 없음 (건너뜀)", nm); next }
  hr(sprintf("%s  (%s)", nm, f))
  h <- fread(f)
  say("컬럼: %s", paste(names(h), collapse = " | "))
  setnames(h, gsub("[^A-Za-z0-9_]", "_", names(h)))
  qc <- grep("^Query_file$|^Query$", names(h), value = TRUE)[1]
  rc <- grep("^Ref_file$|^Ref$", names(h), value = TRUE)[1]
  ac <- grep("^ANI$", names(h), value = TRUE)[1]
  fq <- grep("Align_fraction_query", names(h), value = TRUE)[1]
  fr <- grep("Align_fraction_ref", names(h), value = TRUE)[1]
  if (any(is.na(c(qc, rc, ac)))) { say("컬럼 인식 실패. 위 목록 확인 필요"); next }
  if (is.na(fq) && is.na(fr)) { say("AF 컬럼 없음. 건너뜀"); next }

  h[, qid := sub("\\.fna$", "", basename(get(qc)))]
  h[, rid := sub("\\.fna$", "", basename(get(rc)))]
  h[, ani := as.numeric(get(ac))]

  # both directions are read separately. af is the larger of the two, so a pair
  # counts as the same species when either genome is well covered by the other.
  h[, af_q := if (!is.na(fq)) as.numeric(get(fq)) else NA_real_]
  h[, af_r := if (!is.na(fr)) as.numeric(get(fr)) else NA_real_]
  h[, af := pmax(af_q, af_r, na.rm = TRUE)]
  h[!is.finite(af), af := NA_real_]
  say("hit %d행 / ANI 중앙값 %.2f", nrow(h), median(h$ani))
  say("AF 중앙값: query %.1f / ref %.1f / 한쪽 이상 %.1f",
      median(h$af_q, na.rm = TRUE), median(h$af_r, na.rm = TRUE),
      median(h$af, na.rm = TRUE))

  hit <- h[ani >= ANI_MIN & af >= AF_MAIN]
  ov  <- uniqueN(hit$qid)
  say("\nANI %d%% + AF %d%% (한쪽 이상) 기준", ANI_MIN, AF_MAIN)
  say("  일치 %d / %d (%.1f%%)", ov, length(allq), 100 * ov / length(allq))
  say("  %s 에 없는 종 %d개 (%.1f%%)", nm, length(allq) - ov,
      100 * (length(allq) - ov) / length(allq))

  # criterion table for the supplement: three definitions at three thresholds
  say("\n  기준별 일치 수 (supplementary 표)")
  say("  %-6s %10s %12s %12s", "AF", "query", "한쪽 이상", "양쪽 모두")
  crit <- rbindlist(lapply(c(30, 50, 85), function(a) {
    data.table(catalog = nm, af = a,
               query_only = uniqueN(h[ani >= ANI_MIN & af_q >= a]$qid),
               either     = uniqueN(h[ani >= ANI_MIN & af >= a]$qid),
               both       = uniqueN(h[ani >= ANI_MIN & af_q >= a & af_r >= a]$qid))
  }))
  for (i in seq_len(nrow(crit))) {
    say("  %-6s %10d %12d %12d", sprintf("%d%%", crit$af[i]),
        crit$query_only[i], crit$either[i], crit$both[i])
  }
  fwrite(crit, file.path(OUT, sprintf("%s_af_criteria.csv", tolower(nm))))

  # best hit: highest ANI, and among ties the better aligned pair. this matters
  # more at AF 30 than at 85 because more candidates survive the filter.
  best <- hit[order(qid, -ani, -af)][, .SD[1], by = qid][, .(qid, rid, ani, af, af_q, af_r)]
  fwrite(best, file.path(OUT, sprintf("%s_best_hits.csv", tolower(nm))))
  fwrite(data.table(gid = allq, matched = allq %in% hit$qid),
         file.path(OUT, sprintf("%s_overlap.csv", tolower(nm))))
  say("\n  저장: %s_best_hits.csv (%d쌍), %s_overlap.csv, %s_af_criteria.csv",
      tolower(nm), nrow(best), tolower(nm), tolower(nm))

  # the previous 85% set is kept so the paired comparison already run on it can
  # be reported as a sensitivity analysis
  hit85  <- h[ani >= ANI_MIN & af_q >= AF_SENS]
  best85 <- hit85[order(qid, -ani, -af)][, .SD[1], by = qid][, .(qid, rid, ani, af, af_q, af_r)]
  fwrite(best85, file.path(OUT, sprintf("%s_best_hits_af85.csv", tolower(nm))))
  say("  저장: %s_best_hits_af85.csv (%d쌍, 민감도용)", tolower(nm), nrow(best85))

  res[[nm]] <- data.table(catalog = nm, n_query = length(allq), matched = ov,
                          pct = round(100 * ov / length(allq), 1),
                          pairs_af30 = nrow(best), pairs_af85 = nrow(best85))
}

if (length(res)) {
  hr("요약")
  print(rbindlist(res))
  fwrite(rbindlist(res), file.path(OUT, "catalog_overlap_summary.csv"))
}
say("\n다음 단계: 33b_paired_quality.sh 를 새 best_hits 로 다시 돌린다.")
say("barrnap 대상이 4배로 늘어나므로 실행 시간이 그만큼 길어진다.")
