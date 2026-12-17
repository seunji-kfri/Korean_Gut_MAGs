#!/usr/bin/env Rscript
# 15b_catalog_rebuild.R
#
# 15 의 오류 수정: greedy_representative 가 genome 이름이 아니라 TRUE/FALSE 플래그일 수 있어
# 형식을 먼저 판별한다. GTDB-Tk 결과를 붙여 novel species 수까지 갱신한다.
#
# 실행: conda activate R44_env ; Rscript 15b_catalog_rebuild.R

suppressPackageStartupMessages(library(data.table))
BASE <- path.expand("~/Analysis/CRISPRome")
DREP <- "/kcgmSTO/userdata/MAGs_bigliver/drep_95_bigliver_hybrid/data_tables"
OUT  <- file.path(BASE, "catalog_rebuild"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
F_GTDB <- file.path(BASE, "inputs", "gtdbtk.total.summary.csv")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

Cdb <- fread(file.path(DREP, "Cdb.csv"))
gi  <- fread(file.path(DREP, "genomeInfo.csv"))
setnames(Cdb, "secondary_cluster", "sec")
setnames(Cdb, "primary_cluster", "pri")
Cdb[, genome := as.character(genome)]

meta <- fread(file.path(BASE, "inputs", "sample_meta.csv"))
setnames(meta, names(meta)[1], "sample_id")
ids  <- as.character(meta$sample_id)
excl <- trimws(readLines(file.path(BASE, "excluded_20_pooled.txt"))); excl <- excl[nzchar(excl)]

g2s <- function(v) {
  v <- as.character(v)
  out <- rep(NA_character_, length(v))
  ok <- !is.na(v)
  for (id in ids[order(-nchar(ids))]) {
    hit <- ok & is.na(out) & startsWith(v, id); out[hit] <- id
  }
  out
}
Cdb[, sample_id := g2s(genome)]
Cdb[, drop_me := sample_id %in% excl]

hr("0. greedy_representative 형식 확인")
RC <- "greedy_representative"
has_rep <- RC %in% names(Cdb)
if (has_rep) {
  say("class: %s", class(Cdb[[RC]])[1])
  say("고유값 예시: %s", paste(head(unique(as.character(Cdb[[RC]])), 5), collapse = " | "))
} else say("컬럼 없음")

hr("1. 규모 변화")
say("품질 필터 통과 bin : %d -> %d (제외 %d)", nrow(Cdb), sum(!Cdb$drop_me), sum(Cdb$drop_me))
byc <- Cdb[, .(n_all = .N, n_keep = sum(!drop_me)), by = sec]
lost <- byc[n_keep == 0]
say("species cluster    : %d -> %d (소멸 %d)", nrow(byc), byc[n_keep > 0, .N], nrow(lost))
fwrite(byc, file.path(OUT, "cluster_size_change.csv"))
fwrite(Cdb[sec %in% lost$sec, .(sec, genome, sample_id)],
       file.path(OUT, "lost_clusters_members.csv"))
say("소멸 클러스터: %s", paste(lost$sec, collapse = ", "))

hr("2. 대표 genome")
setnames(gi, names(gi)[1], "genome")
gc_ <- intersect(c("completeness","Completeness"), names(gi))[1]
gn_ <- intersect(c("contamination","Contamination"), names(gi))[1]
gi2 <- gi[, .(genome = as.character(genome), comp = get(gc_), cont = get(gn_))]

old_reps <- NULL
if (has_rep) {
  rv <- as.character(Cdb[[RC]])
  is_flag <- all(unique(rv[!is.na(rv)]) %in% c("True","False","TRUE","FALSE","0","1"))
  if (is_flag) {
    say("플래그 형식으로 판정. TRUE 인 genome 이 대표다.")
    Cdb[, is_rep := rv %in% c("True","TRUE","1")]
    old_reps <- Cdb[is_rep == TRUE, .(sec, old_rep = genome)]
  } else {
    say("genome 이름 형식으로 판정.")
    old_reps <- unique(Cdb[, .(sec, old_rep = rv)])
  }
  old_reps <- unique(old_reps, by = "sec")
  say("기존 대표 %d개 확보 (클러스터 %d개)", nrow(old_reps), uniqueN(Cdb$sec))
}

keep <- merge(Cdb[drop_me == FALSE], gi2, by = "genome", all.x = TRUE)
keep[, score := comp - 5 * cont]
newrep_all <- keep[order(sec, -score)][, .SD[1], by = sec][, .(sec, new_rep = genome, sample_id, comp, cont, score)]

if (!is.null(old_reps)) {
  cmp <- merge(old_reps, newrep_all, by = "sec", all.y = TRUE)
  cmp[, rep_changed := is.na(old_rep) | old_rep != new_rep]
  say("잔존 클러스터 %d개 중 대표가 바뀌는 것: %d개", nrow(cmp), sum(cmp$rep_changed))
  fwrite(cmp[rep_changed == TRUE], file.path(OUT, "representatives_changed.csv"))
} else cmp <- newrep_all
fwrite(newrep_all, file.path(OUT, "representatives_final.csv"))
say("최종 대표 목록 %d개 저장", nrow(newrep_all))

hr("3. GTDB-Tk 대조 (novel species)")
if (!file.exists(F_GTDB)) {
  say("파일 없음: %s", F_GTDB)
} else {
  gt <- fread(F_GTDB)
  say("컬럼: %s", paste(head(names(gt), 12), collapse = ", "))
  gcol <- intersect(c("user_genome","genome","Genome","bin"), names(gt))[1]
  ccol <- intersect(c("classification","Classification","gtdb_taxonomy"), names(gt))[1]
  if (is.na(gcol) || is.na(ccol)) {
    say("genome / classification 컬럼을 찾지 못함. 위 컬럼 목록을 보고 지정할 것.")
  } else {
    setnames(gt, c(gcol, ccol), c("genome", "classification"))
    gt[, genome := as.character(genome)]
    gt[, sp := sub(".*;s__", "", classification)]
    gt[, novel := (sp == "" | is.na(sp))]
    say("GTDB-Tk %d행 / 그 중 species 미배정(novel): %d", nrow(gt), sum(gt$novel, na.rm = TRUE))

    # 기존 대표 기준 novel 집계
    if (!is.null(old_reps)) {
      o <- merge(old_reps, gt[, .(genome, sp, novel)], by.x = "old_rep", by.y = "genome", all.x = TRUE)
      say("기존 대표 중 GTDB 매칭 %d / novel %d", sum(!is.na(o$novel)), sum(o$novel, na.rm = TRUE))
      say("소멸 12개 클러스터 중 novel 이었던 것: %d",
          sum(o[sec %in% lost$sec]$novel, na.rm = TRUE))
    }
    # 새 대표 기준
    nn <- merge(newrep_all, gt[, .(genome, sp, novel)], by.x = "new_rep", by.y = "genome", all.x = TRUE)
    say("새 대표 중 GTDB 매칭 %d / novel %d", sum(!is.na(nn$novel)), sum(nn$novel, na.rm = TRUE))
    fwrite(nn, file.path(OUT, "representatives_with_taxonomy.csv"))
    say("\nGTDB 매칭이 안 되는 대표가 많으면, 기존 GTDB-Tk 는 대표 genome 에만 돌린 것이므로")
    say("대표가 바뀐 클러스터에 대해서만 재실행하면 된다 (representatives_changed.csv).")
  }
}

hr("4. 논문 숫자")
say("  분석 코호트         : 204명 (Healthy 150 / MASLD 54)")
say("  dRep 입력 bin       : 18,371 -> 16,535")
say("  품질 필터 통과 bin  : %d -> %d", nrow(Cdb), sum(!Cdb$drop_me))
say("  species cluster     : %d -> %d", nrow(byc), byc[n_keep > 0, .N])
say("\n출력: %s", OUT)
