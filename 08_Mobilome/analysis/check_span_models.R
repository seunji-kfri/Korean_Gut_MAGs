#!/usr/bin/env Rscript
# check_span_models.R
#
# bakta_ice_intervals.csv 의 구간 850 개가 어떤 CONJScan 모형에서 나왔는지.
#
# weekend_analyses.R 114 행은 wholeness >= 0.7 만 걸고 모형은 가리지 않는다.
# 따라서 relaxase 만 있는 MOB 가 "conjugative element" 구간에 섞인다. 분석
# 집합에서 문턱을 통과한 시스템 681 건 중 181 건이 MOB 이지만, 한 시스템이 여러
# contig 에 걸치면 구간이 여럿 생기므로 구간 기준 비율은 따로 세어야 한다.
#
# weekend_analyses.R 136-152 행과 같은 방식으로 구간을 다시 만들되 sys_id 를
# 남긴다. 기존 파일과 구간 수, 유전체 수가 맞는지 먼저 확인하고, 맞을 때만
# 구성을 보고한다. 맞지 않으면 재구성이 틀린 것이므로 멈춘다.
#
# 아무것도 덮어쓰지 않는다. 결과는 check_span_models.csv 로만 쓴다.
#
# usage: Rscript check_span_models.R

suppressPackageStartupMessages(library(data.table))
ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
P2   <- file.path(ROOT, "phase2")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

WHOLE <- 0.7
MAXSP <- 100000

hr("1. 입력")
sys <- fread(file.path(P2, "conjscan_bakta_systems.tsv"))[wholeness >= WHOLE]
say("wholeness >= %.1f 인 시스템 %d 건, 유전체 %d 개", WHOLE, nrow(sys), uniqueN(sys$genome_id))

posf <- file.path(FUN, "bakta_cds_positions.csv")
if (!file.exists(posf)) stop("없음: ", posf)
pos <- fread(posf, select = c("genome_id", "contig", "start", "end", "locus"))
say("CDS 좌표 %s 행", format(nrow(pos), big.mark = ","))

hr("2. 구간 재구성")
gs <- unique(sys$genome_id)
sp <- rbindlist(lapply(gs, function(g) {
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
  m <- merge(b[, .(sys_id, locus = hit_id)],
             pos[genome_id == g, .(locus, contig, start, end)], by = "locus")
  if (!nrow(m)) return(NULL)
  m[, .(start = min(start), end = max(end)), by = .(sys_id, contig)][
    , .(genome_id = g, sys_id, contig, start, end)]
}))
say("상한 적용 전 구간 %d 개", nrow(sp))
sp <- sp[(end - start) <= MAXSP]
say("상한 적용 후 구간 %d 개, 유전체 %d 개", nrow(sp), uniqueN(sp$genome_id))

hr("3. 기존 파일과 대조")
iv <- fread(file.path(FUN, "bakta_ice_intervals.csv"))
say("기존 파일 구간 %d 개, 유전체 %d 개", nrow(iv), uniqueN(iv$genome_id))
ok <- nrow(sp) == nrow(iv) && uniqueN(sp$genome_id) == uniqueN(iv$genome_id)
key_new <- sp[, paste(genome_id, contig, start, end)]
key_old <- iv[, paste(genome_id, contig, start, end)]
say("좌표가 일치하는 구간 %d / %d", length(intersect(key_new, key_old)), nrow(iv))
if (!ok) stop("재구성이 기존 파일과 다르다. 아래 수치를 믿을 수 없으므로 멈춘다")

hr("4. 구간의 모형 구성")
sp <- merge(sp, unique(sys[, .(genome_id, sys_id, model, wholeness)]),
            by = c("genome_id", "sys_id"), all.x = TRUE)
sp[, grp := fifelse(grepl("/MOB$", model), "MOB",
           fifelse(grepl("/T4SS_", model), "T4SS",
           fifelse(grepl("/dCONJ_", model), "dCONJ", "other")))]
r <- sp[, .(spans = .N, genomes = uniqueN(genome_id),
            median_kb = round(as.numeric(median((end - start + 1) / 1000)), 1)), by = grp]
r[, pct_spans := round(100 * spans / sum(spans))]
print(r[order(-spans)])

hr("5. MOB 를 빼면 무엇이 달라지나")
aset <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"), select = "genome_id")$genome_id
say("현재 보유율        %.1f%%  (%d / %d 유전체)",
    100 * uniqueN(sp$genome_id) / length(aset), uniqueN(sp$genome_id), length(aset))
t4 <- sp[grp == "T4SS"]
say("T4SS 만            %.1f%%  (%d / %d 유전체), 구간 %d 개",
    100 * uniqueN(t4$genome_id) / length(aset), uniqueN(t4$genome_id), length(aset), nrow(t4))
nm <- sp[grp != "MOB"]
say("MOB 만 제외        %.1f%%  (%d / %d 유전체), 구간 %d 개",
    100 * uniqueN(nm$genome_id) / length(aset), uniqueN(nm$genome_id), length(aset), nrow(nm))
say("")
say("MOB 만 가진 유전체 %d 개", uniqueN(setdiff(sp$genome_id, nm$genome_id)))

fwrite(sp, file.path(FUN, "check_span_models.csv"))
hr("끝")
say("written: check_span_models.csv  (구간마다 sys_id, model, grp)")
