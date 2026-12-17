#!/usr/bin/env Rscript
# check_prophage_spans.R   (2026-11-11)
#
# Methods 에 남은 `[TO FILL: number]` 를 채우고, 그 문단이 주장하는 비대칭을
# 자료로 확인한다.
#
# 문단의 주장은 이렇다. 접합 span 에는 100 kb 규칙을 걸었지만 프로파지 span 에는
# 걸지 않았다. 접합 span 은 우리가 CONJScan 유전자의 처음과 끝으로 **만든** 범위라
# 흩어진 시스템에서 과하게 늘어나지만, 프로파지 span 은 geNomad 가 경계를 직접
# **부른** 값이라 우리가 자를 근거가 없다. 즉 누구의 주장인가의 차이다.
#
# 확인 둘.
#
#   1. 100 kb 를 넘는 프로파지가 몇 개인가. Methods 의 숫자 자리.
#      접합의 6.6% 와 나란히 놓을 수 있어야 한다.
#
#   2. 프로파지 span 길이 대 그 안의 CDS 수. S4b 의 프로파지 판이다.
#      긴 호출이 유전자가 빈약하면 geNomad 의 경계도 과하게 늘어났다는 뜻이고,
#      위 설명("도구가 부른 값이니 믿는다")이 약해진다. 밀도가 길이와 무관하게
#      유지되면 설명이 선다.
#
# CDS 수는 prophage_id 를 믿지 않고 좌표 겹침으로 직접 센다. Fig 3 이 위치를
# 판정하는 방식과 같다.
#
# 아무것도 고치지 않는다. 읽고, 표 하나와 그림 하나를 쓴다.
#
# output: analysis/rework/function_204/check_prophage_spans.csv
#         figures_204/check_prophage_spans.png
# usage: conda activate R44_env ; Rscript check_prophage_spans.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
P2   <- file.path(ROOT, "phase2")
FIG  <- file.path(ROOT, "figures_204")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

CAP <- 100000L

## ------------------------------------------------------------ 입력 ----
hr("입력")
ana <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
SET <- unique(ana$genome_id)
say("분석 집합 %d 유전체", length(SET))

pv <- fread(file.path(P2, "prophage_intervals.tsv"))
say("prophage_intervals.tsv  %d 행", nrow(pv))
say("  열: %s", paste(names(pv), collapse = ", "))
need <- c("genome_id", "contig", "start", "end")
if (!all(need %in% names(pv))) stop("기대한 열이 없다: ",
                                    paste(setdiff(need, names(pv)), collapse = ", "))

pv <- pv[genome_id %in% SET, ..need]
pv[, span := end - start + 1L]
say("분석 집합 안의 프로파지 span %d 개", nrow(pv))
if (anyNA(pv$span) || any(pv$span <= 0)) stop("길이가 이상한 span 이 있다")

## 접합 쪽은 비교용으로만 본다. 이 파일이 이미 100 kb 로 잘린 것인지 확인한다
ice <- fread(file.path(FUN, "bakta_ice_intervals.csv"))[genome_id %in% SET]
ice[, span := end - start + 1L]
say("bakta_ice_intervals.csv  분석 집합 안 %d 개, 최대 %.1f kb",
    nrow(ice), max(ice$span) / 1000)
if (max(ice$span) <= CAP)
  say("  -> 이 파일은 100 kb 규칙이 적용된 뒤의 것이다. 6.6%% 는 적용 전 값이므로")
say("     여기서 다시 계산하지 않는다.")

## ------------------------------------------------- 1. 100 kb 넘는 수 ----
hr("1. 100 kb 를 넘는 프로파지")
n_over <- sum(pv$span > CAP)
say("전체 %d 개 중 %d 개 (%.2f%%) 가 100 kb 를 넘는다", nrow(pv), n_over,
    100 * n_over / nrow(pv))
say("최대 %.1f kb", max(pv$span) / 1000)
say("")
say("분위:")
q <- quantile(pv$span, c(0.5, 0.75, 0.9, 0.95, 0.99, 1))
for (i in seq_along(q)) say("  %-5s %8.1f kb", names(q)[i], q[i] / 1000)
say("")
say("Methods 의 [TO FILL: number] 에 들어갈 값: %d (%.2f%%)", n_over,
    100 * n_over / nrow(pv))

## -------------------------------------------- 2. 길이 대 CDS 수 ----
hr("2. span 길이 대 그 안의 CDS 수")
pos <- fread(file.path(FUN, "bakta_cds_positions.csv"))
say("bakta_cds_positions.csv  %d 행, 열: %s", nrow(pos),
    paste(names(pos), collapse = ", "))
pos <- pos[genome_id %in% SET, .(genome_id, contig, start, end)]
say("분석 집합 안 CDS %d 개", nrow(pos))

# CDS 의 중간점이 span 안에 들어가면 그 span 의 유전자로 센다. Fig 3 과 같은 규칙
pos[, mid := (start + end) %/% 2L]
pos[, `:=`(ms = mid, me = mid)]

pv[, pid := .I]
setkey(pos, genome_id, contig, ms, me)
ov <- foverlaps(pv[, .(genome_id, contig, ms = start, me = end, pid)],
                pos[, .(genome_id, contig, ms, me)],
                by.x = c("genome_id", "contig", "ms", "me"),
                type = "any", nomatch = NULL)
cnt <- ov[, .(n_cds = .N), by = pid]
pv <- merge(pv, cnt, by = "pid", all.x = TRUE)
pv[is.na(n_cds), n_cds := 0L]
say("CDS 를 하나도 못 담은 span %d 개", sum(pv$n_cds == 0))

pv[, dens := n_cds / (span / 10000)]          # 10 kb 당 CDS 수
pv[, bin := cut(span / 1000,
                breaks = c(0, 10, 20, 50, 100, Inf),
                labels = c("<10 kb", "10-20", "20-50", "50-100", ">100"),
                right = FALSE)]

tb <- pv[, .(n_span = .N,
             med_kb  = round(as.numeric(median(span)) / 1000, 1),
             med_cds = as.numeric(median(n_cds)),
             med_dens = round(median(dens), 2),
             q25_dens = round(quantile(dens, 0.25), 2),
             q75_dens = round(quantile(dens, 0.75), 2)), by = bin][order(bin)]
say("")
print(tb)
say("")
say("전체 중앙 밀도 %.2f CDS / 10 kb", median(pv$dens))
r <- suppressWarnings(cor(log10(pv$span), pv$dens, method = "spearman"))
say("길이와 밀도의 Spearman 상관 %+.3f", r)
say("")
if (nrow(tb[bin == ">100"]) == 1L) {
  d100 <- tb[bin == ">100", med_dens]
  dall <- median(pv[span <= CAP, dens])
  say("판정 재료: 100 kb 넘는 것의 중앙 밀도 %.2f, 그 아래의 %.2f (%.0f%%)",
      d100, dall, 100 * d100 / dall)
  say("밀도가 비슷하면 긴 호출도 유전자가 들어찬 것이고 Methods 의 설명이 선다.")
  say("절반 아래로 떨어지면 geNomad 의 경계도 늘어난 것이므로 설명을 고친다.")
} else {
  say("100 kb 를 넘는 span 이 없다. Methods 의 숫자는 0 이고 비대칭 문단은")
  say("규칙을 걸 대상 자체가 없다는 쪽으로 더 간단해진다.")
}

## ------------------------------------------------------------ 출력 ----
hr("출력")
out <- pv[, .(genome_id, contig, start, end, span, n_cds,
              dens = round(dens, 3), bin)]
fwrite(out, file.path(FUN, "check_prophage_spans.csv"))
say("쓴 파일: %s  (%d 행)", file.path(FUN, "check_prophage_spans.csv"), nrow(out))
fwrite(tb, file.path(FUN, "check_prophage_spans_bins.csv"))
say("쓴 파일: %s", file.path(FUN, "check_prophage_spans_bins.csv"))

p <- ggplot(pv, aes(span / 1000, n_cds)) +
  geom_point(alpha = 0.25, size = 0.6, colour = "#1F5673") +
  geom_vline(xintercept = 100, linetype = 2, colour = "#C4703D") +
  scale_x_log10() +
  labs(x = "Prophage span (kb, log scale)", y = "CDS inside the span",
       title = sprintf("프로파지 span %d 개, 100 kb 초과 %d 개 (%.2f%%)",
                       nrow(pv), n_over, 100 * n_over / nrow(pv)),
       subtitle = sprintf("중앙 밀도 %.2f CDS / 10 kb, 길이와의 상관 %+.3f",
                          median(pv$dens), r)) +
  theme_classic(base_size = 9)
ggsave(file.path(FIG, "check_prophage_spans.png"), p,
       width = 120, height = 90, units = "mm", dpi = 300)
say("쓴 파일: %s", file.path(FIG, "check_prophage_spans.png"))

hr("끝")
say("콘솔 출력을 그대로 보내 주면 Methods 숫자와 비대칭 문단을 함께 고친다.")
