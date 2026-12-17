#!/usr/bin/env Rscript
# S_islands.R   (2026-10-26)
#
# Supplementary figure: defense islands.
#
# 번호를 붙이지 않는다. 이 그림은 Fig 2c 가 본 그림에서 내려오면서 생겼고, 앞으로
# 그림이 더 끼거나 빠질 수 있다. Supplementary 번호는 투고 직전에 한 번에 매긴다.
# 보조 표가 이미 그 규칙을 쓰고 있다 (tableS_r5.R).
#
# 왜 이 그림이 필요한가. 방어 섬은 Fig 5 의 아홉 칸 가운데 세 칸에 들어가는
# 측정값이다. 그런데 Fig 2 에서 그 측정값을 소개하던 패널이 내려왔다. 측정값의
# 정의와 그 한계를 둘 자리가 있어야 한다. 본 그림이 하지 못하던 것도 여기서 한다.
#
# a  범주별로 그 범주의 방어 시스템 중 섬에 속한 비율. Fig 2c 였던 것이다
# b  섬 하나의 크기. 시스템 수와 길이
# c  섬 개수가 조립 연속성에 달려 있는가. 섬을 부르려면 방어 시스템 3개가 같은
#    contig 에 있어야 하므로 그럴 것이라고 보았는데, **분석 집합에서는 그렇지
#    않다.** Spearman 이 +0.03 이고 섬 개수별 N50 중앙값이 평평하다. 분석 집합이
#    이미 N50 500 kb 이상만 모은 집합이고 섬은 길어야 수십 kb 이므로, 이 안에서는
#    contig 가 더 길어져도 얻을 것이 없다. 문턱이 그 문제를 이미 처리했다.
#
#    그래서 이 패널은 한계를 고백하는 것이 아니라 한계가 아님을 보인다. Fig 2b 에서
#    방어 섬의 종 사이 몫이 15.8% 로 가장 낮은 것이 조립 잡음 때문이 아니라는
#    근거다.
#
#    과하게 읽지 않는다. 1,909 개 중 1,342 개가 섬이 0 개라 순위상관에 동점이
#    많으므로 상관값 하나는 약한 근거이고, 집단별 중앙값이 평평한 쪽이 낫다. 그리고
#    이것은 500 kb 위에서만 본 것이다. 그 아래가 어떤지는 요소 주석을 분석 집합에만
#    돌렸으므로 볼 수 없다 (Methods).
#
# inputs (analysis/rework/function_204/)
#   fig2_island_categories.csv        132_fig2_inputs.R
#   phase3_defence_islands_bakta.csv  phase3_defence_islands_bakta.R
#   phase3_island_counts_bakta.csv    같은 곳
#   phase5_analysis_table_bakta.csv   분석 집합을 가리는 데 쓴다
#   FINAL_NUMBERS.csv                 전체 비율
#
# output: figures_204/FigS_islands.{pdf,png}
#         figures_204/panels/FigS_islands{a,b,c}.rds   <- Source Data 용
# usage:  conda activate R44_env ; Rscript S_islands.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
FIG  <- file.path(ROOT, "figures_204")
PAN  <- file.path(FIG, "panels")
dir.create(PAN, showWarnings = FALSE, recursive = TRUE)

say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

# 부제에 해석 문장이 들어 있다. 투고용 그림의 관행은 아니다. 패널에는 사실만 두고
# 해석은 legend 와 Results 가 맡는 것이 보통이고, 그림 안에 결론이 있으면 독자가
# 그림을 보기 전에 결론을 읽는다. 지금은 읽기를 돕기 위해 일부러 남겨 두었다.
# 투고 전에 모든 그림에서 한 번에 걷어내기로 했다 (2026-10-27 결정).
#
# 잘림은 PNG 가 아니라 PDF 에서 본다. PNG 에서 잘려 보이던 것이 PDF 에서는 멀쩡했다.
BS    <- 8
NAVY  <- "#1F3A5F"
STEEL <- "#5B8CA8"
GREY  <- "#9AA5AD"

TH <- theme_classic(base_size = BS) +
  theme(text = element_text(colour = "grey15"),
        axis.text = element_text(size = BS - 1, colour = "grey25"),
        plot.tag = element_text(size = BS + 3, face = "bold"),
        plot.tag.location = "margin", plot.tag.position = "topleft",
        plot.subtitle = element_text(size = BS - 1, colour = "grey30",
                                     margin = margin(0, 0, 2, 0)),
        plot.margin = margin(3, 4, 3, 4))

rd <- function(f) {
  p <- file.path(FUN, f)
  if (!file.exists(p)) stop("없는 파일: ", p)
  fread(p)
}
need <- function(x, cols, what) {
  miss <- setdiff(cols, names(x))
  if (length(miss)) stop(what, " 에 없는 열: ", paste(miss, collapse = ", "))
}

## --------------------------------------------------------------- 입력 ----
hr("입력")
d   <- rd("phase5_analysis_table_bakta.csv")
ic  <- rd("fig2_island_categories.csv")
isl <- rd("phase3_defence_islands_bakta.csv")
cnt <- rd("phase3_island_counts_bakta.csv")
fn  <- rd("FINAL_NUMBERS.csv")

need(ic,  c("cat", "all", "in_island", "pct_in_island"), "fig2_island_categories.csv")
need(isl, c("genome_id", "n_sys", "span"),               "phase3_defence_islands_bakta.csv")
need(cnt, c("genome_id", "n_islands", "N50"),            "phase3_island_counts_bakta.csv")

# 본 그림과 같은 집합에서만 그린다. 섬 파일이 더 넓은 집합을 담고 있을 수 있다.
isl <- isl[genome_id %in% d$genome_id]
cnt <- cnt[genome_id %in% d$genome_id]
say("분석 집합 %d 균주 가운데 섬 계수가 있는 것 %d", nrow(d), nrow(cnt))
if (nrow(cnt) != nrow(d)) stop("섬 계수가 분석 집합을 모두 덮지 않는다")

say("섬 %d 개, 유전체 %d 개 (%.0f%% 의 균주)",
    nrow(isl), uniqueN(isl$genome_id), 100 * uniqueN(isl$genome_id) / nrow(d))
if (nrow(isl) != 663) stop("섬이 663 개가 아니다. 상류가 바뀌었다")

val <- function(item_exact) {
  v <- fn[item == item_exact, value]
  if (length(v) != 1) stop("FINAL_NUMBERS 에 없거나 유일하지 않다: ", item_exact)
  v
}
overall <- as.numeric(val("defense systems in islands (%)"))
say("전체 방어 시스템 중 섬에 속한 비율 %.1f%%", overall)

## ------------------------------------------------------ a. 범주별 비율 ----
hr("a. 범주별")
ic[, cat := factor(cat, levels = ic[order(pct_in_island), cat])]
print(ic[order(-all), .(cat, all, in_island, pct = round(pct_in_island, 1))])

pa <- ggplot(ic, aes(pct_in_island, cat)) +
  geom_col(width = 0.65, fill = STEEL) +
  geom_vline(xintercept = overall, linetype = "dashed", colour = "grey35", linewidth = 0.35) +
  # 숫자는 막대 밖 한 줄에 선다. "1,253 / 9,869" 가 열세 글자라 오른쪽 여백을
  # 넉넉히 둬야 하고, 좁은 패널에서 잘렸다 (2026-10-27).
  geom_text(aes(x = max(ic$pct_in_island) * 1.03,
                label = sprintf("%s / %s", format(in_island, big.mark = ","),
                                format(all, big.mark = ","))),
            hjust = 0, size = BS / 4.0, colour = "grey30") +
  scale_x_continuous(expand = expansion(mult = c(0, 1.0)),
                     breaks = c(0, 5, 10)) +
  coord_cartesian(clip = "off") +
  labs(x = "Systems in a defense island (%)", y = NULL, tag = "a",
       subtitle = sprintf("counts are systems in an island\nover all systems; dashed, all %.1f%%",
                          overall)) +
  TH

## ----------------------------------------------------------- b. 크기 ----
# 섬 하나가 시스템 몇 개이고 몇 kb 인가. 점이 겹치므로 흩뿌린다. 가로축이 작은
# 정수라 상자그림으로 겹침을 받고, 점을 그 위에 얹는다.
hr("b. 섬의 크기")
isl[, `:=`(kb = span / 1000,
           nsys_grp = factor(fifelse(n_sys >= 6L, "6+", as.character(n_sys)),
                             levels = c(as.character(3:5), "6+")))]
print(isl[, .(islands = .N, median_kb = round(as.numeric(median(kb)), 1)), by = nsys_grp][
  order(nsys_grp)])
say("섬 하나의 중앙값: 시스템 %g 개, %.1f kb",
    median(isl$n_sys), median(isl$kb))

pb <- ggplot(isl, aes(nsys_grp, kb)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, fill = "#EDF1F5",
               colour = "grey35", linewidth = 0.35) +
  geom_jitter(width = 0.18, height = 0, size = 0.5, alpha = 0.3, colour = STEEL) +
  scale_y_log10() +
  labs(x = "Defense systems in the island", y = "Island length (kb, log scale)",
       tag = "b",
       subtitle = sprintf("%s islands\nmedian %g systems, %.1f kb",
                          format(nrow(isl), big.mark = ","),
                          median(isl$n_sys), median(isl$kb))) +
  TH

## ------------------------------------------------ c. 조립 연속성 의존 ----
# 이 패널이 이 그림의 이유다. 섬 개수가 contig 길이에 달려 있는지 본다. 상관과
# 집단별 중앙값을 함께 적는다. 동점이 많아 상관 하나로는 약하기 때문이다.
hr("c. 조립 연속성")
cnt[, grp := factor(fifelse(n_islands >= 3L, "3+", as.character(n_islands)),
                    levels = c("0", "1", "2", "3+"))]
rho <- cor(cnt$N50, cnt$n_islands, method = "spearman")
say("섬 개수와 contig N50 의 Spearman 상관 %+.3f", rho)
print(cnt[, .(genomes = .N, median_N50_kb = round(as.numeric(median(N50)) / 1000)),
          by = grp][order(grp)])

pc <- ggplot(cnt, aes(grp, N50 / 1000)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, fill = "#EDF1F5",
               colour = "grey35", linewidth = 0.35) +
  geom_jitter(width = 0.18, height = 0, size = 0.4, alpha = 0.22, colour = NAVY) +
  scale_y_log10() +
  # 2026-11-17. 문구를 줄였다. "not explained by contiguity here" 와 "Defense
  # islands in the genome" 둘 다 패널 c 보다 넓어 그림 오른쪽으로 넘어갔다
  labs(x = "Defense islands per genome",
       y = "Contig N50 (kb, log scale)", tag = "c",
       subtitle = sprintf("Spearman %+.2f\nnot a contiguity effect", rho)) +
  TH

## ------------------------------------------------------------ 조립 ----
hr("조립")
# 2026-11-17. c 의 몫을 조금 키우고 오른쪽 여백을 늘렸다. a 는 범주 넷뿐이라
# 조금 줄여도 글자가 상하지 않는다
fig <- wrap_plots(pa, pb, pc, nrow = 1, widths = c(1.25, 0.8, 0.95)) &
  theme(plot.margin = margin(2, 9, 2, 4))

ggsave(file.path(FIG, "FigS_islands.pdf"), fig, width = 180, height = 66,
       units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "FigS_islands.png"), fig, width = 180, height = 66,
       units = "mm", dpi = 400)

## Source Data 용. 보조 그림의 rds 는 data.table 이다 (140_source_data.R)
saveRDS(ic[, .(cat = as.character(cat), all, in_island, pct_in_island)],
        file.path(PAN, "FigS_islandsa.rds"))
saveRDS(isl[, .(genome_id, n_sys, span, kb, nsys_grp = as.character(nsys_grp))],
        file.path(PAN, "FigS_islandsb.rds"))
saveRDS(cnt[, .(genome_id, n_islands, N50, grp = as.character(grp))],
        file.path(PAN, "FigS_islandsc.rds"))

hr("쓴 파일")
say("  figures_204/FigS_islands.pdf / .png   180 x 66 mm")
say("  figures_204/panels/FigS_islands{a,b,c}.rds")

hr("legend 에 적을 것")
say("a 의 점선은 전체 방어 시스템의 %.1f%% 이고, 오른쪽 숫자는 섬 안 시스템 수 /", overall)
say("그 범주의 전체 시스템 수다.")
say("b 와 c 의 상자는 중앙값과 사분위수이고 수염은 사분위범위의 1.5 배이며,")
say("바깥값은 상자그림으로 따로 그리지 않고 점으로만 보인다. 점은 가로로 흩뿌렸다.")
say("c 는 섬 개수가 조립 연속성을 따라가지 않음을 보인다. 섬을 부르려면 방어")
say("시스템 3 개가 같은 contig 에 있어야 하지만, 분석 집합은 이미 N50 500 kb 이상")
say("이고 섬은 길어야 수십 kb 라 이 안에서는 차이가 남지 않는다. 그 아래에서도")
say("그렇다는 주장은 하지 않는다. 요소 주석을 분석 집합에만 돌렸기 때문이다.")
say("섬이 0 개인 유전체가 많아 순위상관에 동점이 많으므로, 집단별 중앙값을")
say("함께 적는다.")
