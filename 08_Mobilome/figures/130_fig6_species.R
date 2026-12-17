#!/usr/bin/env Rscript
# 130_fig6_species.R   (v1, 2026-09-23)
#
# 2026-10-20. 출력 이름을 원고 번호에 맞췄다.
#
# 2026-10-12 에 그림 번호를 바꾸면서 원고만 고치고 스크립트의 출력 이름은 두었다.
# 그 결과 이 스크립트가 쓰는 `panels/Fig4*.rds` 를 `135_fig4_cargo.R` 도 쓰고 있어
# 나중에 돈 쪽이 이겼고, `140_source_data.R` 의 Fig4 시트에 다른 그림의 자료가
# 들어갔다. 파일 이름은 원고 번호와 같아야 한다.
#
# Fig 6. Species by species, anti-defense ~ ICE holds and defense ~ prophage
# holds weakly; defense ~ IS does not.
#
# a-c  Per-species slopes, ranked, on the Fig 5a scale (SD per SD over the
#      analysis set). Colour marks species significant on their own. Dashed line
#      and band: pooled random-effects estimate and its 95% CI. The x range is
#      shared across the three panels so the slopes can be compared by eye.
#      Species intervals that run past it are cut at the edge and the cut end
#      carries an arrowhead. The species set differs by panel; the run prints
#      the clipped and total counts per cell, and those are the numbers to quote.
#
# 2026-12-06. 패널 a 의 species 집합이 줄었다. 125_fig5_inputs.R 이 접합 보유량을
# 노출이 아니라 결과로 쓰는 칸에서 Actinomycetota 를 적합 전에 뺀다. 그 門에서
# 제4형 분비 기구가 한 건도 검출되지 않아 접합 보유량이라고 부를 수 없는 값을
# species 수준 해석에 쓰고 있었다. 이 스크립트는 125 의 출력을 그대로 읽으므로
# 패치할 로직이 없고, 다시 돌리면 새 집합이 반영된다.
# d    Pooled estimates of the three, with the number of species pointing each way.
# e    ICE-internal removal (tautology_check.R). Each species standardized by its
#      own SD, so the scale differs from a-d. Lines join one species before and
#      after; diamonds are the pooled estimates.
#
# Every value is read from a results file.
#
# inputs (analysis/rework/function_204/)
#   fig5_species_bakta.csv, fig5_meta_bakta.csv   125_fig5_inputs.R
#
# output: figures_204/Fig6_species.{pdf,png} and panels/Fig6{a..e}.rds
# usage:  Rscript 130_fig5_species.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
FIG  <- file.path(ROOT, "figures_204")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

BS    <- 8
NAVY  <- "#1F3A5F"
STEEL <- "#5B8CA8"
WARM  <- "#C4703D"
LIGHT <- "#E0B999"
GREY  <- "#9AA5AD"
PALE  <- "#D8E1E8"

th <- theme_classic(base_size = BS) +
  theme(text = element_text(colour = "grey15"),
        axis.text = element_text(size = BS - 1, colour = "grey25"),
        axis.title = element_text(size = BS),
        plot.title = element_text(size = BS, face = "bold", margin = margin(0, 0, 1, 0)),
        plot.subtitle = element_text(size = BS - 1, colour = "grey30",
                                     margin = margin(0, 0, 2, 0)),
        plot.tag = element_text(size = BS + 4, face = "bold"),
        plot.tag.location = "margin",
        plot.tag.position = "topleft",
        legend.cell.size = unit(3, "mm"),
        legend.text = element_text(size = BS - 1),
        plot.margin = margin(3, 4, 3, 4))

sav <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf)
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 400)
}

## ------------------------------------------------------------- 1. data ----
hr("1. data")
sp <- fread(file.path(FUN, "fig5_species_bakta.csv"))
me <- fread(file.path(FUN, "fig5_meta_bakta.csv"))
# 왜 셋이고 넷이 아닌가. 네 번째로 `anti-defense -> prophage` 가 당연히 후보인데
# (종 안 기울기 +0.157, p 1.6e-07) 세 가지 이유로 뺐다. 심사자가 물을 수 있으므로
# 여기에 적어둔다. 근거 수치는 MANUSCRIPT_PLAN.md 의 해당 절에 있다.
#   1. 화물 검사를 통과하지 못한다. 요소 밖 유전자만 쓰면 +0.137 -> -0.011 (p 0.75).
#      프로파지 안의 유전자를 세는 것은 산수이므로, 밖에 아무것도 남지 않으면
#      "프로파지가 많은 strain 에 anti-defense 가 많다" 는 그 프로파지가 싣고 있는
#      유전자를 센 결과일 뿐이다. 접합은 밖에도 남는다 (+0.085, p 1.4e-08).
#   2. species 수준 기준을 통과하지 못한다. 33/59 양, pooled p 0.19.
#   3. N50 문턱에 민감하다. 750 kb 에서 0.157 -> 0.082 로 반이 되는데 거기서도
#      유의하다. 유의한 채로 계수가 움직이므로 검정력 문제로 설명되지 않는다.
#      나머지 세 관계는 750 kb 에서 사실상 그대로고 1 Mb 에서만 작아지는데,
#      거기서는 strain 이 1,909 -> 744 로 61% 줄어든다.
# 1 은 "프로파지가 anti-defense 를 싣지 않는다" 는 뜻이 아니다. 프로파지 안에 370
# 개가 있다. 프로파지 보유량이 그 안에 든 유전자 너머를 말해주지 않는다는 뜻이다.
KEYS <- c("adf_ICE", "def_prophage", "def_IS")
# labels are built here, not read from the csv: the arrow loses its encoding mark
# on the way through the file and the server locale then prints "..."
# 제목은 셋 다 두 줄이다. 하나만 두 줄이면 그 패널의 그림 영역이 아래로 밀려
# 나머지 둘과 높이가 어긋난다 (2026-10-20, 개명으로 a 가 길어지면서 겪었다).
# 2026-10-24. "conjugative elements" 를 "conjugation systems" 로 바꿨다. 검출한 것이
# CONJScan 시스템이고 그 62%만 T4SS 를 갖는다 (METHODS 접합 시스템 문단). 글자
# 수가 같아 줄 나눔은 그대로다.
LAB <- c(adf_ICE      = "Anti-defense \u2192\nconjugation systems",
         def_prophage = "Defense \u2192\nprophage",
         def_IS       = "Defense \u2192\nIS")
print(me[, .(cell, meta = round(meta, 3), lo = round(lo, 3), hi = round(hi, 3),
             positive, species, sig_pos, sig_neg)])

## ----------------------------------------------------- a-c. caterpillars ----
hr("a-c. species slopes")
SIG <- c("Positive, P < 0.05", "Negative, P < 0.05", "Not significant")
abc <- sp[cell %in% KEYS]
abc[, sig := factor(fifelse(p < 0.05 & beta > 0, SIG[1],
                    fifelse(p < 0.05 & beta < 0, SIG[2], SIG[3])), levels = SIG)]
# 2026-11-21. 부제에 BH 보정 뒤 남는 species 수를 함께 적는다. 보정 전 P 만 적으면
# b 의 9 개와 c 의 4 개가 실체 있는 species 들로 읽히는데, 보정하면 둘 다 0 이다
# (b 와 c 는 relation 하나당 61 번 검정이고 우연히 기대되는 수가 3 개다. a 는
# Actinomycetota 를 뺀 뒤 검정 수가 더 적으므로 기대 수도 그만큼 작다. 세 칸의
# 검정 수는 아래 nq 와 clipped/species 출력이 적는다). 색은 보정 전 P 에
# 둔다. 점이 0.8 pt 라 채움/비움으로는 구분이 안 되고, 색의 뜻은 "이 species 자기
# 회귀에서 P<0.05" 라는 사실 진술이어서 틀리지 않는다. 보정은 부제가 맡는다.
# Table S7 의 species_slopes 시트가 species 별 P 와 q 를 모두 싣는다.
abc[, q := p.adjust(p, "BH"), by = cell]
nq <- abc[, .(sig_q = sum(q < 0.05)), keyby = cell]
print(nq)
XL <- quantile(c(abc$lo_std, abc$hi_std), c(0.03, 0.97))
XL <- c(min(XL[1], me[cell %in% KEYS, lo]), max(XL[2], me[cell %in% KEYS, hi]))
# 2026-11-21. 눈금 숫자가 패널 경계에 걸려 잘렸다. t 임계값으로 바꾸면서 구간이
# 길어져 범위가 넓어졌고, 바깥 눈금이 하필 범위 끝에 떨어졌다. 눈금을 정수로
# 고정하고 범위를 그 바깥으로 띄운다
# 눈금을 바깥쪽 정수로 잡고, 범위를 그 바깥으로 0.15 띄운다. 순서가 중요하다.
# 먼저 범위를 패딩하고 안쪽 정수를 뽑으면 바깥 눈금이 사라져 축이 비어 보인다
BRK <- seq(floor(XL[1]), ceiling(XL[2]), by = 1)
XL  <- range(BRK) + c(-0.15, 0.15)
say("shared x range %.3f to %.3f; breaks %s", XL[1], XL[2],
    paste(BRK, collapse = " "))
# 범위를 넘는 구간은 가장자리에서 잘리고, 잘린 끝에 화살표를 단다. 화살표가
# 없으면 독자가 "여기서 끊었다" 와 "여기서 끝난다" 를 구분할 수 없다
abc[, `:=`(lclip = lo_std < XL[1], rclip = hi_std > XL[2])]
print(abc[, .(clipped = sum(lclip | rclip), species = .N), keyby = cell])

cat_plot <- function(k, tag) {
  v <- abc[cell == k][order(beta_std)]
  v[, rank := .I]
  m <- me[cell == k]
  ggplot(v, aes(y = rank)) +
    annotate("rect", xmin = m$lo, xmax = m$hi, ymin = -Inf, ymax = Inf,
             fill = PALE, alpha = 0.7) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = m$meta, linetype = "dashed", colour = NAVY, linewidth = 0.4) +
    geom_errorbar(aes(xmin = lo_std, xmax = hi_std, colour = sig), width = 0,
                  linewidth = 0.3, orientation = "y") +
    geom_segment(data = v[rclip == TRUE], show.legend = FALSE,
                 aes(x = XL[2] - 0.20, xend = XL[2], y = rank, yend = rank,
                     colour = sig), linewidth = 0.3,
                 arrow = arrow(length = unit(0.7, "mm"), type = "open")) +
    geom_segment(data = v[lclip == TRUE], show.legend = FALSE,
                 aes(x = XL[1] + 0.20, xend = XL[1], y = rank, yend = rank,
                     colour = sig), linewidth = 0.3,
                 arrow = arrow(length = unit(0.7, "mm"), type = "open")) +
    geom_point(aes(x = beta_std, colour = sig), size = 0.8) +
    scale_colour_manual(values = setNames(c(WARM, NAVY, GREY), SIG), name = NULL,
                        drop = FALSE) +
    scale_x_continuous(breaks = BRK) +
    coord_cartesian(xlim = XL) +
    labs(x = "Standardized slope (SD per SD)", y = "Species, ranked",
         title = LAB[[k]],
         # 2026-11-21. 부제를 없앴다. 세 가지를 적고 있었는데 셋 다 자리가 따로
         # 있다. P < 0.05 의 개수는 색이 가리키는 점을 세면 되고(20, 9, 4 개),
         # positive/species 는 패널 d 가 세 relation 모두 적고 있으며, BH 뒤
         # 개수는 Results 본문이 말한다. a-c 는 분포와 pooled 추정치만 보인다.
         # 수치는 Table S7 의 species_slopes 시트에 species 별로 다 있다.
         tag = tag) +
    th + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}
# one legend only, on b, which has all three categories
pa <- cat_plot("adf_ICE", "a") + theme(legend.position = "none")
pb <- cat_plot("def_prophage", "b") + theme(legend.position = "bottom")
pc <- cat_plot("def_IS", "c") + theme(legend.position = "none")

## -------------------------------------------------------- d. pooled three ----
hr("d. pooled estimates")
dd <- me[cell %in% KEYS]
VER <- c("within-species relation", "detected, not consistent at species level")
VER_LAB <- c("Within-species relation", "Not consistent across species")
dd[, `:=`(lab = factor(LAB[cell], levels = rev(LAB[KEYS])),
          ver = factor(VER_LAB[match(verdict, VER)], levels = VER_LAB),
          txt = sprintf("%d/%d positive", positive, species))]

pd <- ggplot(dd, aes(meta, lab, colour = ver)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, linewidth = 0.5,
                orientation = "y") +
  geom_point(size = 2) +
  geom_text(aes(x = max(dd$hi), label = txt), hjust = -0.25, size = BS / 3.4,
            colour = "grey30", show.legend = FALSE) +
  scale_colour_manual(values = setNames(c(WARM, LIGHT), VER_LAB), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.6))) +
  guides(colour = guide_legend(nrow = 1)) +
  labs(x = "Pooled species slope (SD per SD)", y = NULL, tag = "d") +
  th + theme(legend.position = "top", legend.justification = "left",
             legend.margin = margin(0, 0, 1, 0))

## ------------------------------------------------ e. ICE-internal removal ----
hr("e. removal of element-internal genes")
SETS <- c(taut_all = "All anti-defense\ngenes", taut_free = "Outside the\nelements")
ee <- sp[cell %in% names(SETS)]
both <- intersect(ee[cell == "taut_all", species_cluster], ee[cell == "taut_free", species_cluster])
ee <- ee[species_cluster %in% both]
ee[, set := factor(SETS[cell], levels = SETS)]
em <- me[cell %in% names(SETS)]
em[, set := factor(SETS[cell], levels = SETS)]
say("species in both %d", length(both))
print(em[, .(cell, meta = round(meta, 3), positive, species)])

pe <- ggplot(ee, aes(set, beta_std)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(aes(group = species_cluster), colour = "grey82", linewidth = 0.3) +
  geom_point(size = 0.7, colour = GREY) +
  geom_errorbar(data = em, aes(x = set, ymin = lo, ymax = hi), inherit.aes = FALSE,
                width = 0.12, linewidth = 0.6, colour = NAVY,
                position = position_nudge(x = 0.22)) +
  geom_point(data = em, aes(x = set, y = meta), inherit.aes = FALSE, shape = 23,
             size = 2.4, fill = NAVY, colour = NAVY,
             position = position_nudge(x = 0.22)) +
  labs(x = NULL, y = "Species slope, anti-defense \u2192\nconjugation systems (SD)",
       subtitle = sprintf("Positive species %d/%d \u2192 %d/%d",
                          em[cell == "taut_all", positive], em[cell == "taut_all", species],
                          em[cell == "taut_free", positive], em[cell == "taut_free", species]),
       tag = "e") +
  th + theme(axis.text.x = element_text(lineheight = 0.9))

## ------------------------------------------------------------- assemble ----
hr("assembling")
sav(pa, "Fig6a_adf_conjugative", 60, 70)
sav(pb, "Fig6b_def_prophage", 60, 70)
sav(pc, "Fig6c_def_IS", 60, 70)
sav(pd, "Fig6d_pooled", 90, 55)
sav(pe, "Fig6e_tautology", 80, 60)

top <- wrap_plots(pa, pb, pc, nrow = 1)
bot <- wrap_plots(pd, pe, nrow = 1, widths = c(1.15, 0.85))
fig <- wrap_plots(free(top), free(bot), ncol = 1, heights = c(1.25, 1.0)) &
  theme(plot.margin = margin(2, 5, 2, 5))
# panel objects for the Source Data file (140_source_data.R)
dir.create(file.path(FIG, "panels"), showWarnings = FALSE)
for (nm in c("a", "b", "c", "d", "e"))
  if (exists(paste0("p", nm), inherits = FALSE))
    saveRDS(get(paste0("p", nm)), file.path(FIG, "panels", sprintf("Fig6%s.rds", nm)))

sav(fig, "Fig6_species", 180, 160)

hr("done")
say("Fig6_species.pdf/png  180 x 160 mm")
