#!/usr/bin/env Rscript
# 121_fig4_relations.R   (v3, 2026-09-23, Mundlak)
#
# 2026-10-20. 출력 이름을 원고 번호에 맞췄다.
#
# 2026-10-12 에 그림 번호를 바꾸면서 원고만 고치고 스크립트의 출력 이름은 두었다.
# 그 결과 이 스크립트가 쓰는 `panels/Fig4*.rds` 를 `135_fig4_cargo.R` 도 쓰고 있어
# 나중에 돈 쪽이 이겼고, `140_source_data.R` 의 Fig4 시트에 다른 그림의 자료가
# 들어갔다. 파일 이름은 원고 번호와 같아야 한다.
#
# Fig 4. Within species, anti-defense content tracks ICE burden; the defense-side
# associations are small, and most of what the random-intercept model showed for
# them comes from differences between species.
#
# The estimator follows DECISION_RULES.md section 11: the Mundlak within-species
# slope is the primary result, the between-species slope is shown beside it.
#
# a  Within-species standardized slopes (points, 95% CI) for the nine defense-side
#    x element pairs, coloured by the section 11 verdict; between-species slopes
#    as open diamonds. Anti-defense ~ ICE stands apart. Defense ~ IS and
#    islands ~ ICE are mostly between-species. The anti-defense ~ prophage cell
#    is marked as cargo from panel b.
# b  Cargo check on the within-species slope, gene counts per Mb for both bars.
# c  The section 3 interaction test split into within and between components.
#    x is the component, colour the element class; the bracket over each pair is
#    the interaction test (internal against external slope in that component).
#    Within species the classes are not distinguished; the between component is
#    what produced the original "opposite" result.
# d  Anti-defense against defense content, centred within species.
# e  Cognate pairs, Mundlak within-species OR.
#
# Every value is read from a results file.
#
# inputs (analysis/rework/function_204/)
#   mundlak_effects_bakta.csv            123_mundlak.R
#   mundlak_interaction_bakta.csv        123_mundlak.R
#   mundlak_cargo_bakta.csv              124_mundlak_sensitivity.R
#   phase4_adf_pairing_within_bakta.csv  phase4_adf_pairing_bakta.R
#   phase5_analysis_table_bakta.csv
#
# output: figures_204/Fig4_relations.{pdf,png} and panel files
# usage:  Rscript 121_fig4_relations.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

ROOT <- path.expand("~/Analysis/CRISPRome")

# 2026-10-24. 표시 라벨을 "Conjugation system" 으로 바꾼다. CONJScan 검출에는 접합
# 기구를 갖춘 T4SS 뿐 아니라 relaxase 만 있는 MOB 와 손상된 dCONJ 가 함께 들어 있어
# (구간 기준 530 / 229 / 91), "conjugative element" 는 집합보다 좁은 이름이었다.
# 자료의 값은 "ICE" 로 그대로 두고 사람이 읽는 자리에만 이 상수를 쓴다.
ICE_LAB <- "Conjugation system"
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
        plot.tag = element_text(size = BS + 4, face = "bold"),
        plot.tag.location = "margin",
        plot.tag.position = "topleft",
        plot.subtitle = element_text(size = BS - 1, colour = NAVY, face = "bold",
                                     margin = margin(0, 0, 2, 0)),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = BS - 1),
        legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, 1, 0),
        plot.margin = margin(3, 4, 3, 4))
inside_legend <- theme(legend.position = "inside",
                       legend.position.inside = c(0.99, 0.99),
                       legend.justification = c(1, 1),
                       legend.background = element_blank(),
                       legend.spacing.y = unit(0.5, "mm"))

sav <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf)
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 400)
}
fmtp <- function(p) if (p < 1e-3) sprintf("%.1e", p) else sprintf("%.2f", p)

## ------------------------------------------------------------- 1. data ----
hr("1. data")
mu <- fread(file.path(FUN, "mundlak_effects_bakta.csv"))
mi <- fread(file.path(FUN, "mundlak_interaction_bakta.csv"))
mc <- fread(file.path(FUN, "mundlak_cargo_bakta.csv"))
cg <- fread(file.path(FUN, "phase4_adf_pairing_within_bakta.csv"))[model == "mundlak"]
d  <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
MEAS <- c("internal_IS", "external_prophage", "external_ICE")
if (nrow(cg) == 0) stop("no Mundlak rows in the cognate file; rerun phase4_adf_pairing_bakta.R")

## ------------------------------------------------------ b. cargo check ----
hr("b. cargo check, within species")
# 2026-11-18. 막대가 셋이다. 가운데 "Inside elements" 는 결과가 아니라 **눈금**이다.
# 순환이 그대로 살아 있는 설명변수여서 거의 기계적으로 양수가 나오고, 그 크기를
# 보여야 독자가 All genes 를 가늠할 수 있다. 회색을 주어 결과 막대 둘과 구분한다
SETS <- c("All genes", "Inside elements", "Outside elements")
mc[, `:=`(el = factor(fifelse(outcome == "external_ICE", ICE_LAB, "Prophage"),
                      levels = c("Prophage", ICE_LAB)),
          set = factor(set, levels = SETS),
          # 2026-11-18. 원단위를 쓴다. 한때 a 와 단위를 맞추려고 표준화했다가
          # 되돌렸다.
          #
          # a 는 자연 단위가 서로 다른 측정값 아홉을 한 축에 놓으므로 표준화 말고
          # 방법이 없다. b 는 **같은 측정값 하나를 세 가지로 센 것**이고 셋 다
          # 유전자/Mb 라 표준화할 이유가 없다. 원단위면 "anti-defense 유전자가
          # Mb 당 하나 늘 때 요소 밀도가 얼마나 느나" 가 세 막대에서 같은 뜻이다.
          #
          # 표준화는 각 변수를 자기 sd 로 나누므로 드문 변수의 기울기를 키우고
          # 흔한 변수의 기울기를 깎는다. 그 탓에 접합에서 All genes 와 Inside
          # elements 가 0.3768 대 0.3767 로 겹쳤는데, 아무 뜻도 없는 우연이고
          # 독자는 그리다 만 그림으로 본다.
          #
          # within_std 는 자료 파일에 그대로 남겨 둔다. a 와의 대조 점검에 쓴다.
          lo = within - 1.96 * within_se, hi = within + 1.96 * within_se)]
mc[, lab := fifelse(within_p < 0.05, sprintf("%+.3f", within), "n.s.")]
print(mc[, .(el, set, within = round(within, 4), within_std = round(within_std, 4),
             p = signif(within_p, 2))])
cargo_ph  <- mc[el == "Prophage" & set == "All genes", within_p] < 0.05 &&
             mc[el == "Prophage" & set == "Outside elements", within_p] >= 0.05
cargo_ice <- mc[el == ICE_LAB & set == "All genes", within_p] < 0.05 &&
             mc[el == ICE_LAB & set == "Outside elements", within_p] >= 0.05
say("cargo: prophage %s, ICE %s", cargo_ph, cargo_ice)

pb <- ggplot(mc, aes(el, within, fill = set)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_col(width = 0.74, position = position_dodge(width = 0.8),
           colour = "white", linewidth = 0.3) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.8),
                width = 0.16, linewidth = 0.4, colour = "grey30") +
  geom_text(aes(y = pmax(hi, 0), label = lab), position = position_dodge(width = 0.8),
            vjust = -0.5, size = BS / 3.5, colour = "grey25") +
  scale_fill_manual(values = setNames(c(WARM, GREY, STEEL), SETS), name = NULL) +
  # 2026-10-24. factor 수준은 ICE_LAB 그대로 두고(위 cargo 판정이 그 수준으로
  # 비교한다) 축에 그릴 때만 공백에서 줄을 나눈다. 한 줄로 두면 이 좁은 패널에서
  # "Prophage" 와 "Conjugation system" 이 붙어 "ProphageConjugation system" 으로
  # 읽힌다. "Prophage" 에는 공백이 없어 그대로 남는다.
  scale_x_discrete(labels = function(x) sub(" ", "\n", x)) +
  scale_y_continuous(limits = c(min(0, min(mc$lo)) * 1.15, max(mc$hi) * 1.4),
                     expand = expansion(mult = c(0, 0.02))) +
  guides(fill = guide_legend(ncol = 1)) +
  # 2026-11-18. "Within-species coefficient" 만으로는 무엇과 무엇의 관계인지
  # 패널 안에서 알 수 없어 legend 를 봐야 했다. x 축이 결과변수(프로파지 / 접합
  # 시스템)를 이미 말하므로 y 축이 설명변수를 말하면 둘이 맞물린다. c 의 축 문구와
  # 같은 꼴이다. 부제가 아니라 축에 넣는 이유는, 해석성 부제는 투고 전에 걷어낼
  # 것이고 축은 남기 때문이다
  # 2026-11-24. "slope on anti-defense genes per Mb" 가 anti-defense 를 **결과변수**
  # 로 읽혔다. 외부 검토자가 이 축을 "β for anti-defense gene abundance" 로 옮겨
  # 적었는데 그러면 회귀 방향이 뒤집힌다. 회귀 용어로 "slope on X" 는 X 가 설명변수
  # 라는 뜻이 맞지만 읽는 쪽은 "slope of X" 로 받는다. "slope of A on B" 는 거꾸로
  # 읽힐 수 없는 꼴이라 결과변수를 축에 적는다. 두 변수 다 per Mb 다
  # (external_prophage = prophages/Mb, external_ICE = conjugation systems/Mb).
  labs(x = NULL, y = "Within-species slope of elements per Mb\non anti-defense genes per Mb",
       tag = "b") + th + inside_legend +
  theme(axis.text.x = element_text(lineheight = 0.9))

## ------------------------------------------- a. within and between slopes ----
hr("a. within-species and between-species slopes, nine cells")
a9 <- mu[outcome %in% MEAS]
if (nrow(a9) != 9) stop("expected nine cells")
STAT <- c("Within-species relation", "Not consistent across species", "Not detected")
a9[, status := factor(fifelse(verdict == "within-species relation", STAT[1],
                      fifelse(verdict == "not detected", STAT[3], STAT[2])), levels = STAT)]
a9[, `:=`(lo = within_std - 1.96 * within_std_se, hi = within_std + 1.96 * within_std_se)]
a9[, cargo := exposure == "adf" &
     ((outcome == "external_prophage" & cargo_ph) | (outcome == "external_ICE" & cargo_ice))]
# 2026-11-17. 아홉 줄 모두 적는다. 전에는 "Not detected 가 아니면" 적었는데, 그러면
# 라벨의 유무가 색과 똑같은 것을 두 번 말하고(둘 다 판정을 가리킨다), 통과한 칸만
# 골라 강조한 것처럼 읽힌다. 숫자는 색이 말하지 않는 것을 말해야 한다. 회색 줄의
# 값이 보여야 주 결과와의 크기 차이가 눈에 들어온다. 라벨은 이미 데이터 오른쪽에
# 한 칸을 비워 쓰고 있어 아홉으로 늘려도 공간을 새로 쓰지 않는다
a9[, lab := sprintf("%+.3f", within_std)]
# labels sit in one column right of all data, so they read as within-species values
LABX <- max(c(a9$hi, a9$between_std)) + 0.04

# 2026-11-18. " (cargo)" 꼬리표를 뺐다. 이유 둘.
#
# 중복이다. 바로 옆 b 가 그 검사를 전부 보여주고, 프로파지 막대가 n.s. 로 주저앉는
# 모습이 표시 하나보다 분명하다.
#
# 그리고 그림 안에 뜻이 없는 약어다. cargo gene 이라는 말 자체는 이 분야에서 쓰지만,
# 본문에서 한 번 정의하고 쓰는 것과 그림에 괄호로 던지는 것은 다르다. 한 칸에만
# 붙은 표시는 편집자가 고른 강조처럼도 읽힌다. 숫자 라벨을 아홉 줄 모두에 적기로 한
# 2026-11-17 의 판단과 같은 자리다.
#
# 아래 cargo 열과 cargo_ph / cargo_ice 는 지우지 않는다. 콘솔 점검에 쓰고,
# FIGURE_LEGENDS.md 의 Fig 5 문단이 그 판정을 글로 적는다.
OUT_LAB <- c(internal_IS = "IS", external_prophage = "Prophage",
             external_ICE = "Conjugation\nsystem")
EXP_LAB <- c(defence = "Defense gene\ncontent", isl = "Defense\nislands",
             adf = "Anti-defense\ngenes")
a9[, out  := factor(OUT_LAB[outcome], levels = rev(OUT_LAB))]
a9[, expo := factor(EXP_LAB[exposure], levels = EXP_LAB)]
print(a9[order(expo, -as.integer(out)),
         .(exposure, outcome, within = round(within_std, 3),
           between = round(between_std, 3), status, cargo)])

# a light rule under each exposure block except the last
SEP <- data.table(expo = factor(EXP_LAB[1:2], levels = EXP_LAB))
pa <- ggplot(a9, aes(y = out)) +
  geom_hline(data = SEP, aes(yintercept = 0.4), colour = "grey80", linewidth = 0.35) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_point(aes(x = between_std, shape = "Between species"), size = 1.9,
             colour = "grey45", stroke = 0.5) +
  geom_errorbar(aes(xmin = lo, xmax = hi, colour = status), width = 0.28,
                linewidth = 0.5, orientation = "y") +
  geom_point(aes(x = within_std, colour = status, shape = "Within species"), size = 1.9) +
  geom_text(aes(x = LABX, label = lab, colour = status),
            hjust = 0, size = BS / 3.3, show.legend = FALSE) +
  facet_grid(expo ~ ., switch = "y") +
  scale_colour_manual(values = setNames(c(WARM, LIGHT, GREY), STAT),
                      name = NULL, drop = FALSE) +
  scale_shape_manual(values = c(`Within species` = 16, `Between species` = 5),
                     name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.32))) +
  coord_cartesian(clip = "off") +
  guides(colour = guide_legend(ncol = 1, order = 1),
         shape = guide_legend(ncol = 1, order = 2,
                              override.aes = list(colour = c("grey45", "grey15")))) +
  labs(x = "Standardized slope (SD per SD)", y = NULL, tag = "a") +
  th +
  theme(legend.position = "right", legend.justification = "center",
        legend.box = "vertical", legend.box.just = "left",
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0, hjust = 1, size = BS - 1,
                                         lineheight = 0.9),
        panel.spacing.y = unit(1.5, "mm"))

## ---------------------------------------------------- c 패널은 뺐다 ----
# 2026-11-19. 내부/외부 상호작용 패널을 Fig 5 에서 뺐다.
#
# 그 패널이 더하는 것이 a 와 b 에 이미 거의 다 있었다. a 에서
# `anti-defense ~ IS`(-0.016)와 `~ 접합`(+0.380)의 신뢰구간이 겹치지도 않아 둘이
# 다르다는 것은 눈으로 판정된다. 요소 밖 비교는 b 가 한다. 남는 기여는 하나의 모형
# 안에서 한 형식적 검정뿐인데, 차이가 이만큼 크면 검정이 설득을 더해 주지 않는다.
#
# 게다가 그 패널은 프로파지와 접합을 **묶어야** 했다. 둘이 다르게 행동한다는 것이
# 이 논문의 다른 주장이므로, 묶은 값에는 "사실은 접합이 끌고 있다" 는 주석을 달아야
# 했다. 주석이 필요한 그림은 보통 잘못 설계된 그림이다.
#
# 상호작용 결과 자체는 버리지 않는다. 123_mundlak.R 이 계속 계산해
# mundlak_interaction_bakta.csv 에 쓰고, 그 파일이 Supp Table S6 의 `interaction`
# 시트로 실린다. 본문은 숫자로 인용한다.
#
# 아래 패널들의 글자가 한 칸씩 당겨졌다. d -> c, e -> d.

## ------------------------------------- d. defense against anti-defense ----
hr("d. anti-defense against defense, centred within species")
da <- mu[outcome == "adf" & exposure == "defence"]
d[, `:=`(xc = defence - mean(defence), yc = adf - mean(adf)), by = species_cluster]
say("Mundlak within %+.4f (p %s)", da$within, fmtp(da$within_p))

pc <- ggplot(d, aes(xc, yc)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_point(size = 0.35, alpha = 0.25, colour = STEEL) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              colour = NAVY, fill = PALE, linewidth = 0.5) +
  labs(x = "Defense genes per Mb\n(centered within species)",
       y = "Anti-defense genes per Mb\n(centered within species)",
       tag = "c") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4,
           label = sprintf("Within \u03b2 = %+.4f, P = %s", da$within, fmtp(da$within_p)),
           size = BS / 3.6, colour = NAVY) + th

## ----------------------------------------------------- e. cognate pairs ----
hr("e. cognate pairs, Mundlak within species")
CG_LAB <- c(Anti_CRISPR = "Anti-CRISPR\n\u2192 CRISPR-Cas",
            Anti_RM = "Anti-RM\n\u2192 RM",
            Anti_Thoeris = "Anti-Thoeris\n\u2192 Thoeris")
cg <- cg[anti %in% names(CG_LAB)]
cg[, lab := factor(CG_LAB[anti], levels = rev(CG_LAB[anti[order(-with_inh)]]))]
cg[, nlab := sprintf("%d / %d", both, with_inh)]
print(cg[, .(anti, OR = round(OR, 2), lo = round(lo, 2), hi = round(hi, 2),
             both, with_inh, p_adj = signif(p_adj, 2))])

pd <- ggplot(cg, aes(OR, lab)) +
  geom_vline(xintercept = 1, colour = "grey75", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, linewidth = 0.5,
                colour = NAVY, orientation = "y") +
  geom_point(size = 1.9, colour = NAVY) +
  geom_text(aes(x = hi, label = nlab), hjust = -0.2, size = BS / 3.4, colour = "grey35") +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) +
  coord_cartesian(xlim = c(0.25, 5), clip = "off") +
  labs(x = "Odds ratio, target defense\n(within species)", y = NULL, tag = "d") +
  th + theme(axis.text.y = element_text(lineheight = 0.9))

## ------------------------------------------------------------- assemble ----
hr("assembling")
# 2026-11-24. 아래 다섯 줄이 패널 넷을 다섯 이름으로 쓰고 있었다. pc 가 c 와 d 로
# 두 번 저장되고 pd 가 e 로 저장되어, 낱장 미리보기 Fig5d_defadf 는 사실 패널 c 의
# 그림이었다. 합쳐진 Fig 5 는 pa~pd 를 바로 쓰므로 영향이 없었고 낱장만 틀렸다.
sav(pa, "Fig5a_within_between", 110, 75)
sav(pb, "Fig5b_cargo",           75, 60)
sav(pc, "Fig5c_interaction",     70, 60)
sav(pd, "Fig5d_cognate",         80, 50)

# reading order: a b on top, c d e below; a is faceted and freed from alignment
top <- wrap_plots(free(pa), pb, nrow = 1, widths = c(1.75, 0.6))
bot <- wrap_plots(pc, pd, nrow = 1, widths = c(1.05, 0.95))
# 2026-11-19. 아래 줄이 셋에서 둘로 줄면서 각 패널이 넓어졌는데 높이가 그대로라
# e(지금 d)의 점 셋이 세로로 과하게 벌어졌다. 아래 줄 몫을 줄이고 그림 전체 높이도
# 165 에서 148 mm 로 낮춘다
fig <- wrap_plots(free(top), free(bot), ncol = 1, heights = c(1.3, 0.85)) &
  theme(plot.margin = margin(2, 5, 2, 5))
# panel objects for the Source Data file (140_source_data.R)
dir.create(file.path(FIG, "panels"), showWarnings = FALSE)
for (nm in c("a", "b", "c", "d"))
  if (exists(paste0("p", nm), inherits = FALSE))
    saveRDS(get(paste0("p", nm)), file.path(FIG, "panels", sprintf("Fig5%s.rds", nm)))

sav(fig, "Fig5_relations", 180, 148)

hr("done")
say("Fig5_relations.pdf/png  180 x 148 mm")
