#!/usr/bin/env Rscript
# 135_fig4_cargo.R
#
# Fig 4. What mobile elements carry, and what belongs to the host.
#
# Fig 3 shows where anti-defense genes sit. This asks the same question of
# every functional class at once, within genome, and the answer separates two
# things that have been counted together. Anti-defense genes are element cargo
# in both element classes. Defense systems are not: counted the same way in the
# same genomes they sit at the background rate. Acquired resistance
# determinants are cargo of the conjugative class only.
#
# Each genome supplies its own 2x2 table of (class, other CDS) x (inside
# element, outside), combined by Mantel-Haenszel stratified on genome.
# Stratifying on genome controls species, strain, genome size and annotation
# batch together, so the species structure that forced the Mundlak
# decomposition in Fig 4 does not arise here.
#
# Two things the panels are built to stop a reader from concluding.
#
#   Conjugation machinery is not plotted. Those genes define the ICE span, so
#   their odds ratio is a tautology, and at about 7,000 it would set the axis
#   alone.
#
#   Element interiors displace ordinary annotated genes: inside an ICE the
#   "other, annotated" class sits near 0.16. Every annotated class is pushed
#   down with it, so a class below 1 is not thereby depleted. That class is
#   drawn as the reference, and what the figure asserts is the distance
#   between classes measured against the same denominator, not the distance
#   from 1.
#
# output: figures_204/Fig4_cargo.{pdf,png} and panel files
# usage: Rscript 135_fig4_cargo.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

ROOT <- path.expand("~/Analysis/CRISPRome")

# 2026-10-24. 표시 라벨을 "Conjugation system" 으로 바꾼다. CONJScan 검출에는 접합
# 기구를 갖춘 T4SS 뿐 아니라 relaxase 만 있는 MOB 와 손상된 dCONJ 가 함께 들어 있어
# (구간 기준 530 / 229 / 91), "conjugative element" 는 집합보다 좁은 이름이었다.
# 자료의 값은 "ICE" 로 그대로 두고 사람이 읽는 자리에만 이 상수를 쓴다.
ICE_LAB <- "Conjugation system"

# 2026-11-11. AntiDefenseFinder 의 유형 이름 `NADP` 는 모델 폴더 이름이고, 그 안의
# 모델은 NARP1 / NARP2 다. NARP 는 NAD+ reconstitution pathway 로, NAD+ 를 고갈시켜
# 감염을 중단시키는 방어(Thoeris 계열)에 맞서 NAD+ 를 다시 채우는 쪽이다. `NADP` 를
# 그대로 쓰면 조효소 NADP+ 로 읽히는데 무관한 체계다. 자료의 값은 그대로 두고 사람이
# 읽는 자리에만 이 상수를 쓴다.
# 2026-11-16. 그림에는 짧은 이름만 쓴다. 풀어쓴 형태는 Fig 3d 의 y 라벨 중 가장
# 길어서 가운데 줄의 가로 배분을 밀었고, 패널 글자가 제 패널에서 떨어져 c 가 b 위에
# 앉았다. 풀어쓰기는 legend 가 맡는다.
NARP_LAB <- "NARP"
FUN  <- file.path(ROOT, "analysis/rework/function_204")
FIG  <- file.path(ROOT, "figures_204")
dir.create(FIG, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

BS    <- 8
NAVY  <- "1F3A5F"
ACC   <- "1F5673"
STEEL <- "5B8CA8"
WARM  <- "C4703D"
GREY  <- "9AA5AD"
PALE  <- "D8E1E8"

EL <- c("Prophage", ICE_LAB)
ELC <- setNames(c(paste0("#", ACC), paste0("#", WARM)), EL)

th <- theme_classic(base_size = BS) +
  theme(text = element_text(colour = "grey15"),
        axis.text = element_text(size = BS - 1, colour = "grey25"),
        axis.title = element_text(size = BS),
        plot.tag = element_text(size = BS + 4, face = "bold"),
        plot.tag.location = "margin",
        plot.tag.position = "topleft",
        plot.subtitle = element_text(size = BS - 1, colour = paste0("#", NAVY),
                                     face = "bold", lineheight = 0.95,
                                     margin = margin(0, 0, 2, 0)),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = BS - 1),
        legend.title = element_text(size = BS - 1),
        plot.margin = margin(3, 4, 3, 4))

sav <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf)
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 400)
}

## ------------------------------------------------------------- 1. data ----
hr("1. data")
f_cls <- file.path(FUN, "cargo_step2_enrichment_by_class.tsv")
f_amr <- file.path(FUN, "cargo_step3_amr_enrichment.tsv")
f_adf <- file.path(FUN, "cargo_step2_adf_by_type.tsv")
# 2026-11-24. 유형별 농축. b 는 요소 안의 구성만 보이고 바깥과 비교하지 않으므로
# "이 유형이 요소 안에 몰린다" 를 말하지 못한다. 그 빈 자리를 c 가 메운다
f_ade <- file.path(FUN, "cargo_step4_adf_type_enrichment.tsv")
stopifnot(file.exists(f_cls), file.exists(f_amr), file.exists(f_adf),
          file.exists(f_ade))
cls <- fread(f_cls, sep = "\t")
amr <- fread(f_amr, sep = "\t")
adf <- fread(f_adf, sep = "\t", na.strings = c("", "NA"))

cls[, element := factor(ifelse(element == "ICE", ICE_LAB, "Prophage"),
                        levels = EL)]
amr[, element := factor(ifelse(element == "ICE", ICE_LAB, "Prophage"),
                        levels = EL)]
say("classes %d, AMR rows %d, anti-defence type rows %d",
    uniqueN(cls$cargo_class), nrow(amr), nrow(adf))

REF_CLASS <- "other, annotated"
DROP <- "conjugation machinery (tool call)"

## -------------------------------------------------- a. class enrichment ----
hr("a. enrichment by functional class")
a <- cls[cargo_class != DROP & !is.na(OR)]
say("dropped as circular: %s", DROP)

# readable labels; the tool-call classes keep the marker so a reader knows the
# difference between a system call and a product-name match
LAB <- c(
  "anti-defence (tool call)"                  = "Anti-defense systems",
  # Anti-restriction families the tool did not call. Kept apart from the line
  # above rather than merged into it: that line is what AntiDefenseFinder
  # called and the odds ratio the manuscript reports rests on it. The two are
  # placed next to each other below so a reader sees them as one subject.
# 2026-11-07. 별표를 뺐다. 그림 관례에서 별표는 유의성 표시이고 이 논문도
# Fig 5c 에서 그 뜻으로 쓴다. 같은 논문에서 한 기호가 한쪽은 유의성, 다른 쪽은
# "근거가 약하다" 는 경고로 쓰이면 독자가 강조로 읽는다. 뜻을 이름에 넣는다.
# "(by name)" 는 괄호라 축소해서 읽히므로 의미와 방향이 맞다.
  "anti-defence (keyword)"                    = "Anti-restriction (by name)",
  "defence (tool call)"                       = "Defense systems",
  "acquired resistance determinant (keyword)" = "Resistance determinants (by name)",
  "antimicrobial efflux or export (keyword)"  = "Efflux and export (by name)",
  "metal or metalloid resistance (keyword)"   = "Metal resistance (by name)",
  "conjugation related"                       = "Conjugation related",
  "phage structural"                          = "Phage structural",
  "transposase or integrase"                  = "Transposase, integrase",
  "toxin, antitoxin or bacteriocin"           = "Toxin, antitoxin",
  "restriction or methylation"                = "Restriction, methylation",
  "regulation and signalling"                 = "Regulation, signalling",
  "transport"                                 = "Transport",
  "carbohydrate active"                       = "Carbohydrate active",
  "hypothetical"                              = "Hypothetical",
  "domain assignment only"                    = "Domain only",
  "other, annotated"                          = "Other annotated (reference)")
a[, lab := LAB[cargo_class]]
if (a[is.na(lab), .N]) stop("unlabelled class: ",
                            paste(a[is.na(lab), unique(cargo_class)], collapse = ", "))

ord <- a[element == ICE_LAB][order(OR), lab]
ord <- c(ord, setdiff(a[order(OR), lab], ord))
ord <- unique(ord)

# The two anti-defense rows are moved together. Ordered by odds ratio alone they
# separate, because the keyword class sits above the tool-call class inside
# conjugative elements, and a reader then reads them as unrelated findings. They
# are the same subject detected two ways, so the keyword row is placed directly
# below the tool-call row wherever the latter falls.
KW <- LAB[["anti-defence (keyword)"]]
TC <- LAB[["anti-defence (tool call)"]]
if (all(c(KW, TC) %in% ord)) {
  ord <- ord[ord != KW]
  ord <- append(ord, KW, after = match(TC, ord) - 1L)
}
a[, lab := factor(lab, levels = ord)]
a[, is_ref := cargo_class == REF_CLASS]

print(a[order(element, -OR), .(element, lab, OR = round(OR, 2),
                               lo = round(lo, 2), hi = round(hi, 2),
                               p_adj = signif(p_adj, 2))])

XBR <- c(0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10, 25, 50)
pa <- ggplot(a, aes(OR, lab, colour = element, shape = is_ref)) +
  geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35,
                 position = position_dodge(width = 0.62)) +
  geom_point(size = 1.5, position = position_dodge(width = 0.62)) +
  scale_colour_manual(values = ELC, name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
  scale_x_log10(breaks = XBR, labels = XBR) +
  # Short title. The full statement of what the odds ratio compares belongs in
  # the legend; at full length it ran under the panel below and collided with
  # its axis title.
  labs(x = "Odds ratio, inside against outside the element",
       y = NULL, tag = "a") +
  th + theme(legend.position = "top", legend.justification = "left",
             legend.margin = margin(0, 0, 1, 0),
             panel.grid.major.y = element_line(colour = "grey95",
                                               linewidth = 0.2),
             axis.ticks.y = element_blank())

# the two claims the panel is for, read from the data rather than typed
ri <- function(e, k) a[element == e & cargo_class == k]
say("conjugative element: anti-defense %.1f against defense %.2f, a %.0f-fold difference",
    ri(ICE_LAB, "anti-defence (tool call)")$OR,
    ri(ICE_LAB, "defence (tool call)")$OR,
    ri(ICE_LAB, "anti-defence (tool call)")$OR /
      ri(ICE_LAB, "defence (tool call)")$OR)
say("Prophage: anti-defense %.2f against defense %.2f, a %.0f-fold difference",
    ri("Prophage", "anti-defence (tool call)")$OR,
    ri("Prophage", "defence (tool call)")$OR,
    ri("Prophage", "anti-defence (tool call)")$OR /
      ri("Prophage", "defence (tool call)")$OR)
say("reference class sits at %.2f in the conjugative class and %.2f in prophage",
    ri(ICE_LAB, REF_CLASS)$OR, ri("Prophage", REF_CLASS)$OR)

## ------------------------------------------------------ b. resistance ----
hr("b. acquired resistance determinants")
SUBL <- c(all = "All calls", no_hmm = "Excluding HMM only",
          strict = "Exact, allele, BLASTP")
amr[, sub_lab := factor(SUBL[subset], levels = rev(SUBL))]
amr[, den_lab := factor(ifelse(denominator == "all", "All CDS",
                               "Annotated CDS"),
                        levels = c("All CDS", "Annotated CDS"))]
print(amr[order(element, subset, denominator),
          .(element, sub_lab, den_lab, OR = round(OR, 2),
            inside = inside_gene, p_adj = signif(p_adj, 2))])

# 2026-11-11. 이 패널은 c 가 되었다. 아래 "anti-defence types" 가 b 다. 설명의
# 순서를 따랐다. a 가 기능 범주 전체를 보이고 나면 다음에 올 것은 그 가운데
# anti-defense 가 요소마다 어떻게 구성되는지이고, AMR 민감도는 a 의 획득내성 줄을
# 다른 호출로 다시 재는 뒷받침이라 뒤에 온다. 변수 이름은 패널 글자를 따르므로
# 정의 순서가 b 보다 앞이다.
pd <- ggplot(amr, aes(OR, sub_lab, colour = element, shape = den_lab)) +
  geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35,
                 position = position_dodge(width = 0.65)) +
  geom_point(size = 1.5, position = position_dodge(width = 0.65)) +
  # 2026-11-07. 색 범례를 여기에도 둔다. 전에는 a 의 범례에 기대고 legend 본문에
  # "Colours as in a" 라고만 적었는데, a 의 범례는 그림 맨 위에 있고 이 패널은
  # 아래 오른쪽이라 독자가 되돌아가야 한다. 축도 보는 각도도 달라 같은 그림으로
  # 읽히지도 않는다. 아래에 범례 줄이 이미 있으므로 자리를 새로 만들지 않는다.
  scale_colour_manual(values = ELC, name = NULL) +
  # 2026-11-24. 60 mm 폭에서 "Denominator" 제목과 "Annotated CDS" 가 오른쪽으로
  # 잘려 나갔다. 제목을 떼고 라벨을 줄인다. 분모가 둘이라는 것은 범례에 적는다
  scale_shape_manual(values = c(`All CDS` = 16, `Annotated CDS` = 1),
                     name = NULL,
                     labels = c(`All CDS` = "All CDS",
                                `Annotated CDS` = "Annotated")) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4)) +
  # 2026-11-24. 색 범례를 끈다. 요소 색은 a 와 같고 a 가 위에서 이미 보인다.
  # 폭이 60 mm 라 두 범례를 다 두면 "Denominator" 가 잘려 나간다
  guides(colour = "none", shape = guide_legend(order = 1)) +
  # 2026-11-16. "Odds ratio" 만으로는 패널 안에서 두 가지를 알 수 없었다. 무엇에
  # 대한 비인지(획득내성)와 무엇 대 무엇인지(안 대 밖)다. 줄 이름은 호출의 등급이라
  # 주제를 말하지 않고, a 의 축까지 되돌아가야 했다. 폭이 절반이므로 두 줄로 끊는다
  labs(x = "Acquired resistance,\ninside against outside",
       y = NULL, tag = "d") +
  # 2026-11-16. 가로 한 줄에서 세로 두 줄로. 축 문구를 두 줄로 늘린 뒤로 색 범례와
  # 모양 범례가 한 줄에 들어가지 못해 "Denominator" 제목과 그 키들이 그림 밖으로
  # 잘려 나갔다. 패널 폭이 90 mm 라 가로로는 다시 넣어도 아슬아슬하다
  th + theme(legend.position = "bottom", legend.justification = "left",
             legend.box = "vertical", legend.box.just = "left",
             legend.spacing.x = unit(2, "mm"),
             legend.margin = margin(0, 0, 0, 0),
             panel.grid.major.y = element_line(colour = "grey95",
                                               linewidth = 0.2),
             axis.ticks.y = element_blank())

## ------------------------------------------------- b. anti-defence types ----
hr("b. anti-defence system types by element")
# The six genes inside both a prophage and an ICE are left out rather than
# counted twice; the number is small and is stated in the legend.
ad <- adf[membership %in% c("prophage", "ICE") & !is.na(adf_sys)]
ad[, element := factor(ifelse(membership == "ICE", ICE_LAB, "Prophage"),
                       levels = EL)]
ad[, pct := 100 * n / sum(n), by = element]
tot <- ad[, .(n = sum(n)), by = element]
say("anti-defense genes inside an element: %s",
    paste(sprintf("%s %d", tot$element, tot$n), collapse = ", "))
say("excluded, inside both: %d", adf[membership == "both", sum(n)])

# Types with fewer than ten genes across both element classes are pooled.
# Anti-Retron, Anti-CBASS and Anti-Dnd are one to three genes each, which is
# under one per cent of the prophage bar and draws no visible band, so they
# appeared in the key and nowhere in the figure.
MIN_TYPE <- 10
tot_t <- ad[, .(n = sum(n)), by = adf_sys]
small_t <- tot_t[n < MIN_TYPE, adf_sys]
say("pooled into Other (fewer than %d genes): %s",
    MIN_TYPE, paste(sprintf("%s %d", tot_t[adf_sys %in% small_t, adf_sys],
                            tot_t[adf_sys %in% small_t, n]), collapse = ", "))
ad[, lab_t := ifelse(adf_sys %in% small_t, "Other", gsub("_", "-", adf_sys))]

# 2026-11-11. AntiDefenseFinder 의 모델 폴더 이름이 ADF/NADP 이고 그 안에 NARP1.xml
# 과 NARP2.xml 이 있다. 즉 유형의 실제 이름은 NARP(NAD+ reconstitution pathway)이고
# NADP 는 폴더 이름이다. 그대로 두면 조효소 NADP+ 로 읽히는데 그것과는 무관한
# 체계여서 독자가 틀리게 읽을 자리다. 자료의 값은 건드리지 않고 보이는 글자만
# 바꾼다. Fig 3d 도 같은 라벨을 쓴다.
ad[lab_t == "NADP", lab_t := NARP_LAB]
ad <- ad[, .(n = sum(n)), by = .(element, lab_t)]
ad[, pct := 100 * n / sum(n), by = element]

tord <- ad[lab_t != "Other", .(n = sum(n)), by = lab_t][order(-n), lab_t]
ad[, type := factor(lab_t, levels = c(tord, "Other"))]
print(dcast(ad, type ~ element, value.var = "n", fill = 0))

# Distinct hues rather than a ramp. A single-hue ramp is unreadable past about
# four bands, and these are named categories, not an ordered scale. None of
# them is the orange or the navy that mean ICE and prophage in panels a and b.
TPAL <- c("Anti-RM"      = "#2E6F5E",
          "Anti-Thoeris" = "#8FB996",
          "Anti-CRISPR"  = "#7D6B9E",
          "NADP"         = "#C3B5D6",
          "Anti-RecBCD"  = "#9AA5AD",
          "Other"        = "#DCDCDC")
# 색은 자료의 이름(NADP)으로 적어 두고 여기서 보이는 이름으로 바꾼다. c() 안에서는
# 변수를 이름으로 쓸 수 없다
names(TPAL)[names(TPAL) == "NADP"] <- NARP_LAB
miss_t <- setdiff(levels(ad$type), names(TPAL))
if (length(miss_t)) stop("no colour for: ", paste(miss_t, collapse = ", "))
TPAL <- TPAL[levels(ad$type)]

pb <- ggplot(ad, aes(element, pct, fill = type)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.3) +
  # Named in the key rather than inside the bars. Several segments are a few
  # per cent and a label does not fit in 2 mm of bar; putting the names outside
  # lets every type be read, including the ones that make the point about how
  # narrow the ICE set is.
  scale_fill_manual(values = TPAL, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  guides(fill = guide_legend(ncol = 2, keyheight = unit(2.4, "mm"))) +
  # 2026-11-24. 패널 폭이 90 에서 60 mm 가 되면서 x 라벨 둘이 겹쳤다. 줄인다.
  # 범례도 오른쪽에 두면 60 mm 의 절반을 먹으므로 아래로 내린다
  scale_x_discrete(labels = c(Prophage = "Prophage",
                              `Conjugation system` = "Conjugation")) +
  labs(x = NULL, y = "Anti-defense genes (%)", tag = "b") +
  th + theme(legend.position = "bottom", legend.justification = "left",
             legend.key.size = unit(2.6, "mm"),
             legend.text = element_text(size = BS - 1.5),
             legend.margin = margin(0, 0, 0, 1),
             axis.ticks.x = element_blank())

## --------------------------------------- c. enrichment by anti-defence type ----
hr("c. enrichment by anti-defence type")
# b 가 구성, c 가 농축이다. 둘이 겹치지 않는다. Anti-Thoeris 는 오즈비가 크지만
# 프로파지 화물에서 차지하는 몫은 작고, Anti-RM 은 둘 다 크다. "세게 몰려 있다" 와
# "많이 실려 있다" 가 다르다는 것은 b 와 c 가 나란히 있어야 보인다.
#
# 세 가지 표기가 섞인다. 추정된 칸은 점과 신뢰구간, 축을 넘는 끝은 화살촉(Fig 6 과
# 같은 규칙), 그리고 **바깥이 정확히 0 이라 오즈비가 무한대인 칸**은 오른쪽을 향하는
# 화살표다. 그 칸을 비워 두면 "농축이 없다" 로 읽히는데 사실은 가장 센 경우다.
MIN_GENES <- 10L   # 그리는 문턱. 유전자 하나로 "전부 안에 있다" 는 화살표를 세우면
XMAX      <- 5000  # 과한 주장이 된다. 표에는 전부 있다
ARROW_X   <- XMAX * 0.62

ade <- fread(f_ade, sep = "\t")
# 이름을 b 와 맞춘다. NARP 는 NAD+ 재생 경로이고 도구 출력에만 NADP 로 나온다
ade[, adf_type := fifelse(adf_type == "NADP", "NARP",
                          gsub("_", "-", adf_type, fixed = TRUE))]
ade[, element := factor(ifelse(element == "ICE", ICE_LAB, "Prophage"), levels = EL)]
ade[, genes := inside_gene + outside_gene]
keep_t <- ade[, .(tot = sum(genes)), by = adf_type][tot >= MIN_GENES, adf_type]
say("types drawn %d of %d (at least %d genes); left out: %s",
    length(keep_t), uniqueN(ade$adf_type), MIN_GENES,
    paste(setdiff(unique(ade$adf_type), keep_t), collapse = ", "))
dc  <- ade[adf_type %in% keep_t]
est <- dc[status == "estimated"]
inf <- dc[grepl("^every gene", status)]
say("estimated %d, unbounded %d, not drawn %d",
    nrow(est), nrow(inf), nrow(dc) - nrow(est) - nrow(inf))
if (!nrow(est)) stop("no estimable cell. Run cargo_step4_adf_types.R first")

ordk <- rbind(inf[, .(adf_type, key = Inf)], est[, .(adf_type, key = OR)],
              fill = TRUE)[, .(key = max(key)), by = adf_type][order(key)]
LVT <- c(setdiff(keep_t, ordk$adf_type), ordk$adf_type)
for (nm in c("dc", "est", "inf"))
  assign(nm, get(nm)[, adf_type := factor(adf_type, levels = LVT)])
est[, `:=`(hi_cl = pmin(hi, XMAX), clipped = hi > XMAX)]

pc <- ggplot() +
  geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) +
  geom_linerange(data = est, aes(y = adf_type, xmin = lo, xmax = hi_cl,
                                 colour = element),
                 position = position_dodge(width = 0.55), linewidth = 0.4) +
  geom_point(data = est, aes(y = adf_type, x = OR, colour = element),
             position = position_dodge(width = 0.55), size = 1.3) +
  geom_segment(data = est[clipped == TRUE],
               aes(y = adf_type, yend = adf_type, x = hi_cl * 0.75, xend = hi_cl,
                   colour = element),
               position = position_dodge(width = 0.55), linewidth = 0.4,
               arrow = arrow(length = unit(0.7, "mm"), type = "open")) +
  geom_segment(data = inf,
               aes(y = adf_type, yend = adf_type, x = ARROW_X, xend = XMAX,
                   colour = element),
               position = position_dodge(width = 0.55), linewidth = 0.4,
               arrow = arrow(length = unit(1.0, "mm"), type = "open")) +
  geom_text(data = inf, aes(y = adf_type, x = ARROW_X,
                            label = inside_gene, colour = element),
            position = position_dodge(width = 0.55), hjust = 1.3,
            size = BS / 3.6, show.legend = FALSE) +
  scale_x_log10(limits = c(0.7, XMAX), breaks = c(1, 10, 100, 1000),
                labels = c("1", "10", "100", "1,000")) +
  scale_colour_manual(values = ELC, name = NULL) +
  labs(x = "Anti-defense type,\ninside against outside", y = NULL, tag = "c") +
  th + theme(legend.position = "none",
             panel.grid.major.x = element_line(colour = "grey92",
                                               linewidth = 0.25))

## ------------------------------------------------------------- assemble ----
hr("assembling")
sav(pa, "Fig4a_classes",   180, 92)
sav(pb, "Fig4b_adftypes",   60, 58)
sav(pc, "Fig4c_adfenrich",  60, 58)
sav(pd, "Fig4d_amr",        60, 58)

# 2026-11-24. a 가 위에 가로로 눕고 b, c, d 가 아래 한 줄이다. 한때 a 를 왼쪽에
# 세로로 길게 두고 b, c, d 를 오른쪽에 쌓아 보았는데 더 나빴다. **a 에 필요한 것은
# 높이가 아니라 폭이다.** 17 행을 155 mm 로 늘리면 행 간격만 벌어져 프로파지와
# 접합 두 점이 세로로 멀어지고 짝이 안 보인다. 반대로 폭을 99 mm 로 줄이면 긴 라벨과
# 0.05~50 의 로그축이 안 들어가 축 숫자가 겹치고 제목과 범례가 잘린다. 180 mm 안에서
# a 와 나머지 셋에 동시에 폭을 줄 수는 없으므로, a 가 한 줄을 다 쓰는 쪽이 맞다
bot <- wrap_plots(pb, pc, pd, nrow = 1, widths = c(1.0, 1.05, 1.15))
fig <- wrap_plots(free(pa), free(bot), ncol = 1, heights = c(1.0, 0.62)) &
  theme(plot.margin = margin(2, 5, 4, 5))

dir.create(file.path(FIG, "panels"), showWarnings = FALSE)
for (nm in c("a", "b", "c", "d"))
  saveRDS(get(paste0("p", nm)), file.path(FIG, "panels",
                                          sprintf("Fig4%s.rds", nm)))

sav(fig, "Fig4_cargo", 180, 150)

# 2026-11-11. b 와 c 를 맞바꾸면서 이름도 바뀌었다. 예전 이름의 파일이 남아 있으면
# 같은 폴더에 Fig4b 가 둘(amr, adftypes) 있는 꼴이 되어 어느 것이 지금 판인지
# 알 수 없다. 지운다
old_names <- c("Fig4b_amr", "Fig4c_adftypes", "Fig4c_amr")
for (o in old_names) for (ext in c(".pdf", ".png")) {
  f <- file.path(FIG, paste0(o, ext))
  if (file.exists(f)) { file.remove(f); say("지운 예전 이름: %s", basename(f)) }
}

hr("done")
say("Fig4_cargo.pdf/png  180 x 150 mm")
say("")
say("\"(by name)\" marks a keyword class that could be read as a tool-based count")
say("of the thing it names. Only defense, anti-defense and conjugation machinery")
say("come from a detection tool; every other class is a keyword match.")
say("  The resistance row in panel a is one of those; panel c repeats it on")
say("  AMRFinderPlus calls and that is the one to report.")
