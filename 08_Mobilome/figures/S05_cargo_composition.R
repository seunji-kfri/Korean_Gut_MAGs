#!/usr/bin/env Rscript
# S05_cargo_composition.R
#
# Supplementary Figure S5: what element interiors are actually made of.
#
# Fig 4a reports odds ratios. An odds ratio says how much more concentrated a
# class is inside an element than outside it, and says nothing about how much of
# the interior that class occupies. The two can point in very different
# directions, and here they do.
#
#   Anti-defense genes are 30-fold concentrated inside conjugative elements, and
#   they are 1.5% of the interior. The ratio is large because the background is
#   0.05%, not because anti-defense fills the element.
#
#   Conjugation machinery is 40.2% of a conjugative element interior, the largest
#   single class, and it is the one row Fig 4a leaves out, because those genes
#   define the span. Leaving it out of the odds ratios is right. Leaving it out
#   of the composition would hide what the element mostly is.
#
#   Prophage interiors are 38.2% hypothetical against 8.3% outside. That is the
#   annotation limit, not biology, and it is easier to see as a share than as a
#   ratio.
#
# So this figure carries the denominators that Fig 4a cannot, and panel b names
# the genes themselves, which appear nowhere else in the manuscript.
#
# usage: Rscript S05_cargo_composition.R
#   environment: R44_env
#   output: figures_204/FigS5_cargo_composition.pdf and .png

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
FIG  <- file.path(ROOT, "figures_204")
dir.create(FIG, showWarnings = FALSE)

N_TOP <- 12   # products named per element in panel b

## ------------------------------------------------------------- input ----
f_en <- file.path(FUN, "cargo_step2_enrichment_by_class.tsv")
f_tp <- file.path(FUN, "cargo_step2_top_products.tsv")
stopifnot(file.exists(f_en), file.exists(f_tp))
en <- fread(f_en)
tp <- fread(f_tp)

need <- c("element", "cargo_class", "k_strata", "inside_cds", "outside_cds",
          "in_pct", "out_pct", "OR")
miss <- setdiff(need, names(en))
if (length(miss)) {
  cat("columns in cargo_step2_enrichment_by_class.tsv:\n"); print(names(en))
  stop("columns missing: ", paste(miss, collapse = ", "))
}
stopifnot(all(c("membership", "cargo_class", "product", "n") %in% names(tp)))

## ------------------------------------------------------------- checks ----
# The four odds ratios Fig 4 reports. If any has moved, the element definition or
# the classifier changed and this figure would disagree with the main figure.
ref <- data.table(
  element     = c("prophage", "prophage", "ICE", "ICE"),
  cargo_class = c("defence (tool call)", "anti-defence (tool call)",
                  "defence (tool call)", "anti-defence (tool call)"),
  or_ref      = c(1.12, 5.24, 0.81, 30.01))
chk <- merge(en[, .(element, cargo_class, OR)], ref,
             by = c("element", "cargo_class"))
if (nrow(chk) != 4) stop("the four reference classes were not all found")
chk[, drift := abs(round(OR, 2) - or_ref)]
if (any(chk$drift > 0.01)) {
  print(chk)
  stop("odds ratios differ from the values Fig 4 reports")
}
cat("reference odds ratios reproduce\n")

cat(sprintf("classes %d, elements %s\n", uniqueN(en$cargo_class),
            paste(unique(en$element), collapse = ", ")))
cat(sprintf("strata: %s\n",
            paste(sprintf("%s %s", en[, unique(element)],
                          comma(en[, k_strata[1], by = element]$V1)),
                  collapse = ", ")))
cat(sprintf("CDS inside: %s\n",
            paste(sprintf("%s %s", en[, unique(element)],
                          comma(en[, inside_cds[1], by = element]$V1)),
                  collapse = ", ")))

## -------------------------------------------------------------- labels ----
# Keyword classes are named "(by name)", as in Fig 4a, because the basis of the
# assignment differs from a tool call.
#
# 2026-11-07. 별표를 뺐다. 그림 관례에서 별표는 유의성 표시이고 이 논문도
# Fig 5c 에서 그 뜻으로 쓴다. 같은 논문에서 한 기호가 한쪽은 유의성, 다른 쪽은
# "근거가 약하다" 는 경고로 쓰이면 독자가 강조로 읽는다. 뜻을 이름에 넣는다.
# "(by name)" 는 괄호라 축소해서 읽히므로 의미와 방향이 맞다.
# 2026-11-16. 라벨을 Fig 4a 와 같은 표로 맞춘다. 전에는 이 스크립트가 자료의 범주
# 이름을 손봐서 쓰고 Fig 4a 는 자기 표를 썼는데, 그 결과 같은 범주가 두 그림에서
# 다른 이름으로 나왔다. "anti-defence" 대 "Anti-defense systems" 가 그 예다. 철자도
# 갈렸다(defence / defense). 보조 그림은 Fig 4a 를 받치는 그림이므로 읽는 사람이
# 두 그림을 줄 단위로 맞춰 볼 수 있어야 한다. 이 표는 135_fig4_cargo.R 의 LAB 과
# 같아야 하고, 한쪽을 고치면 다른 쪽도 고친다.
LAB <- c(
  "anti-defence (tool call)"                  = "Anti-defense systems",
  "anti-defence (keyword)"                    = "Anti-restriction (by name)",
  "defence (tool call)"                       = "Defense systems",
  # Fig 4a 에는 없는 줄이다. 거기서는 이 유전자들이 접합 시스템의 구간을 정의해
  # 오즈비가 동어반복이라 뺐다. 구성에서는 빼면 안 되므로 여기에만 있다
  "conjugation machinery (tool call)"         = "Conjugation machinery",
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
  # Fig 4a 는 "Other annotated (reference)" 다. 거기서는 이 범주가 오즈비의
  # 기준선이기 때문이고, 구성에는 기준선이 없으므로 괄호를 떼고 쓴다
  "other, annotated"                          = "Other annotated")

clean_lab <- function(x) {
  y <- unname(LAB[x])
  if (anyNA(y)) stop("라벨 표에 없는 범주: ",
                     paste(unique(x[is.na(y)]), collapse = ", "))
  y
}
en[, lab := clean_lab(cargo_class)]
EL <- c("prophage" = "Prophage", "ICE" = "Conjugation system")
en[, el := factor(EL[element], levels = unname(EL))]

# 줄 순서도 Fig 4a 를 따른다. 135_fig4_cargo.R 의 규칙을 그대로 옮긴 것이고, 같은
# 입력 파일을 읽으므로 두 그림의 순서가 저절로 일치한다. 공유 비율로 정렬하면
# 그림은 예뻐지지만 독자가 Fig 4a 로 돌아가 줄을 다시 찾아야 하고, 비율은 이미
# 점의 가로 위치가 말하고 있어서 정렬이 더해 주는 정보가 적다.
CM <- unname(LAB[["conjugation machinery (tool call)"]])
KW <- unname(LAB[["anti-defence (keyword)"]])
TC <- unname(LAB[["anti-defence (tool call)"]])
o   <- en[lab != CM & !is.na(OR)]
ord <- o[element == "ICE"][order(OR), lab]
ord <- c(ord, setdiff(o[order(OR), lab], ord))
ord <- unique(ord)
ord <- c(ord, setdiff(unique(en[lab != CM, lab]), ord))   # OR 이 없는 줄은 뒤로
if (all(c(KW, TC) %in% ord)) {           # 키워드 줄을 도구 호출 줄 바로 아래에
  ord <- ord[ord != KW]
  ord <- append(ord, KW, after = match(TC, ord) - 1L)
}
ord <- c(ord, CM)                        # 맨 위. Fig 4a 에 없으므로 순서에도 없다
en[, lab := factor(lab, levels = ord)]

TH <- theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(linewidth = 0.15),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 10),
        strip.background = element_blank(),
        axis.text.y = element_text(size = 6.5))

PAL <- c("Inside the element" = "#1f6f8b", "Rest of the genome" = "grey60")

## ------------------------------------- a. share of the interior ----
# Shares run from 0.01% to 40%, so the axis is log10. The segment between the
# two points is the enrichment; its position on the axis is the share. Fig 4a
# shows only the first of those.
ca <- melt(en[, .(el, lab, `Inside the element` = in_pct,
                  `Rest of the genome` = out_pct)],
           id.vars = c("el", "lab"), variable.name = "pos", value.name = "pct")
ca[, pos := factor(pos, levels = names(PAL))]
sg <- dcast(ca, el + lab ~ pos, value.var = "pct")
setnames(sg, c("el", "lab", "ins", "out"))

pa <- ggplot(ca, aes(pct, lab)) +
  geom_segment(data = sg, aes(x = out, xend = ins, y = lab, yend = lab),
               colour = "grey75", linewidth = 0.4, inherit.aes = FALSE) +
  geom_point(aes(colour = pos), size = 1.3) +
  scale_colour_manual(values = PAL, name = NULL) +
  # The smallest share, conjugation machinery outside a conjugative element at
  # 0.012%, sits on the panel border without this. Nothing is being clipped, but
  # a point touching the frame reads as if it were.
  # 2026-11-16. 눈금을 100% 까지 박는다. 전에는 마지막 눈금이 10% 여서 이 패널에서
  # 가장 큰 값(접합 시스템 내부의 접합 기구 40.2%)이 눈금 바깥에 떠 있었다. 로그
  # 축에서는 10% 와 40% 의 간격이 1% 와 4% 의 간격과 같아서, 선형 축에 익숙한 눈에는
  # "10% 조금 넘는 값" 으로 읽힌다. 비율이므로 100% 가 자연스러운 천장이고, 천장을
  # 보이면 독자가 축이 어디까지 가는지 안다
  # 2026-11-16 두 번째. "0.01%" 꼴로 소수점을 맞춰 적었더니 100% 눈금이 생긴 뒤
  # 글자가 너무 길어졌다. 왼쪽 패널의 "100.00%" 가 오른쪽 패널의 "0.01%" 와 붙고
  # 오른쪽 끝 글자는 그림 밖으로 잘렸다. 눈금이 다섯 개뿐이고 자리마다 자릿수가
  # 다르므로 글자를 그냥 박아 둔다. 패널 사이도 띄우고 오른쪽 여백을 준다
  scale_x_log10(breaks = c(0.01, 0.1, 1, 10, 100),
                labels = c("0.01%", "0.1%", "1%", "10%", "100%"),
                limits = c(NA, 100),
                expand = expansion(mult = c(0.05, 0.02))) +
  facet_wrap(~ el, nrow = 1) +
  labs(x = "Share of coding sequences (log scale)", y = NULL) +
  TH + theme(legend.position = "bottom", legend.margin = margin(t = -4),
             panel.spacing.x = unit(4, "mm"),
             plot.margin = margin(2, 7, 2, 2))

## ------------------------------------------- b. the genes themselves ----
# Products inside each element, by count. Genes lying inside both a prophage and
# a conjugative element are excluded, as they are in Fig 4c, because they would
# be counted on both sides.
tp2 <- tp[membership %in% c("prophage", "ICE")]
cat(sprintf("\nproducts listed inside elements: %s rows, %s excluded as 'both'\n",
            comma(nrow(tp2)), comma(tp[membership == "both", .N])))

# "hypothetical protein" is dropped. It is the most frequent product in both
# element classes by a wide margin, 61,000 inside prophages, and leaving it in
# compresses every named product to an invisible bar. What it would show is
# already in panel a, where hypothetical is 38.2% of a prophage interior. This
# panel is for the products that carry a name.
HIDE <- "hypothetical protein"
hid <- tp2[product == HIDE]
if (nrow(hid)) {
  cat(sprintf("omitted from panel b: '%s', %s\n", HIDE,
              paste(sprintf("%s %s", hid$membership, comma(hid$n)), collapse = ", ")))
  tp2 <- tp2[product != HIDE]
}

# Bakta writes the same product under more than one capitalisation, so
# "Phage portal protein" and "phage portal protein" arrive as separate rows and
# split one gene's count across two. Counts are merged on the lower-cased name
# and the most frequent spelling is kept as the label. The class assignment is
# unaffected: the classifier matched both spellings to the same class.
tp2[, pkey := tolower(product)]
dupes <- tp2[, .(forms = uniqueN(product)), by = .(membership, pkey)][forms > 1]
if (nrow(dupes)) {
  cat(sprintf("products merged across capitalisation: %d\n", nrow(dupes)))
  print(head(tp2[dupes, on = .(membership, pkey)][
    order(membership, pkey), .(membership, product, n)], 8))
}
setorder(tp2, membership, pkey, -n)
tp2 <- tp2[, .(product = product[1], cargo_class = cargo_class[1], n = sum(n)),
           by = .(membership, pkey)]

setorder(tp2, membership, -n)
top <- tp2[, head(.SD, N_TOP), by = membership]
top[, el := factor(EL[membership], levels = unname(EL))]
top[, cls := clean_lab(cargo_class)]

# Long product names are truncated for the axis; the full names are in the
# supplementary table.
short <- function(x, n = 44) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "~"), x)
top[, plab := short(product)]
# The axis factor carries the element so that each facet orders its own
# products; the prefix is stripped when the labels are drawn.
top[, key := paste(membership, plab)]
setorder(top, el, n)
top[, key := factor(key, levels = unique(key))]

cls_lv <- top[, .(m = sum(n)), by = cls][order(-m), cls]
CPAL <- c("#1f6f8b", "#e0a458", "#9c6b9c", "#6b8f71", "#b4656f", "#7d8fa0",
          "#c3b5d6", "#8fb996", "#dcdcdc")[seq_along(cls_lv)]
names(CPAL) <- cls_lv
top[, cls := factor(cls, levels = cls_lv)]

pb <- ggplot(top, aes(n, key, fill = cls)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = CPAL, name = NULL) +
  scale_y_discrete(labels = function(x) sub("^(prophage|ICE) ", "", x)) +
  scale_x_continuous(expand = expansion(c(0, 0.05))) +
  facet_wrap(~ el, nrow = 1, scales = "free") +
  labs(x = sprintf("Coding sequences inside the element (%s omitted)", HIDE),
       y = NULL) +
  guides(fill = guide_legend(nrow = 3)) +
  TH + theme(legend.position = "bottom", legend.margin = margin(t = -4),
             axis.text.y = element_text(size = 5.6))

## ---------------------------------------------------------- assemble ----
# free() on the lower row: panel b carries long product names on its vertical
# axis and would otherwise reserve the same left margin in panel a (PATHS.md).
fig <- pa / free(pb) +
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag.location = "margin")

## ------------------------------------------- panel rds (Source Data) ----
# 140_source_data.R 이 이 rds 에서 Supp Fig 의 Source Data 를 만든다. 패널이 실제로
# 그리는 열만 담는다. 2026-10-20 신설 (MANUSCRIPT_PLAN 작업 순서 16번).
PAN <- file.path(FIG, "panels")
dir.create(PAN, showWarnings = FALSE, recursive = TRUE)
pan <- function(x, nm) {
  x <- as.data.table(x)
  saveRDS(x, file.path(PAN, paste0(nm, ".rds")))
  cat(sprintf("  panels/%s.rds  %d 행 %d 열\n", nm, nrow(x), ncol(x)))
}
cat("panel rds\n")
pan(ca, "FigS5a")
pan(top[, .(el, product, cls, n)], "FigS5b")

ggsave(file.path(FIG, "FigS5_cargo_composition.pdf"), fig,
       width = 180, height = 185, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "FigS5_cargo_composition.png"), fig,
       width = 180, height = 185, units = "mm", dpi = 400)

cat(sprintf("\nwritten:\n  %s\n  %s\n",
            file.path(FIG, "FigS5_cargo_composition.pdf"),
            file.path(FIG, "FigS5_cargo_composition.png")))

## ------------------------------------------------- values for the legend ----
cat("\nvalues to carry into the legend and FINAL_NUMBERS\n")
w <- dcast(en[, .(element, lab, in_pct)], lab ~ element, value.var = "in_pct")
setorder(w, -ICE)
cat("\nshare of the interior, the five largest in each element\n")
cat("  conjugative element\n")
print(head(en[element == "ICE"][order(-in_pct),
          .(lab, in_pct = round(in_pct, 2), out_pct = round(out_pct, 3),
            OR = round(OR, 2))], 5))
cat("  prophage\n")
print(head(en[element == "prophage"][order(-in_pct),
          .(lab, in_pct = round(in_pct, 2), out_pct = round(out_pct, 3),
            OR = round(OR, 2))], 5))

cat("\nthe point the Results must make\n")
# One row per class. grepl("^anti-defence") matched both the tool-call and the
# keyword class once the keyword class was added, and sprintf recycled silently
# over the two, printing two contradictory lines. Exact matches, one row each.
#
# The arguments must not be named after a column of en. An argument called el
# was masked by the el column built above, so element == el compared the table
# to itself and matched nothing.
one <- function(.element, .class) {
  r <- en[element == .element & cargo_class == .class]
  if (nrow(r) != 1L) stop(sprintf("expected one row for %s / %s, got %d",
                                  .element, .class, nrow(r)))
  r
}
a_ice <- one("ICE", "anti-defence (tool call)")
cat(sprintf("  anti-defense inside conjugative elements: OR %.2f but %.2f%% of the interior\n",
            a_ice$OR, a_ice$in_pct))
cat(sprintf("  the ratio is large because the background is %.3f%%\n", a_ice$out_pct))
k_ice <- one("ICE", "anti-defence (keyword)")
cat(sprintf("  anti-restriction by name, same element: OR %.2f, %.2f%% of the interior, background %.4f%%\n",
            k_ice$OR, k_ice$in_pct, k_ice$out_pct))
cat(sprintf("  the two together are %.2f%% of the interior\n",
            a_ice$in_pct + k_ice$in_pct))
c_ice <- en[element == "ICE" & grepl("^conjugation machinery", cargo_class)]
cat(sprintf("  conjugation machinery is %.1f%% of the interior, the largest class, and is\n",
            c_ice$in_pct))
cat("  the row Fig 4a leaves out as circular\n")
h_pv <- en[element == "prophage" & cargo_class == "hypothetical"]
cat(sprintf("  prophage interiors are %.1f%% hypothetical against %.1f%% outside\n",
            h_pv$in_pct, h_pv$out_pct))

# Conjugation machinery inside prophages. Small as a share but a 15-fold ratio,
# and it must not be read as prophages carrying conjugation machinery. The two
# element classes overlap: some coding sequences lie inside both, which is why
# Fig 4c and panel b here exclude them.
cm_pv <- en[element == "prophage" & grepl("^conjugation machinery", cargo_class)]
cat(sprintf("\nconjugation machinery inside prophages: %.2f%% of the interior, OR %.1f\n",
            cm_pv$in_pct, cm_pv$OR))
cat("  this is element overlap, not prophage cargo. The figure legend must say so,\n")
cat("  or a reader takes it as prophages carrying conjugation machinery.\n")

cat("\ncheck the panel tags and the product names in the PDF, not the PNG (PATHS.md)\n")
