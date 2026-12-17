#!/usr/bin/env Rscript
# 120_fig3_localisation.R
#
# Fig 3. Anti-defense genes are strongly enriched within mobile genetic elements.
#
# The strongest result in the paper, and the one that sets up how everything
# after it should be read. Anti-defence genes sit inside prophage and ICE
# regions far more often than their position alone would give; defence systems,
# counted the same way in the same genomes, sit at exactly the rate chance
# predicts. That contrast is what separates cargo from host gene, and it is
# established by position rather than by correlation.
#
# Panel a is the reason the numbers look the way they do. A gene on a contig
# carrying no detected element cannot be placed either way, and folding those
# into "outside" is what made an earlier pass report 88% outside when the answer
# among placeable genes was 55%. The figure states the three categories rather
# than hiding the third.
#
# ICE spans are capped at 100 kb. They are built from the first to the last
# CONJScan gene of a system, which overshoots when a system's genes are
# scattered: 6.6% exceeded 100 kb, up to 1.6 Mb, and an ICE is 20-100 kb.
#
# output: figures_204/Fig3_localisation.{pdf,png} and panel files
# usage: Rscript 120_fig3_localisation.R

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
P2   <- file.path(ROOT, "phase2")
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

th <- theme_classic(base_size = BS) +
  theme(text = element_text(colour = "grey15"),
        axis.text = element_text(size = BS - 1, colour = "grey25"),
        axis.title = element_text(size = BS),
        plot.tag = element_text(size = BS + 4, face = "bold"),
        # 2026-11-17. "margin" 에서 "plot" 으로 바꿨다.
        #
        # margin 은 글자에게 여백 안의 제 칸을 주는데, 가운데 줄처럼 패널 셋을
        # 가로로 붙이면 그 칸이 제 패널 위에 오지 않았다. c 가 b 의 막대 위에,
        # d 가 상자그림 위에 앉아서 독자가 한 칸씩 어긋나게 읽었다. 패널마다
        # y 라벨 길이가 크게 달라 셋의 자연 폭이 제각각인 탓으로 보인다.
        #
        # location = "plot" 은 그 패널 자신의 영역(축과 라벨을 포함한 전체)
        # 왼쪽 위에 글자를 둔다. 기준이 제 패널 안에 있으므로 이웃으로 넘어갈
        # 수 없다. 숫자 위치를 panel 기준으로 주면 밀리던 예전 문제와는 다른
        # 설정이다 (PATHS.md, panel tags 의 기록은 panel 기준에 대한 것)
        plot.tag.location = "plot",
        plot.tag.position = c(0, 1),
        plot.subtitle = element_text(size = BS - 1, colour = paste0("#", NAVY),
                                     face = "bold", lineheight = 0.95,
                                     margin = margin(0, 0, 2, 0)),
        plot.title = element_text(size = BS, face = "bold", hjust = 0),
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
d   <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
adl <- fread(file.path(FUN, "bakta_adf_location.csv"))
dfl <- fread(file.path(FUN, "bakta_defence_location.csv"))
dens <- fread(file.path(FUN, "adf_density_by_region.csv"))
say("strains %d, anti-defence genes %d, defence genes %d",
    nrow(d), nrow(adl), nrow(dfl))

# 2026-11-24. 세 번째 라벨을 "Not placeable" 에서 바꿨다. 그 말은 **결론**을 적고
# 이유를 감춘다. 독자가 알아야 하는 것은 사실이고("그 contig 에 요소가 하나도 안
# 잡혔다") 거기서 "그러니 판정할 수 없다" 는 저절로 따라온다. 결론만 보이면 왜
# 뺐는지를 묻게 된다. 산문에서는 placeable 을 그대로 쓴다. Methods 가
# "not placeable because its contig carries no detected element" 로 둘을 같이
# 적어 정의하므로, 설명을 붙일 수 없는 그림 라벨만 바꾼다
lab3 <- c("inside an element" = "Inside element",
          "outside, same contig" = "Outside, same contig",
          "contig has no element" = "No element on contig")
LEV <- c("Inside element", "Outside, same contig", "No element on contig")
COL3 <- setNames(c(paste0("#", WARM), paste0("#", STEEL), paste0("#", PALE)), LEV)

## --------------------------------------------------------- a. placement ----
hr("a. where genes can be placed")
mk <- function(x, lab) {
  x[, wh := factor(lab3[where], levels = LEV)]
  x[, .(n = .N), by = wh][, `:=`(set = lab, pct = 100 * n / sum(n))]
}
# 2026-11-04. 행 이름이 "Defense systems" 였는데 세고 있는 것은 시스템이 아니라 그
# 시스템에 속한 유전자다. 그림만 보는 독자는 시스템 19,837 개 중 4% 로 읽는데 실제로는
# 방어 유전자 중 4% 다. 두 행 모두 단위를 이름에 적고, Fig 2a 의 "Defense genes per Mb"
# 와 말을 맞춘다.
pa_dat <- rbind(mk(copy(adl), "Anti-defense genes"), mk(copy(dfl), "Defense genes"))
pa_dat[, set := factor(set, levels = c("Defense genes", "Anti-defense genes"))]
print(dcast(pa_dat, set ~ wh, value.var = "n"))

pa <- ggplot(pa_dat, aes(set, pct, fill = wh)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct >= 6, sprintf("%.0f%%", pct), "")),
            position = position_stack(vjust = 0.5), size = BS / 3.2,
            colour = c("white", "white", "grey30")[
              match(pa_dat$wh, LEV)]) +
  scale_fill_manual(values = COL3, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  coord_flip() +
  guides(fill = guide_legend(nrow = 1)) +
  labs(x = NULL, y = "Genes (%)", tag = "a") +
  th + theme(legend.position = "top", legend.justification = "left",
             legend.margin = margin(0, 0, 1, 0),
             axis.ticks.y = element_blank())

## ------------------------------------------------ b. against expectation ----
hr("b. observed against chance")
# figures from bakta_location_analysis.R, computed as the share of each contig
# covered by detected elements
# the expected rate is the share of each contig covered by a detected element,
# recomputed here rather than carried over, so the panel cannot drift from the
# analysis
pos <- fread(file.path(FUN, "bakta_cds_positions.csv"))
pvI <- fread(file.path(P2, "prophage_intervals.tsv"))[
       , .(genome_id, contig, start, end)]
icI <- fread(file.path(FUN, "bakta_ice_intervals.csv"))[
       , .(genome_id, contig, start, end)]
elI <- rbind(pvI, icI)
clen <- pos[, .(len = max(end)), by = .(genome_id, contig)]
cov  <- elI[, .(cov = sum(end - start)), by = .(genome_id, contig)]
bfrac <- merge(clen, cov, by = c("genome_id", "contig"))
bfrac[, frac := pmin(1, cov / len)]

obs_exp <- function(x) {
  m <- merge(x[ok == TRUE], bfrac, by = c("genome_id", "contig"))
  c(100 * mean(m$inside), 100 * mean(m$frac))
}
oa <- obs_exp(adl); od <- obs_exp(dfl)
say("anti-defence %.1f%% vs %.1f%% expected (%.1fx)", oa[1], oa[2], oa[1] / oa[2])
say("defence      %.1f%% vs %.1f%% expected (%.1fx)", od[1], od[2], od[1] / od[2])

SETL <- c("Defense genes", "Anti-defense genes")
pb_dat <- data.table(
  set  = factor(rep(c("Anti-defense genes", "Defense genes"), each = 2), levels = SETL),
  kind = factor(rep(c("Observed", "Expected"), 2),
                levels = c("Observed", "Expected")),
  pct  = c(oa[1], oa[2], od[1], od[2]))
# 2026-11-16. 1.28 에서 올렸다. 막대 끝의 비 라벨이 축 밖으로 나가 "4.0×" 의 ×
# 가 잘렸다. 짧은 "1.4×" 는 살아남아서 흘려 보면 지나치기 쉽다
YB <- max(pb_dat$pct) * 1.45
ratio <- data.table(set = factor(c("Anti-defense genes", "Defense genes"), levels = SETL),
                    lab = sprintf("%.1f\u00d7", c(oa[1] / oa[2], od[1] / od[2])),
                    y = c(oa[1], od[1]))

pb <- ggplot(pb_dat, aes(set, pct, fill = kind)) +
  geom_col(width = 0.62, position = position_dodge(width = 0.7),
           colour = "white", linewidth = 0.3) +
  geom_text(data = ratio, aes(set, y, label = lab), inherit.aes = FALSE,
            size = BS / 2.9, fontface = "bold", colour = paste0("#", NAVY),
            hjust = -0.05) +
  scale_fill_manual(values = c(Observed = paste0("#", WARM),
                               Expected = paste0("#", GREY)),
                    name = NULL) +
  scale_y_continuous(limits = c(0, YB), expand = expansion(mult = c(0, 0.02))) +
  guides(fill = guide_legend(ncol = 1)) +
  coord_flip() +
  labs(x = NULL, y = "Inside an element (%)", tag = "b") +
  th + theme(legend.position = "inside",
             legend.position.inside = c(0.99, 0.02),
             legend.justification = c(1, 0),
             legend.background = element_blank(),
             axis.ticks.y = element_blank())

## ------------------------------------------------------------ c. density ----
hr("c. density inside against outside")
dl <- melt(dens[, .(genome_id, Inside = dens_in, Outside = dens_out)],
           id.vars = "genome_id", variable.name = "region", value.name = "dens")
dl[, region := factor(region, levels = c("Inside", "Outside"))]
say("genomes %d", uniqueN(dl$genome_id))
say("inside %.2f/Mb, outside %.2f/Mb",
    dens[, sum(n_in) / sum(inside / 1e6)], dens[, sum(n_out) / sum(outside / 1e6)])
say("per-genome density range: inside %.1f to %.1f, outside %.1f to %.1f",
    min(dens$dens_in), max(dens$dens_in), min(dens$dens_out), max(dens$dens_out))

# a handful of genomes reach 100-360 per Mb and would flatten everything else;
# the axis stops at the 99th percentile and the count clipped is reported
DRATIO <- (dens[, sum(n_in) / sum(inside / 1e6)]) /
          (dens[, sum(n_out) / sum(outside / 1e6)])
CP <- wilcox.test(dens$dens_in, dens$dens_out, paired = TRUE)$p.value
# 2026-11-17. \ud55c \uc904\uc5d0\uc11c \ub450 \uc904\ub85c. \ud328\ub110 c \uac00 \uc14b \uc911 \uac00\uc7a5 \uc881\uc740\ub370(1.0 : 0.85 : 1.15)
# \uc774 \ubd80\uc81c\ub294 \uadf8 \uce78\ubcf4\ub2e4 \ub113\uc5b4 d \uc758 \uc601\uc5ed\uae4c\uc9c0 \ubed7\uc5c8\uace0, \uac70\uae30\uac00 d \uc758 \ud328\ub110 \uae00\uc790 \uc790\ub9ac\uc5ec\uc11c
# \ub458\uc774 \uacb9\ucce4\ub2e4. \ud3ed\uc744 \ub2e4\uc2dc \ub098\ub204\ub294 \uac83\ubcf4\ub2e4 \ubd80\uc81c\ub97c \ub04a\ub294 \ucabd\uc774 \uc548\uc804\ud558\ub2e4. d \ub294 y \ub77c\ubca8\uc774
# \uae38\uc5b4(Anti-CRISPR (n=658)) \ud3ed\uc744 \ub0b4\uc904 \uc5ec\uc720\uac00 \uc5c6\ub2e4
CLAB <- sprintf("%.1f\u00d7\nP = %s", DRATIO, format(CP, digits = 2, scientific = TRUE))
say("ratio %.1fx, paired Wilcoxon p %.2g", DRATIO, CP)

YMAX <- as.numeric(quantile(dl$dens, 0.99, na.rm = TRUE))
say("axis capped at %.1f per Mb (99th percentile); %d of %d points above",
    YMAX, sum(dl$dens > YMAX, na.rm = TRUE), nrow(dl))

set.seed(1)
samp <- sample(unique(dl$genome_id), min(120, uniqueN(dl$genome_id)))
pc <- ggplot(dl, aes(region, dens)) +
  geom_line(data = dl[genome_id %in% samp], aes(group = genome_id),
            colour = paste0("#", PALE), linewidth = 0.2, alpha = 0.6) +
  geom_boxplot(aes(fill = region), width = 0.42, outlier.shape = NA,
               linewidth = 0.3, alpha = 0.95) +
  scale_fill_manual(values = c(Inside = paste0("#", WARM),
                               Outside = paste0("#", STEEL)), guide = "none") +
  scale_y_continuous(trans = pseudo_log_trans(base = 10, sigma = 0.5),
                     breaks = c(0, 1, 3, 10, 30),
                     limits = c(0, YMAX)) +
  labs(x = NULL, y = "Anti-defense genes per Mb", subtitle = CLAB, tag = "c") + th

## ------------------------------------------------------------- d. by type ----
hr("d. by anti-defence type")
m <- adl[ok == TRUE]
byt <- merge(m[, .(judgeable = .N), by = type],
             m[inside == TRUE, .(inside = .N), by = type],
             by = "type", all.x = TRUE)
byt[is.na(inside), inside := 0L]
byt[, pct := 100 * inside / judgeable]
# 문턱 20. 이 아래에서는 유전자 하나가 백분율을 6~10 점 움직인다. Anti-RecBCD 는
# 16 개 중 16 개로 100%, Other 는 10 개 중 0 개로 0% 가 되어 그림에서 오해를 부른다.
# collect_final_numbers.R 이 같은 문턱을 써야 한다 (2026-11-04 에 10 에서 맞췄다).
# 빠진 유형은 Supp Table S4 에 있고 legend 가 문턱을 밝힌다.
MIN_JUDGEABLE <- 20
byt <- byt[judgeable >= MIN_JUDGEABLE][order(pct)]
byt[, tlab := gsub("_", "-", type)]
byt[tlab == "NADP", tlab := NARP_LAB]      # 위 상수의 주석 참고
byt[, lab := sprintf("%s  (n=%d)", tlab, judgeable)]
byt[, lab := factor(lab, levels = lab)]
print(byt)

pd <- ggplot(byt, aes(lab, pct)) +
  geom_col(width = 0.6, fill = paste0("#", WARM)) +
  geom_text(aes(label = sprintf("%.0f%%", pct)),
            hjust = -0.25, size = BS / 3.2, colour = "grey25") +
  scale_y_continuous(limits = c(0, 132), breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_flip() +
  labs(x = NULL, y = "Inside an element (%)", tag = "d") +
  th + theme(axis.ticks.y = element_blank())

## -------------------------------------------------------- e. genome maps ----
hr("e. representative genome maps")
# Prophages and ICEs almost never share a contig: only 6 contigs in the whole
# set carry both. Drawing one contig per genome would therefore show one element
# type or the other, so each genome contributes every contig that carries an
# element, drawn as a separate track.
SHOW <- c("J0882C30", "EJ3214C4", "J0483C52")
tax <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[
       , .(genome_id, sp_name = species)]
pv  <- fread(file.path(P2, "prophage_intervals.tsv"))
ice <- fread(file.path(FUN, "bakta_ice_intervals.csv"))
pos <- fread(file.path(FUN, "bakta_cds_positions.csv"))

el <- rbind(pv[genome_id %in% SHOW, .(genome_id, contig, start, end, kind = "Prophage")],
            ice[genome_id %in% SHOW, .(genome_id, contig, start, end, kind = ICE_LAB)])
gene <- rbind(
  merge(adl[genome_id %in% SHOW, .(genome_id, contig, locus)],
        pos[, .(genome_id, locus, start, end)],
        by = c("genome_id", "locus"))[, kind := "Anti-defense"],
  merge(dfl[genome_id %in% SHOW, .(genome_id, contig, locus)],
        pos[, .(genome_id, locus, start, end)],
        by = c("genome_id", "locus"))[, kind := "Defense"])

clen <- pos[genome_id %in% SHOW, .(len = max(end)), by = .(genome_id, contig)]
# keep contigs that carry an element, plus the largest contig of each genome
keep <- unique(rbind(unique(el[, .(genome_id, contig)]),
                     clen[order(genome_id, -len), .SD[1], by = genome_id][
                       , .(genome_id, contig)]))
clen <- merge(clen, keep, by = c("genome_id", "contig"))
el   <- merge(el,   keep, by = c("genome_id", "contig"))
gene <- merge(gene, keep, by = c("genome_id", "contig"))

clen <- merge(clen, tax, by = "genome_id")
setorder(clen, genome_id, -len)
clen[, idx := seq_len(.N), by = genome_id]
# internal key only; the drawn label is built with plotmath below. kept ASCII so
# the server locale does not warn on every use
clen[, track := sprintf("%s | contig %d (%.2f Mb)",
                        sp_name, idx, len / 1e6)]
lv <- clen[order(match(genome_id, SHOW), idx), track]
clen[, track := factor(track, levels = rev(lv))]
el   <- merge(el,   clen[, .(genome_id, contig, track)],
              by = c("genome_id", "contig"))
gene <- merge(gene, clen[, .(genome_id, contig, track)],
              by = c("genome_id", "contig"))

say("tracks drawn %d across %d genomes", nrow(clen), uniqueN(clen$genome_id))
print(clen[order(match(genome_id, SHOW), idx),
           .(genome_id, Mb = round(len / 1e6, 2),
             prophage = el[.SD, on = .(genome_id, contig)][kind == "Prophage", .N],
             ICE = el[.SD, on = .(genome_id, contig)][kind == ICE_LAB, .N]),
           by = .(row = seq_len(nrow(clen)))][, row := NULL][])

KC <- setNames(c(paste0("#", ACC), paste0("#", STEEL)), c("Prophage", ICE_LAB))
GC <- c(`Anti-defense` = paste0("#", WARM), Defense = paste0("#", NAVY))

# species names in italics, the contig part upright. plotmath, so no extra
# package is needed
lab_tab <- clen[, .(track = as.character(track), sp_name, idx, len)]
lab_expr <- as.expression(lapply(seq_len(nrow(lab_tab)), function(i) {
  r <- lab_tab[i]
  # %.% is plotmath's centred dot; a literal non-ASCII dot prints as <U+00B7>
  # under the server locale
  bquote(italic(.(r$sp_name)) %.% .(sprintf("contig %d (%.2f Mb)",
                                              r$idx, r$len / 1e6)))
}))
names(lab_expr) <- lab_tab$track

pe <- ggplot() +
  geom_segment(data = clen, aes(x = 0, xend = len / 1e6, y = track, yend = track),
               colour = "grey82", linewidth = 0.8) +
  geom_rect(data = el, aes(xmin = start / 1e6, xmax = end / 1e6,
                           ymin = as.numeric(track) - 0.3,
                           ymax = as.numeric(track) + 0.3, fill = kind),
            alpha = 0.75, colour = NA) +
  geom_point(data = gene, aes(x = start / 1e6, y = track, colour = kind,
                              shape = kind), size = 1.2, stroke = 0.5) +
  scale_fill_manual(values = KC, name = "Region") +
  scale_colour_manual(values = GC, name = "Gene") +
  scale_shape_manual(values = c(`Anti-defense` = 17, Defense = 1), name = "Gene") +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_discrete(labels = function(b) lab_expr[b]) +
  labs(x = "Position (Mb)", y = NULL, tag = "e") +
  th + theme(legend.position = "bottom", legend.box = "horizontal",
             axis.line.y = element_blank(), axis.ticks.y = element_blank(),
             axis.text.y = element_text(size = BS - 2),
             panel.grid.major.x = element_line(colour = "grey94", linewidth = 0.2))

## ------------------------------------------------------------- assemble ----
hr("assembling")
sav(pa, "Fig3a_placement",  95,  35)
sav(pb, "Fig3b_expected",   70,  48)
sav(pc, "Fig3c_density",    62,  60)
sav(pd, "Fig3d_bytype",     85,  45)
sav(pe, "Fig3e_maps",      180,  70)

# building the row explicitly rather than with `|`, which left patchwork
# unable to reconcile the nested heights
# patchwork aligns axes vertically across a nested layout, so the long track
# labels in panel e pushed the rows above it to the right and left panel a with
# a wide empty margin. free() releases each row from that alignment.
mid <- wrap_plots(pb, pc, pd, nrow = 1, widths = c(1.0, 0.85, 1.15))
fig <- wrap_plots(free(pa), free(mid), free(pe), ncol = 1,
                  heights = c(0.42, 1.0, 1.35)) &
  theme(plot.margin = margin(2, 5, 2, 5))
# panel objects for the Source Data file (140_source_data.R)
dir.create(file.path(FIG, "panels"), showWarnings = FALSE)
for (nm in c("a", "b", "c", "d", "e"))
  if (exists(paste0("p", nm), inherits = FALSE))
    saveRDS(get(paste0("p", nm)), file.path(FIG, "panels", sprintf("Fig3%s.rds", nm)))

sav(fig, "Fig3_localisation", 180, 178)

hr("done")
say("Fig3_localisation.pdf/png  180 x 178 mm")
say("")
say("numbers in this figure, for FINAL_NUMBERS.csv:")
say("  placeable anti-defence %d of %d, inside %d (%.1f%%)",
    nrow(m), nrow(adl), m[inside == TRUE, .N], 100 * mean(m$inside))
say("  placeable defence %d of %d, inside %d (%.1f%%)",
    dfl[ok == TRUE, .N], nrow(dfl), dfl[ok == TRUE & inside == TRUE, .N],
    100 * mean(dfl[ok == TRUE]$inside))
say("  density inside %.2f, outside %.2f per Mb",
    dens[, sum(n_in) / sum(inside / 1e6)], dens[, sum(n_out) / sum(outside / 1e6)])
