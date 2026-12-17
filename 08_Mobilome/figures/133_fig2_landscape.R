#!/usr/bin/env Rscript
# 133_fig2_landscape.R   (v1, 2026-09-29)
#
# Fig 2. The mobilome and defensome of the analysis set, and how much of their
# variation lies between species.
#
# a  order x measure matrix. Left block, mobile elements: transposases and
#    integrases per Mb (median), prophages per genome (mean), ICE carriage.
#    Right block: defense genes per Mb (median), carriage of four defense
#    categories, and carriage of anti-defense overall and of its two largest
#    types, Anti-RM and Anti-CRISPR (added 2026-10-22; the single anti-defense
#    column hid that orders differ in which type they carry). Tile colour is the order's value relative to
#    the other orders in that column; numbers are the values. The bottom row is
#    the whole analysis set. 두 Actinomycetota 목의 ICE 보유율에 표시를 단다.
#    그 문에서 T4SS 가 하나도 검출되지 않았다. 모형이 없어서가 아니다. Gram 양성
#    모형은 같은 실행에서 Bacillota 153 유전체에 맞았다 (2026-11-25 확인).
# b  IS families: the 18 named families with the most genes, and the unassigned
#    share; carriage and copies per carrier.
# c  share of each defense category's systems that sit in a defense island,
#    against the overall share.
# d  share of variance between and within species for each measure.
#
# 2026-10-26. Panels b and c leave the main figure. Each carried one number that
# the rest of the paper uses, the unassigned share of IS genes and the overall
# share of systems in an island, and neither is taken up by any later analysis;
# the family census of b is already given in full by Supplementary Figure S3.
# They are still drawn and saved on their own here, so that the supplementary
# figures can take them without recomputing anything.
#
# Panel d was extended at the same time from seven measures to the twelve of
# panel a, plus defense islands, so that a reader does not meet twelve columns
# above and seven bars below. The measures that panel a reports as carriage are
# entered here as counts, since the intraclass correlation of a binary measure
# is not on the scale of that of a count; the unit of each is in its label and a
# category is not always in the unit of its parent (132_fig2_inputs.R).
#
# Every value is read from a results file or FINAL_NUMBERS.csv.
#
# inputs (analysis/rework/function_204/)
#   fig2_order_summary.csv, fig2_is_top.csv, fig2_island_categories.csv,
#   fig2_variance_share.csv                        132_fig2_inputs.R
#   FINAL_NUMBERS.csv                              collect_final_numbers.R
#
# output: figures_204/Fig2_landscape.{pdf,png} and panel files
# usage:  conda activate R44_env ; Rscript 133_fig2_landscape.R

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

BS    <- 7
NAVY  <- "#1F3A5F"
STEEL <- "#5B8CA8"
WARM  <- "#C4703D"
GREY  <- "#9AA5AD"
PALE  <- "#D8E1E8"

th <- theme_classic(base_size = BS) +
  theme(text = element_text(colour = "grey15"),
        axis.text = element_text(size = BS - 1, colour = "grey25"),
        plot.tag = element_text(size = BS + 3, face = "bold"),
        plot.tag.location = "margin", plot.tag.position = "topleft",
        plot.subtitle = element_text(size = BS - 1, colour = "grey30",
                                     margin = margin(0, 0, 2, 0)),
        legend.key.size = unit(2.5, "mm"),
        legend.text = element_text(size = BS - 1),
        strip.background = element_blank(),
        strip.text = element_text(size = BS - 0.5, face = "bold"),
        plot.margin = margin(2, 3, 2, 3))

sav <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h, units = "mm",
         device = cairo_pdf)
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 400)
}
fn <- fread(file.path(FUN, "FINAL_NUMBERS.csv"))
val <- function(item_exact) {
  v <- fn[item == item_exact, value]
  if (length(v) != 1) stop("FINAL_NUMBERS row not found or not unique: ", item_exact)
  v
}

## ------------------------------------------------------ a. order matrix ----
hr("a. order x measure matrix")
os <- fread(file.path(FUN, "fig2_order_summary.csv"))
# Twelve columns leave about 12 mm each once the row labels are taken out, so the
# longest header line must stay near ten characters. The four longest are split
# over three lines rather than two, and the header size is 4.8 pt.
COLS <- c(tn_mb = "Transposases\nper Mb", ig_mb = "Integrases\nper Mb",
          prophage = "Prophages\nper genome", ice_carriage = "Conjugation\nsystem (%)",
          defence_mb = "Defense\ngenes\nper Mb", carr_RM = "RM\n(%)",
          `carr_CRISPR-Cas` = "CRISPR-Cas\n(%)", carr_Abi = "Abi\n(%)",
          carr_Other = "Other\ndefense\n(%)", adf_carriage = "Anti-\ndefense\n(%)",
          adf_RM_carriage = "Anti-RM\n(%)", adf_CRISPR_carriage = "Anti-\nCRISPR\n(%)")
BLOCK <- setNames(c(rep("Mobile elements", 4), rep("Defense and anti-defense", 8)), names(COLS))
if (!all(names(COLS) %in% names(os)))
  stop("fig2_order_summary.csv lacks: ",
       paste(setdiff(names(COLS), names(os)), collapse = ", "),
       ". Run 132_fig2_inputs.R first")
os[, rowlab := fifelse(order_grp == "All", sprintf("All (%s)", format(strains, big.mark = ",")),
                       sprintf("%s (%d)", order_grp, strains))]
lv <- rev(os$rowlab)
long <- melt(os[, c("order_grp", "rowlab", names(COLS)), with = FALSE],
             id.vars = c("order_grp", "rowlab"), variable.name = "var")
long[, var := as.character(var)]
long[, `:=`(col = factor(COLS[var], levels = COLS),
            block = factor(BLOCK[var], levels = unique(BLOCK)),
            rowlab = factor(rowlab, levels = lv))]
long[, lab := fifelse(grepl("carriage|^carr_", var), sprintf("%.0f", value), sprintf("%.1f", value))]
long[, scaled := {
  x <- value[order_grp != "All"]
  (value - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}, by = var]
long[order_grp == "All", scaled := NA_real_]
# 2026-11-25. Actinomycetales \uc5d0\ub9cc \ubd99\uc774\uace0 \uc788\uc5c8\ub294\ub370 Coriobacteriales \ub3c4 \uac19\uc740 \ubb38\uc774\ub2e4.
# \ubd84\uc11d \uc9d1\ud569\uc758 Actinomycetota \ub294 \uc774 \ub458\ubfd0\uc774\uba70 check_conjscan_actino.R \uc774 \ud655\uc778\ud55c\ub2e4.
# \ud45c\uc2dc \ub0b4\uc6a9\ub3c4 \uace0\ucce4\ub2e4. \ubaa8\ud615\uc774 \uc5c6\ub294 \uac83\uc774 \uc544\ub2c8\ub77c T4SS \uac00 \ud558\ub098\ub3c4 \uac80\ucd9c\ub418\uc9c0 \uc54a\uc740 \uac83\uc774\ub2e4.
# Gram \uc591\uc131 \ubaa8\ud615(T4SS_typeFA)\uc740 \uac19\uc740 \uc2e4\ud589\uc5d0\uc11c Bacillota 153 \uc720\uc804\uccb4\uc5d0 \ub9de\uc558\ub2e4.
ACTINO_ORDERS <- c("Actinomycetales", "Coriobacteriales")
long[order_grp %in% ACTINO_ORDERS & var == "ice_carriage", lab := paste0(lab, "\u2020")]
long[, txt_col := fifelse(!is.na(scaled) & scaled > 0.65, "white", "grey15")]
long[, face := fifelse(order_grp == "All", "bold", "plain")]

pa <- ggplot(long, aes(col, rowlab)) +
  geom_tile(aes(fill = scaled), colour = "white", linewidth = 0.7) +
  geom_text(aes(label = lab, colour = txt_col, fontface = face), size = BS / 3.7) +
  scale_fill_gradient(low = "#F1F4F7", high = STEEL, na.value = "white", guide = "none") +
  scale_colour_identity() +
  scale_x_discrete(position = "top") +
  facet_grid(. ~ block, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL, tag = "a",
       caption = paste("\u2020 no type IV secretion system was detected in",
                       "Actinomycetota; see Methods")) +
  th + theme(axis.line = element_blank(), axis.ticks = element_blank(),
             axis.text.x.top = element_text(size = BS - 2.2, lineheight = 0.9),
             strip.placement = "outside",
             plot.caption = element_text(size = BS - 1.5, colour = "grey35", hjust = 0))

## -------------------------------------------------------- b. IS families ----
hr("b. IS families")
isf <- fread(file.path(FUN, "fig2_is_top.csv"))
isf[, fam := factor(family, levels = rev(c(isf[group == "top 18"][order(-genes), family], "Unassigned")))]
isl <- melt(isf[, .(fam, group, carriage, per_carrier)], id.vars = c("fam", "group"),
            variable.name = "metric")
isl[, metric := factor(fifelse(metric == "carriage", "Carriage (%)", "Copies per carrier"),
                       levels = c("Carriage (%)", "Copies per carrier"))]
n_named <- val("IS families, named"); top_share <- val("IS top 18 share of named genes (%)")
unas <- val("IS unassigned share of genes (%)")

pb <- ggplot(isl, aes(value, fam, fill = group)) +
  geom_col(width = 0.72) +
  facet_grid(. ~ metric, scales = "free_x") +
  scale_fill_manual(values = c(`top 18` = STEEL, unassigned = GREY), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08)),
                     breaks = function(l) if (max(l) > 50) c(0, 50, 100) else scales::pretty_breaks(3)(l)) +
  labs(x = NULL, y = NULL, tag = "b",
       subtitle = sprintf("Top 18 of %s named IS families\n(%s%% of named IS genes)\nUnassigned: %s%% of IS genes",
                          n_named, top_share, unas)) +
  th + theme(axis.text.y = element_text(size = BS - 1.5), panel.spacing.x = unit(5, "mm"),
             strip.clip = "off", strip.text = element_text(size = BS - 0.5, face = "bold",
                                                           hjust = 0))

## ------------------------------------------------------ c. island make-up ----
hr("c. defense islands by category")
ic <- fread(file.path(FUN, "fig2_island_categories.csv"))
ic[, cat := factor(cat, levels = ic[order(pct_in_island), cat])]
overall <- as.numeric(val("defense systems in islands (%)"))
isl_n <- val("islands"); isl_carr <- val("island carriage (%)")
pc <- ggplot(ic, aes(pct_in_island, cat)) +
  geom_col(width = 0.65, fill = STEEL) +
  geom_vline(xintercept = overall, linetype = "dashed", colour = "grey35", linewidth = 0.35) +
  geom_text(aes(x = max(ic$pct_in_island) * 1.08,
                label = sprintf("%s / %s", format(in_island, big.mark = ","),
                                format(all, big.mark = ","))),
            hjust = 0, size = BS / 3.6, colour = "grey30") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
  labs(x = "Systems in a defense island (%)", y = NULL, tag = "c",
       subtitle = sprintf("Defense islands: %s (%s%% of strains)\ndashed: all systems, %s%%",
                          isl_n, isl_carr, overall)) +
  th

## ------------------------------------------------ d. variance partition ----
hr("d. variance between and within species")
vs <- fread(file.path(FUN, "fig2_variance_share.csv"))
if (!"block" %in% names(vs)) stop("fig2_variance_share.csv has no block column. Run 132_fig2_inputs.R first")
vs[, label := factor(label, levels = vs[order(share_between), label])]
vs[, block := factor(block, levels = unique(vs$block))]
print(vs[order(-share_between), .(label, share_between = round(share_between, 1))])

# 2026-11-24. The panel now shows the same split inside each order that can be
# fitted, with the pooled value as the last column. Panel a says orders differ
# and this panel used to pool them, so the two did not meet. Scanning a row
# across the columns shows whether that measure's split depends on the order;
# scanning a column shows one order's profile. The split is the same in every
# order for transposases and defense islands and is not for the anti-defense
# measures, which the pooled bar alone concealed.
#
# Only the between-species share is drawn. The two shares sum to a hundred, so
# the stacked version encoded one number twice and the pale half filled every
# row. A gridline every 25 carries the reference instead.
#
# **Nothing marks a cell as estimated at zero.** Only the orders that can be
# fitted are drawn, so a bar of zero length can only mean an estimate of zero.
# The table keeps every order and distinguishes the two in its status column.
vo <- fread(file.path(FUN, "variance_by_order.csv"))
okv <- vo[grepl("^estimated|^boundary", status)]
if (!nrow(okv)) stop("variance_by_order.csv has no fitted order. Run 132_fig2_inputs.R first")
ORD <- okv[, .(strains = max(strains)), by = order][order(-strains), order]
say("orders drawn: %s", paste(ORD, collapse = ", "))
five <- rbind(okv[, .(label = measure, order = as.character(order), share_between)],
              vs[, .(label = as.character(label), order = "All", share_between)])
if (!all(five$label %in% levels(vs$label)))
  stop("a measure name in variance_by_order.csv is not in fig2_variance_share.csv: ",
       paste(setdiff(five$label, levels(vs$label)), collapse = ", "))
five[, label := factor(label, levels = levels(vs$label))]
five[, order := factor(order, levels = c(ORD, "All"))]
# the pooled column keeps the printed value the old panel had; printing all
# sixty-five would crowd the panels
lab_all <- five[order == "All"]
lab_all[, `:=`(lab_h = fifelse(share_between > 22, 1.2, -0.2),
               lab_c = fifelse(share_between > 22, "white", "grey25"))]

pd <- ggplot(five, aes(share_between, label, fill = order == "All")) +
  geom_col(width = 0.68) +
  geom_text(data = lab_all, aes(x = share_between, y = label,
                                label = sprintf("%.0f", share_between),
                                hjust = lab_h, colour = lab_c),
            inherit.aes = FALSE, size = BS / 3.5) +
  scale_colour_identity() +
  facet_grid(. ~ order) +
  scale_fill_manual(values = c(`TRUE` = NAVY, `FALSE` = STEEL), guide = "none") +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), labels = c("0", "", "50", "", "100"),
                     limits = c(0, 100), expand = expansion(mult = c(0, 0.01))) +
  labs(x = "Variance between species (%)", y = NULL, tag = "b") +
  th + theme(panel.spacing.x = unit(3.5, "mm"),
             panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.25),
             axis.text.y = element_text(size = BS - 1.5))

## ------------------------------------------------------------- assemble ----
hr("assembling")
sav(pa, "Fig2a_orders", 180, 78)
sav(pd, "Fig2b_variance", 180, 78)
# kept for the supplementary figures; not part of Fig 2 since 2026-10-26
sav(pb, "Fig2_retired_is_families", 75, 70)
sav(pc, "Fig2_retired_islands", 55, 45)

fig <- wrap_plots(free(pa), free(pd), ncol = 1, heights = c(1.0, 0.95))
# panel objects for the Source Data file (140_source_data.R). The variance panel
# is now Fig 2b, so it is saved under that name; the retired panels keep their
# own files and are not written as Fig2 panels.
dir.create(file.path(FIG, "panels"), showWarnings = FALSE)
saveRDS(pa, file.path(FIG, "panels", "Fig2a.rds"))
saveRDS(pd, file.path(FIG, "panels", "Fig2b.rds"))
for (f in c("Fig2c.rds", "Fig2d.rds")) {
  old <- file.path(FIG, "panels", f)
  if (file.exists(old)) {
    file.remove(old)
    say("removed stale panel file %s", f)
  }
}

sav(fig, "Fig2_landscape", 180, 158)
say("Fig2_landscape.pdf/png  180 x 158 mm, two panels")
say("retired panels saved as Fig2_retired_is_families and Fig2_retired_islands")
