#!/usr/bin/env Rscript
# S03_is_families.R
#
# Supplementary Figure S3: all insertion sequence families.
#
# 2026-11-02. Fig 2b showed the 18 named families with the most genes and the
# genes without a family assignment. That panel left the main figure, because
# this figure already covers everything it drew: the same two measures, carriage
# and copies per carrier, over every family rather than eighteen. The only number
# the main figure carried on its own, the unassigned share of insertion sequence
# genes, moves to the Results text and cites this figure.
#
# The top eighteen are still marked, so that a reader can see where the common
# families sit and judge whether a cut at eighteen would have mattered.
#
# Three aligned panels share one vertical axis: how many genes a family has, how
# many strains carry it, and how many copies a carrier has. Those are different
# questions and a family can be high on one and low on another. A family in few
# genomes with many copies in each behaves differently from one present
# everywhere at one copy, and only reading the three together separates them.
#
# Insertion sequences are counted by gene name, not delimited as elements. The
# families come from the Bakta product names, so this figure describes what the
# annotation calls them.
#
# Three counts are checked against the values the manuscript states and the run
# stops if any differs: 65 named families, unassigned genes at 33.7% of all IS
# genes, and the top 18 named families at 86.7% of named IS genes.
#
# usage: Rscript S03_is_families.R
#   environment: R44_env
#   output: figures_204/FigS3_is_families.pdf and .png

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

N_TOP <- 18   # the eighteen marked here; Fig 2b drew these before it was retired

f <- file.path(FUN, "bakta_is_families_full.csv")
stopifnot(file.exists(f))
d <- fread(f)

# bakta_is_families.csv holds the same rows under different column names
# (genomes, pct_genome). This script uses the _full file; if that ever changes,
# fail here rather than silently plot the wrong column.
need <- c("family", "genes", "strains", "pct_gene", "carriage", "per_carrier")
miss <- setdiff(need, names(d))
if (length(miss)) {
  cat("columns present in bakta_is_families_full.csv:\n"); print(names(d))
  stop("columns missing: ", paste(miss, collapse = ", "))
}

## ------------------------------------------------------------- checks ----
UNASSIGNED <- "UNASSIGNED"
stopifnot(UNASSIGNED %in% d$family)

named <- d[family != UNASSIGNED]
una   <- d[family == UNASSIGNED]

N_FAM      <- 65
PCT_UNA    <- 33.7
PCT_TOP18  <- 86.7

if (nrow(named) != N_FAM)
  stop(sprintf("expected %d named families, found %d", N_FAM, nrow(named)))
if (round(una$pct_gene, 1) != PCT_UNA)
  stop(sprintf("unassigned genes are %.1f%% of IS genes, expected %.1f%%",
               una$pct_gene, PCT_UNA))

setorder(named, -genes)
top <- named[seq_len(N_TOP), family]
share_top <- 100 * sum(named[family %in% top, genes]) / sum(named$genes)
if (round(share_top, 1) != PCT_TOP18)
  stop(sprintf("top %d named families hold %.1f%% of named IS genes, expected %.1f%%",
               N_TOP, share_top, PCT_TOP18))

cat(sprintf("checks passed: %d named families, unassigned %.1f%% of IS genes, top %d %.1f%% of named\n",
            nrow(named), una$pct_gene, N_TOP, share_top))

## ------------------------------------------------------------- shape ----
# Unassigned is kept, at the bottom and in grey. It is not a family and must not
# be read as one, but leaving it out would hide a third of the genes.
d2 <- rbind(named, una)
d2[, in_fig2 := family %in% top]
TOP_LAB <- sprintf("Top %d by gene count", N_TOP)
d2[, grp := ifelse(family == UNASSIGNED, "No family assignment",
                   ifelse(in_fig2, TOP_LAB, "Remaining families"))]
lev_grp <- c(TOP_LAB, "Remaining families", "No family assignment")
d2[, grp := factor(grp, levels = lev_grp)]

# Ordered by gene count, unassigned pushed to the bottom whatever its count.
setorder(d2, -genes)
ord <- c(d2[family != UNASSIGNED, family], UNASSIGNED)
d2[, family := factor(family, levels = rev(ord))]

GPAL <- c("#1f6f8b", "#9aa5ad", "#c9c9c9")
names(GPAL) <- lev_grp

TH <- theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(linewidth = 0.15),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 10),
        axis.text.y = element_text(size = 5.2),
        plot.title = element_text(size = 7.5, face = "plain"))

# Only the leftmost panel carries the family names; the other two would repeat
# them and take a third of the width each.
NOY <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

bar <- function(col, title) {
  ggplot(d2, aes(.data[[col]], family, fill = grp)) +
    geom_col(width = 0.72) +
    scale_fill_manual(values = GPAL, name = NULL) +
    scale_x_continuous(expand = expansion(c(0, 0.04))) +
    labs(x = NULL, y = NULL, title = title) +
    TH
}

## ---------------------------------------------------------- a, b, c ----
# Gene counts span four orders of magnitude, so that axis is log10, and the panel
# uses points rather than bars. A bar on a log axis is drawn from the lower edge
# of the panel, so the nine families represented by a single gene had a bar of
# zero length and appeared as a name with no value at all.
#
# The point layer draws no legend of its own. Its key is a dot and the bar panels
# draw a rectangle, so patchwork saw two different guides and collected both,
# putting two copies of the same legend along the bottom. The three panels share
# one fill scale, so the bars alone can carry it.
pa <- ggplot(d2, aes(genes, family, fill = grp)) +
  geom_point(shape = 21, size = 1.3, stroke = 0, show.legend = FALSE) +
  scale_fill_manual(values = GPAL, name = NULL) +
  scale_x_log10(labels = comma) +
  labs(x = NULL, y = NULL, title = "Genes (log scale)") +
  TH

pb <- bar("carriage", "Strains carrying the family (%)") + NOY
pc <- bar("per_carrier", "Copies per carrying strain") + NOY

## ---------------------------------------------------------- assemble ----
fig <- (pa | pb | pc) +
  plot_layout(widths = c(1, 1, 1), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag.location = "margin", legend.position = "bottom")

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
pan(d2[, .(family, grp, genes)], "FigS3a")
pan(d2[, .(family, grp, carriage)], "FigS3b")
pan(d2[, .(family, grp, per_carrier)], "FigS3c")

ggsave(file.path(FIG, "FigS3_is_families.pdf"), fig,
       width = 180, height = 200, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "FigS3_is_families.png"), fig,
       width = 180, height = 200, units = "mm", dpi = 400)

cat(sprintf("\nwritten:\n  %s\n  %s\n",
            file.path(FIG, "FigS3_is_families.pdf"),
            file.path(FIG, "FigS3_is_families.png")))

## ------------------------------------------------- values for the legend ----
cat("\nvalues to carry into the legend and FINAL_NUMBERS\n")
cat(sprintf("  named families %d, unassigned %s genes (%.1f%% of IS genes)\n",
            nrow(named), comma(una$genes), una$pct_gene))
cat(sprintf("  top %d named families hold %.1f%% of named IS genes\n",
            N_TOP, share_top))
cat(sprintf("  families in fewer than 1%% of strains: %d of %d\n",
            named[carriage < 1, .N], nrow(named)))
cat(sprintf("  families in more than half of strains: %d of %d\n",
            named[carriage > 50, .N], nrow(named)))

cat("\nhighest carriage\n")
print(head(named[order(-carriage), .(family, genes, carriage = round(carriage, 1),
                                     per_carrier = round(per_carrier, 2))], 5))
cat("\nmost copies per carrier\n")
print(head(named[order(-per_carrier), .(family, genes, carriage = round(carriage, 1),
                                        per_carrier = round(per_carrier, 2))], 5))
cat("\nrarest families\n")
print(head(named[order(genes), .(family, genes, strains,
                                 carriage = round(carriage, 2))], 5))
cat(sprintf("  families represented by a single gene in a single strain: %d\n",
            named[genes == 1 & strains == 1, .N]))

# The annotation names a few transposon families alongside the insertion
# sequences. Three of them are conjugative and so move between cells rather than
# within a genome, which is the distinction the internal element measure rests
# on. They are kept in the count and the size of the inclusion is reported here
# so that the Methods footnote carries a number.
CONJ_TN <- c("TN916", "TN1545", "TN1549")
tn <- named[grepl("^TN", family)]
cj <- named[family %in% CONJ_TN]
cat(sprintf("\ntransposon families among the named families: %d families, %s genes (%.1f%% of named)\n",
            nrow(tn), comma(sum(tn$genes)), 100 * sum(tn$genes) / sum(named$genes)))
cat(sprintf("  of which conjugative (%s): %s genes (%.1f%% of named, %.1f%% of all IS genes)\n",
            paste(CONJ_TN, collapse = ", "), comma(sum(cj$genes)),
            100 * sum(cj$genes) / sum(named$genes),
            100 * sum(cj$genes) / sum(d2$genes)))
print(cj[, .(family, genes, strains, carriage = round(carriage, 1),
             per_carrier = round(per_carrier, 2))])

cat("\ncheck the panel tags and the family names in the PDF, not the PNG (PATHS.md)\n")
