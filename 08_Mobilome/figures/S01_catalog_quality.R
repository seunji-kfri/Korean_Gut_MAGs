#!/usr/bin/env Rscript
# S01_catalog_quality.R   (v2, 2026-10-13)
#
# Supplementary Figure S1: how good the 9,999 strain-level genomes are.
#
# v2 is two panels. v1 also carried a scatter of assembly size against contig
# N50 and a comparison of the analysis set with the rest. Both were about the
# selection rather than about the resource, which left the selection split
# across two supplementary figures with no clear boundary between them. The
# comparison has moved to Fig S2, which is now the figure about the threshold.
# The scatter was dropped: a large part of the correlation it showed is
# arithmetic rather than biological, since contig N50 is a length and cannot
# exceed the assembly it is measured on, so small genomes have a low ceiling by
# construction. The Spearman value is still printed below for the text.
#
# What is left answers one question, the first a reviewer asks of any MAG
# collection: is this catalog good enough to work with. The contiguity threshold
# appears in panel b as a line, and what it costs is Fig S2.
#
# The assembly-strategy comparison is not here either. assembly_table_204.csv
# holds 24 metrics summarised across three strategies with no per-genome values,
# so it is Supplementary Table S2 rather than a figure.
#
# Every number is read from tableS_catalog_9999.csv. Two counts are checked
# against the values the manuscript states, and the run stops if either differs,
# because a silent change there would propagate into Fig 1 and the Methods.
#
# usage: Rscript S01_catalog_quality.R
#   environment: R44_env
#   output: figures_204/FigS1_catalog_quality.pdf and .png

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

f <- file.path(FUN, "tableS_catalog_9999.csv")
stopifnot(file.exists(f))
g <- fread(f)

need <- c("completeness", "contamination", "quality_tier", "genome_size_bp",
          "N50", "n_contigs", "rRNA_16S", "rRNA_23S", "phylum")
miss <- setdiff(need, names(g))
if (length(miss)) stop("columns missing from tableS_catalog_9999.csv: ",
                       paste(miss, collapse = ", "))

## ------------------------------------------------------------- checks ----
# These are the two counts the manuscript and Fig 1 state. If either has moved
# the catalog was rebuilt and everything downstream is stale.
N_TOTAL <- 9999
N_N50   <- 2549
if (nrow(g) != N_TOTAL)
  stop(sprintf("expected %d strain-level genomes, found %d", N_TOTAL, nrow(g)))
n_sel <- g[N50 >= 5e5, .N]
if (n_sel != N_N50)
  stop(sprintf("expected %d genomes at N50 >= 500 kb, found %d", N_N50, n_sel))
cat(sprintf("genomes %d, at N50 >= 500 kb %d\n", nrow(g), n_sel))

g[, mb := genome_size_bp / 1e6]
g[, n50_kb := N50 / 1e3]

# Tier labels are whatever CheckM2 and the catalog script produced, so they are
# read from the data and ordered by median completeness rather than assumed.
tier_order <- g[, .(m = median(completeness)), by = quality_tier][order(-m), quality_tier]
g[, quality_tier := factor(quality_tier, levels = tier_order)]
cat("quality tiers, best first: ", paste(tier_order, collapse = ", "), "\n", sep = "")
print(g[, .N, by = quality_tier])

PAL <- c("#1f6f8b", "#e0a458", "#9c6b9c", "#6b8f71", "#b4656f")[
  seq_along(tier_order)]
names(PAL) <- tier_order

TH <- theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(),
        legend.key.size = unit(3, "mm"),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 10),
        strip.background = element_blank())

## ------------------------------------------------- a. completeness ----
pa <- ggplot(g, aes(completeness, contamination, colour = quality_tier)) +
  geom_point(size = 0.35, alpha = 0.35) +
  scale_colour_manual(values = PAL, name = "Quality tier") +
  scale_y_continuous(trans = "sqrt", breaks = c(0, 1, 2, 5, 10)) +
  labs(x = "Completeness (%)", y = "Contamination (%)") +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1))) +
  TH + theme(legend.position = "bottom", legend.margin = margin(t = -4))

## ------------------------------------------------------- b. N50 ----
# The 500 kb line is the contiguity threshold of the analysis set. The count
# above it is read from the data, not written in.
pb <- ggplot(g, aes(n50_kb)) +
  geom_histogram(bins = 60, fill = "grey75", colour = NA) +
  geom_vline(xintercept = 500, linetype = "22", linewidth = 0.3) +
  # Top left, where the histogram is empty. Beside the line the label ran off
  # the panel and was clipped. The x coordinate is a real value: this axis is
  # log10, so x = -Inf becomes log10(-Inf) and the label is dropped in silence.
  annotate("text", x = min(g$n50_kb), y = Inf, hjust = 0, vjust = 1.3,
           size = 2.3, lineheight = 0.95,
           # ASCII only. The png device on this machine has no glyph for the
           # greater-than-or-equal sign and silently draws an ellipsis.
           label = sprintf("N50 500 kb or more:\n%s of %s genomes",
                           comma(n_sel), comma(nrow(g)))) +
  scale_x_log10(labels = comma) +
  labs(x = "Contig N50 (kb, log scale)", y = "Genomes") +
  TH

## ---------------------------------------------------------- assemble ----
fig <- (pa | pb) +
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
ID <- intersect(c("genome_id", "genome", "bin_id"), names(g))[1]
pan(g[, c(ID, "completeness", "contamination", "quality_tier"), with = FALSE], "FigS1a")
pan(g[, c(ID, "n50_kb"), with = FALSE], "FigS1b")

ggsave(file.path(FIG, "FigS1_catalog_quality.pdf"), fig,
       width = 180, height = 85, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "FigS1_catalog_quality.png"), fig,
       width = 180, height = 85, units = "mm", dpi = 400)

cat(sprintf("\nwritten:\n  %s\n  %s\n",
            file.path(FIG, "FigS1_catalog_quality.pdf"),
            file.path(FIG, "FigS1_catalog_quality.png")))

## ------------------------------------------------- values for the legend ----
# rRNA recovery is reported for the supplementary table rather than plotted.
# This paper does not use ribosomal genes, so a panel on them would answer a
# question nobody asked of it.
rr <- data.table(
  gene = c("16S", "23S", "16S and 23S"),
  pct = c(100 * g[rRNA_16S > 0, .N] / nrow(g),
          100 * g[rRNA_23S > 0, .N] / nrow(g),
          100 * g[rRNA_16S > 0 & rRNA_23S > 0, .N] / nrow(g)))

sp <- g[, cor(mb, N50, method = "spearman")]

cat("\nvalues to carry into the legend and FINAL_NUMBERS\n")
cat(sprintf("  median completeness %.1f%%, median contamination %.1f%%\n",
            median(g$completeness), median(g$contamination)))
cat(sprintf("  median N50 %s kb, median size %.2f Mb, median contigs %d\n",
            comma(round(median(g$n50_kb))), median(g$mb),
            as.integer(median(g$n_contigs))))
cat(sprintf("  16S present %.1f%%, 23S present %.1f%%, both %.1f%%\n",
            rr$pct[1], rr$pct[2], rr$pct[3]))
cat(sprintf("  assembly size against N50, Spearman %+.3f\n", sp))
cat("    for the text only, and part of it is a ceiling effect: N50 is a length\n")
cat("    and cannot exceed the assembly it is measured on\n")

cat("\ncheck the italics and the panel tags in the PDF, not the PNG;\n")
cat("the png device on this machine lacks the italic font (PATHS.md)\n")
