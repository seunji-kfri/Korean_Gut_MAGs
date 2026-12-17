#!/usr/bin/env Rscript
# 28_fig1_master_v2.R   (2026-09-28)
#
# Fig 1 of the mobilome paper, assembled from panel RDS files.
#
#   a  workflow                         26_fig1a_workflow.R    -> fig1a.rds
#   b  N50 of all strains, 500 kb line  27_fig1bcd_species.R   -> fig1b.rds
#   c  analysis-set selection           27_fig1bcd_species.R   -> fig1c.rds
#   d  within-species variation         27_fig1bcd_species.R   -> fig1d.rds
#
#   +----------+----------+
#   |          |    b     |
#   |    a     +----------+
#   |          |    c     |
#   +----------+----------+
#   |          d          |
#   +---------------------+
#
# 25_fig1_master.R (the catalog version: assembly strategies, rarefaction,
# quality and novelty, tree, UHGG/HRGM2, rRNA) is kept for the supplementary
# catalog figure. Its N50 and contig panels use the older CheckM1 dRep runs and
# must be recomputed from the CheckM2 catalog before use.
#
# Panel scripts must be run first. All numbers come from FINAL_NUMBERS.csv
# through those scripts.
#
# usage: conda activate R44_env ; Rscript 28_fig1_master_v2.R

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
BASE <- path.expand("~/Analysis/CRISPRome")
FIG  <- file.path(BASE, "figures_204")

rd <- function(x) {
  f <- file.path(FIG, x)
  if (!file.exists(f)) stop("missing panel: ", f, "; run the panel script first")
  readRDS(f)
}
pa <- rd("fig1a.rds"); pb <- rd("fig1b.rds"); pc <- rd("fig1c.rds"); pd <- rd("fig1d.rds")

# top block (a, b over c) and bottom row (d) are laid out independently. Without
# free(), patchwork aligns a's panel with d's and pushes a right by the width of
# d's species names. b and c stay aligned with each other.
right <- wrap_plots(pb, pc, ncol = 1)
top   <- wrap_plots(pa, right, nrow = 1, widths = c(1, 1.05))
fig   <- wrap_plots(free(top), free(pd), ncol = 1, heights = c(1, 1.05))

ggsave(file.path(FIG, "Fig1_mobilome.pdf"), fig, width = 180, height = 175, units = "mm",
       device = cairo_pdf)
ggsave(file.path(FIG, "Fig1_mobilome.png"), fig, width = 180, height = 175, units = "mm", dpi = 400)
cat("saved: Fig1_mobilome.pdf/png  180 x 175 mm\n")
