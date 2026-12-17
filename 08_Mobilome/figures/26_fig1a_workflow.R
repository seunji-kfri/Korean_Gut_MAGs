#!/usr/bin/env Rscript
# 26_fig1a_workflow.R   (v4, 2026-09-28)
#
# Fig 1a workflow.
#
# v4 changes
#   - every number is read from FINAL_NUMBERS.csv; the run stops if a row is
#     missing. v3 had 16,535 / 15,757 / 9,999 / 1,383 / 141 typed in
#   - the analysis set (N50 >= 500 kb, >= 5 strains per species; 1,909 strains,
#     138 species) is now a box: every result in the paper rests on it
#   - annotation branches leave the analysis set, not the quality filter. Bakta,
#     geNomad and CONJScan were run on the 1,909 strains only
#   - tools updated: prokka -> Bakta; CCTyper -> AntiDefenseFinder; geNomad and
#     CONJScan added. "Defence" -> "Defense" to match the other figures
#   - taxonomy moved into the dereplication box
#   - "(150 Healthy / 54 MASLD)" removed from the first box; this paper has no
#     group comparison and the cohort is described in Methods
#
# The figure is saved as RDS for the master script. Coordinates are columns, not
# local variables inside aes(), so the RDS renders elsewhere.
#
# usage: conda activate R44_env ; Rscript 26_fig1a_workflow.R

suppressPackageStartupMessages({library(data.table); library(ggplot2)})
BASE <- path.expand("~/Analysis/CRISPRome")
FIG  <- file.path(BASE, "figures_204"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
FUN  <- file.path(BASE, "analysis/rework/function_204")
BS <- 7

## ------------------------------------------------ numbers from FINAL_NUMBERS ----
fn <- fread(file.path(FUN, "FINAL_NUMBERS.csv"))
num <- function(item_exact) {
  v <- fn[item == item_exact, value]
  if (length(v) != 1) stop("FINAL_NUMBERS row not found or not unique: ", item_exact)
  as.numeric(gsub(",", "", v))
}
f <- function(x) format(x, big.mark = ",", trim = TRUE)
N <- list(
  subjects = num("subjects"),
  bins     = num("bins from hybrid binning"),
  mags     = num("MAGs passing quality filter"),
  strains  = num("strain-level genomes"),
  species  = num("species"),
  novel    = num("novel species (GTDB-Tk species unassigned)"),
  a_str    = num("analysis set: strains"),
  a_sp     = num("analysis set: species"))
cat("numbers:", paste(names(N), unlist(N), sep = "=", collapse = ", "), "\n")

## ------------------------------------------------------------- geometry ----
W    <- 0.62           # main column half-width
PAD  <- 0.12           # box half-height added on top of the text block
LINE <- 0.125          # box half-height per line of text
GAPV <- 0.26           # vertical gap between main boxes
BW   <- 0.195          # branch box half-width
BX   <- 0.425          # branch box centre offset
TXT_MAIN   <- BS / 3.7
TXT_BRANCH <- BS / 4.3

COL <- c(input = "#E8EEF2", assembly = "#CBDCE6", derep = "#9FBFD0",
         subset = "#F3DCCB", annot = "#DCE8DC")

main <- data.table(
  lab = c(sprintf("%s stool metagenomes", f(N$subjects)),
          "Illumina short read  +  Nanopore long read",
          sprintf("Hybrid assembly (OPERA-MS)\nBinning (MetaWRAP): %s bins", f(N$bins)),
          sprintf("Quality filter (CheckM2): %s MAGs", f(N$mags)),
          sprintf("Dereplication (dRep, skani), taxonomy (GTDB-Tk r226)\n99%% ANI: %s strains\n95%% ANI: %s species, %s novel",
                  f(N$strains), f(N$species), f(N$novel)),
          sprintf("Analysis set: N50 \u2265 500 kb, \u2265 5 strains per species\n%s strains, %s species",
                  f(N$a_str), f(N$a_sp))),
  type = c("input", "input", "assembly", "assembly", "derep", "subset"))
main[, nline := lengths(regmatches(lab, gregexpr("\n", lab, fixed = TRUE))) + 1L]
main[, hh := PAD + LINE * nline]
ys <- numeric(nrow(main))
for (i in seq_len(nrow(main))) {
  ys[i] <- if (i == 1L) -main$hh[i] else ys[i - 1L] - main$hh[i - 1L] - GAPV - main$hh[i]
}
main[, y := ys]
main[, `:=`(xmin = -W, xmax = W, ymin = y - hh, ymax = y + hh, tx = 0, ty = y)]

## ------------------------------------------------------ branch row ----
BOT   <- min(main$ymin)
BH    <- PAD + LINE * 3
JOINY <- BOT - GAPV * 0.55
BY    <- JOINY - GAPV * 0.6 - BH
branch <- data.table(
  x   = c(-BX, 0, BX),
  lab = c("Gene annotation\nBakta\n(IS, integrase)",
          "Mobile elements\ngeNomad (prophage)\nCONJScan (conjugation)",
          "Defense\nDefenseFinder\nAntiDefenseFinder"),
  type = "annot")
branch[, `:=`(xmin = x - BW, xmax = x + BW, ymin = BY - BH, ymax = BY + BH, tx = x, ty = BY)]

seg_main <- data.table(x = 0, xend = 0, y = main$ymin[-nrow(main)], yend = main$ymax[-1])
seg_line <- rbind(
  data.table(x = 0, xend = 0, y = BOT, yend = JOINY),
  data.table(x = min(branch$x), xend = max(branch$x), y = JOINY, yend = JOINY))
seg_down <- data.table(x = branch$x, xend = branch$x, y = JOINY, yend = BY + BH)

ARR <- arrow(length = unit(1.0, "mm"), type = "closed")
p <- ggplot() +
  geom_segment(data = seg_main, aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = 0.25, colour = "grey45", arrow = ARR) +
  geom_segment(data = seg_line, aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = 0.25, colour = "grey45") +
  geom_segment(data = seg_down, aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = 0.25, colour = "grey45", arrow = ARR) +
  geom_rect(data = main, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = type),
            colour = "grey55", linewidth = 0.25) +
  geom_rect(data = branch, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = type),
            colour = "grey55", linewidth = 0.25) +
  geom_text(data = main, aes(x = tx, y = ty, label = lab), size = TXT_MAIN, lineheight = 0.92) +
  geom_text(data = branch, aes(x = tx, y = ty, label = lab), size = TXT_BRANCH, lineheight = 0.92) +
  scale_fill_manual(values = COL) +
  scale_x_continuous(limits = c(-W - 0.03, W + 0.03), expand = expansion(mult = 0.01)) +
  scale_y_continuous(expand = expansion(mult = 0.02)) +
  labs(tag = "a") +
  theme_void(base_size = BS) +
  theme(legend.position = "none",
        plot.tag = element_text(size = BS + 3, face = "bold"),
        plot.tag.location = "margin", plot.tag.position = "topleft",
        plot.margin = margin(1, 1, 1, 1))

saveRDS(p, file.path(FIG, "fig1a.rds"))
ggsave(file.path(FIG, "Fig1a_workflow.pdf"), p, width = 85, height = 80, units = "mm",
       device = cairo_pdf)
ggsave(file.path(FIG, "Fig1a_workflow.png"), p, width = 85, height = 80, units = "mm", dpi = 300)
cat("saved: Fig1a_workflow (.pdf/.png) and fig1a.rds, 85 x 80 mm\n")
cat("note: the master script must be rerun for the composite to change\n")
