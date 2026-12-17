#!/usr/bin/env Rscript
# 27_fig1bcd_species.R   (v2, 2026-09-28)
#
# Fig 1b, 1c and 1d, saved as RDS for the master script.
#
# b  N50 of all 9,999 strain-level genomes by quality tier, with the 500 kb line.
#    Replaces the assembly-strategy comparison, whose N50 and contig panels were
#    computed from the older CheckM1 dRep runs; that comparison moves to the
#    supplementary catalog figure.
# c  How the analysis set is chosen. One point per species: all strains on x,
#    strains with N50 >= 500 kb on y. Species with >= 5 such strains (above the
#    dashed line) form the analysis set. The rule is recounted here and must give
#    138 species and 1,909 strains; the labels are read from FINAL_NUMBERS.csv.
# d  Within-species variation. Every analysis-set species with >= 20 strains
#    (chosen by rule, not by eye), one row each; one point per strain for
#    prophages, ICEs, anti-defense systems and defense genes per Mb.
#
# inputs (analysis/rework/function_204/)
#   tableS_catalog_9999.csv, phase5_analysis_table_bakta.csv, FINAL_NUMBERS.csv
#
# output: figures_204/fig1b.rds, fig1c.rds, fig1d.rds and standalone pdf/png
# usage:  conda activate R44_env ; Rscript 27_fig1bcd_species.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

BASE <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(BASE, "analysis/rework/function_204")
FIG  <- file.path(BASE, "figures_204")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

BS    <- 7
NAVY  <- "#1F3A5F"
WARM  <- "#C4703D"
GREY  <- "#9AA5AD"
th <- theme_classic(base_size = BS) +
  theme(text = element_text(colour = "grey15"),
        axis.text = element_text(size = BS - 1, colour = "grey25"),
        plot.tag = element_text(size = BS + 3, face = "bold"),
        plot.tag.location = "margin", plot.tag.position = "topleft",
        plot.subtitle = element_text(size = BS - 1, colour = "grey30",
                                     margin = margin(0, 0, 2, 0)),
        legend.key.size = unit(2.5, "mm"),
        legend.text = element_text(size = BS - 1),
        plot.margin = margin(2, 3, 2, 3))

fn <- fread(file.path(FUN, "FINAL_NUMBERS.csv"))
num <- function(item_exact) {
  v <- fn[item == item_exact, value]
  if (length(v) != 1) stop("FINAL_NUMBERS row not found or not unique: ", item_exact)
  as.numeric(gsub(",", "", v))
}
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)

## ------------------------------------------------------ b. contiguity ----
hr("b. N50 of all strain-level genomes")
cat9b <- fread(file.path(FUN, "tableS_catalog_9999.csv"))
N_500 <- num("strains with N50 >= 500 kb"); N_ALL <- num("strain-level genomes")
if (cat9b[N50 >= 5e5, .N] != N_500) stop("N50 >= 500 kb count differs from FINAL_NUMBERS")
QLAB <- c("High-quality" = "High quality", "Medium-quality" = "Medium quality")
cat9b[, q := factor(QLAB[quality_tier], levels = QLAB)]
if (anyNA(cat9b$q)) stop("unexpected quality_tier values: ",
                         paste(unique(cat9b[is.na(q), quality_tier]), collapse = ", "))
print(cat9b[, .N, by = q])
pb <- ggplot(cat9b, aes(N50 / 1e3, fill = q)) +
  geom_histogram(bins = 45, colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = 500, linetype = "dashed", colour = "grey30", linewidth = 0.35) +
  annotate("text", x = 580, y = Inf, hjust = 0, vjust = 1.3,
           label = sprintf("N50 \u2265 500 kb\n%s strains (%.0f%%)",
                           fmt(N_500), 100 * N_500 / N_ALL),
           size = BS / 3.2, colour = "grey20", lineheight = 0.9) +
  scale_x_log10(breaks = c(10, 30, 100, 300, 1000, 3000),
                labels = c("10", "30", "100", "300", "1,000", "3,000")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.28))) +
  scale_fill_manual(values = setNames(c(NAVY, "#A9C4D6"), QLAB), name = NULL) +
  coord_cartesian(clip = "off") +
  labs(x = "Contig N50 (kb)", y = "Strain-level genomes", tag = "b") +
  th + theme(legend.position = "inside", legend.position.inside = c(0.01, 0.99),
             legend.justification = c(0, 1), legend.background = element_blank())

## ------------------------------------------------------ c. selection ----
hr("c. analysis-set selection")
cat9 <- fread(file.path(FUN, "tableS_catalog_9999.csv"))
say("strain-level genomes %d", nrow(cat9))
sp <- cat9[, .(total = .N, contig = sum(N50 >= 5e5)), by = species_cluster]
sp[, sel := contig >= 5]
n_sp <- sp[sel == TRUE, .N]; n_st <- sp[sel == TRUE, sum(contig)]
say("species %d; selected %d species, %d strains", nrow(sp), n_sp, n_st)
A_SP <- num("analysis set: species"); A_ST <- num("analysis set: strains")
if (n_sp != A_SP || n_st != A_ST)
  stop(sprintf("selection rule gives %d / %d, FINAL_NUMBERS has %d / %d", n_sp, n_st, A_SP, A_ST))

SEL <- c(`TRUE` = "Analysis set", `FALSE` = "Not included")
sp[, grp := factor(SEL[as.character(sel)], levels = SEL)]
pc <- ggplot(sp, aes(total, contig, colour = grp)) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_point(position = position_jitter(width = 0.03, height = 0.03, seed = 1),
             size = 0.7, alpha = 0.55) +
  scale_x_log10() +
  scale_y_continuous(trans = scales::pseudo_log_trans(base = 10),
                     breaks = c(0, 1, 5, 10, 50, 100)) +
  scale_colour_manual(values = setNames(c(WARM, GREY), SEL), name = NULL) +
  annotate("text", x = 1, y = 25, hjust = 0,
           label = sprintf("Analysis set:\n%s species, %s strains", fmt(A_SP), fmt(A_ST)),
           size = BS / 3.2, colour = WARM, lineheight = 0.9) +
  labs(x = "Strains per species (all)", y = "Strains with\nN50 \u2265 500 kb",
       tag = "c") +
  th + theme(legend.position = "inside", legend.position.inside = c(0.01, 0.99),
             legend.justification = c(0, 1), legend.background = element_blank())

## ------------------------------------------- d. within-species variation ----
hr("d. within-species variation, species with >= 20 strains")
d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
if (nrow(d) != A_ST) stop("analysis table rows differ from FINAL_NUMBERS")
big <- d[, .N, by = .(species_cluster, species)][N >= 20][order(N)]
say("species with >= 20 strains: %d (strains %d)", nrow(big), sum(big$N))
print(big[order(-N)])

VAR <- c(n_provirus = "Prophages\nper genome", ice_sys = "Conjugation systems\nper genome",
         adf_sys = "Anti-defense systems\nper genome", defence = "Defense genes\nper Mb")
for (v in names(VAR)) set(d, j = v, value = as.numeric(d[[v]]))
dl <- melt(d[species_cluster %in% big$species_cluster,
             c("genome_id", "species_cluster", names(VAR)), with = FALSE],
           id.vars = c("genome_id", "species_cluster"), variable.name = "var")
dl[, var := factor(VAR[as.character(var)], levels = VAR)]
dl <- merge(dl, big[, .(species_cluster, species, N)], by = "species_cluster")
dl[, sp_lab := factor(species, levels = unique(big$species))]
med <- dl[, .(m = median(value)), by = .(sp_lab, var)]

pd <- ggplot(dl, aes(value, sp_lab)) +
  geom_point(position = position_jitter(width = 0, height = 0.22, seed = 1),
             size = 0.4, alpha = 0.45, colour = NAVY) +
  geom_point(data = med, aes(m, sp_lab), shape = 124, size = 2.2, colour = WARM) +
  facet_grid(. ~ var, scales = "free_x") +
  labs(x = NULL, y = NULL, tag = "d",
       subtitle = "Each point is one strain; orange mark, species median") +
  th + theme(axis.text.y = element_text(face = "italic", size = BS - 1.5),
             strip.background = element_blank(),
             strip.text = element_text(size = BS - 1, lineheight = 0.9),
             panel.spacing.x = unit(2, "mm"))

## ---------------------------------------------------------------- save ----
hr("saving")
saveRDS(pb, file.path(FIG, "fig1b.rds"))
ggsave(file.path(FIG, "Fig1b_contiguity.pdf"), pb, width = 90, height = 60, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "Fig1b_contiguity.png"), pb, width = 90, height = 60, units = "mm", dpi = 300)
saveRDS(pc, file.path(FIG, "fig1c.rds"))
saveRDS(pd, file.path(FIG, "fig1d.rds"))
H_D <- max(55, 3 * nrow(big) + 20)
ggsave(file.path(FIG, "Fig1c_selection.pdf"), pc, width = 75, height = 60, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "Fig1c_selection.png"), pc, width = 75, height = 60, units = "mm", dpi = 300)
ggsave(file.path(FIG, "Fig1d_within_species.pdf"), pd, width = 180, height = H_D, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "Fig1d_within_species.png"), pd, width = 180, height = H_D, units = "mm", dpi = 300)
say("saved: fig1b.rds, fig1c.rds, fig1d.rds; Fig1d standalone 180 x %d mm", H_D)
