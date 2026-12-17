#!/usr/bin/env Rscript
# S02_n50_thresholds.R   (v2, 2026-10-13)
#
# Supplementary Figure S2: what the analysis-set selection costs.
#
# The analysis set is defined by two conditions, a contig N50 of at least 500 kb
# and at least five such strains per species. Both numbers were chosen, and a
# reviewer will ask what happens at other values. This figure answers that over
# the whole range rather than at the three thresholds of the sensitivity
# analysis, shows which lineages leave first, and compares the set that remains
# with the one that does not.
#
# v2 takes the comparison panel from Fig S1, which is now about the resource
# alone. In v1 the selection was described partly in S1 and partly here with no
# boundary between the two figures.
#
# v2 also computes the completeness curve under the full rule rather than the
# N50 condition alone. Under the N50 condition the 500 kb point of that curve
# was the median of 2,549 genomes, while the boxplot beside it shows 1,909. Two
# panels of one figure would have reported a different number for the same
# quantity.
#
# What the figure does not show is a threshold at which the selection settles.
# Completeness saturates well below 500 kb and the phylum composition keeps
# drifting above it. The chosen value is a compromise between element length and
# the amount of data left, and the manuscript says that rather than claiming a
# plateau.
#
# Everything is read from tableS_catalog_9999.csv, with the analysis set read
# from phase5_analysis_table_bakta.csv. Three counts are checked against the
# values the manuscript states and the run stops if any differs: 9,999 genomes,
# 2,549 at 500 kb, and 138 species with 1,909 strains under the full rule.
#
# usage: Rscript S02_n50_thresholds.R
#   environment: R44_env
#   output: figures_204/FigS2_n50_thresholds.pdf and .png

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

MIN_N50     <- 5e5   # the analysis-set contiguity threshold
MIN_STRAINS <- 5     # strains per species required to enter the analysis set

f <- file.path(FUN, "tableS_catalog_9999.csv")
stopifnot(file.exists(f))
g <- fread(f)

## -------------------------------------------------- column discovery ----
# The species cluster column has been named differently in different versions of
# this table, so it is located rather than assumed. Failing loudly here is better
# than grouping by the wrong column and reporting a plausible wrong number.
sp_cand <- c("species_cluster", "cluster95", "cluster_95", "species_rep",
             "species_representative", "secondary_cluster", "species",
             "species_name")
sp_col <- intersect(sp_cand, names(g))[1]
if (is.na(sp_col)) {
  cat("columns present in tableS_catalog_9999.csv:\n")
  print(names(g))
  stop("no species cluster column found; add its name to sp_cand")
}
ph_cand <- c("phylum", "Phylum", "gtdb_phylum")
ph_col <- intersect(ph_cand, names(g))[1]
if (is.na(ph_col)) stop("no phylum column found")
stopifnot("N50" %in% names(g), "completeness" %in% names(g),
          "genome_size_bp" %in% names(g), "genome_id" %in% names(g))

setnames(g, c(sp_col, ph_col), c("sp", "ph"))
cat(sprintf("species column: %s, phylum column: %s\n", sp_col, ph_col))

# GTDB style prefixes are stripped so the legend reads as names.
g[, ph := sub("^[a-z]__", "", ph)]
g[, mb := genome_size_bp / 1e6]
g[, n50_kb := N50 / 1e3]

## ------------------------------------------------------------- checks ----
N_TOTAL <- 9999
N_N50   <- 2549
N_SP    <- 138
N_STR   <- 1909

if (nrow(g) != N_TOTAL)
  stop(sprintf("expected %d strain-level genomes, found %d", N_TOTAL, nrow(g)))
n_sel <- g[N50 >= MIN_N50, .N]
if (n_sel != N_N50)
  stop(sprintf("expected %d genomes at N50 >= 500 kb, found %d", N_N50, n_sel))

# The full analysis-set rule, recomputed. This is the check that matters: it ties
# this figure to Fig 1c and to every downstream analysis. It returns the retained
# genomes themselves, because panel b takes medians over them.
an_rule <- function(thr, min_strains = MIN_STRAINS) {
  h <- g[N50 >= thr]
  k <- h[, .N, by = sp][N >= min_strains, sp]
  h[sp %in% k]
}
a0 <- an_rule(MIN_N50)
if (uniqueN(a0$sp) != N_SP || nrow(a0) != N_STR)
  stop(sprintf("analysis-set rule gives %d species and %d strains, expected %d and %d",
               uniqueN(a0$sp), nrow(a0), N_SP, N_STR))
cat(sprintf("checks passed: %s genomes, %s at 500 kb, %d species / %s strains\n",
            comma(nrow(g)), comma(n_sel), uniqueN(a0$sp), comma(nrow(a0))))

## ---------------------------------------------------------- the grid ----
# 25 kb steps to 2 Mb. Beyond that the retained set is too small to say anything
# about and the curves are flat.
thr <- seq(0, 2e6, by = 2.5e4)

cur <- rbindlist(lapply(thr, function(t) {
  h <- g[N50 >= t]
  r <- an_rule(t)
  data.table(thr_kb = t / 1e3,
             strains_all = nrow(h),
             species_all = uniqueN(h$sp),
             species_set = uniqueN(r$sp),
             strains_set = nrow(r),
             # medians are taken over the set the paper would actually use at
             # that threshold, not over the N50 condition alone
             med_comp = if (nrow(r)) median(r$completeness) else NA_real_,
             med_mb   = if (nrow(r)) median(r$mb) else NA_real_)
}))

TH <- theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(),
        legend.key.size = unit(3, "mm"),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 10),
        strip.background = element_blank())

VLINE <- geom_vline(xintercept = MIN_N50 / 1e3, linetype = "22", linewidth = 0.3)

## ------------------------------------------------- a. what is lost ----
# Both conditions on one panel. Drawn as two separate panels the curves looked
# alike, since each was a pair of falling lines on a log axis, and the thing
# worth seeing was invisible: the gap between the two conditions is small for
# strains and large for species. Overlaying them makes that gap the subject.
#
# Counts drop by more than an order of magnitude, so the axis is log10. Zero
# counts are dropped first: on a log axis a zero becomes -Inf and the point is
# removed in silence, which would make a curve appear to stop early for no
# visible reason (PATHS.md).
ca <- rbind(
  melt(cur[, .(thr_kb, Strains = strains_all, Species = species_all)],
       id.vars = "thr_kb", variable.name = "lev", value.name = "n")[
         , rule := "Contig N50 threshold only"],
  melt(cur[, .(thr_kb, Strains = strains_set, Species = species_set)],
       id.vars = "thr_kb", variable.name = "lev", value.name = "n")[
         , rule := "and 5 or more strains per species"])[n > 0]
ca[, rule := factor(rule, levels = c("Contig N50 threshold only",
                                     "and 5 or more strains per species"))]

pa <- ggplot(ca, aes(thr_kb, n, colour = lev, linetype = rule)) +
  geom_line(linewidth = 0.5) +
  VLINE +
  scale_colour_manual(values = c(Strains = "#1f6f8b", Species = "#e0a458"),
                      name = NULL) +
  scale_linetype_manual(
    values = c("Contig N50 threshold only" = "solid",
               "and 5 or more strains per species" = "21"),
    name = NULL) +
  scale_y_log10(labels = comma) +
  # Real coordinates, not Inf: the vertical axis is log10 (PATHS.md).
  annotate("text", x = MIN_N50 / 1e3, y = min(ca$n), hjust = -0.08, vjust = -0.5,
           size = 2.3, lineheight = 0.95,
           # ASCII only; the png device has no glyph for the inequality signs.
           label = sprintf("at 500 kb:\n%d species, %s strains",
                           uniqueN(a0$sp), comma(nrow(a0)))) +
  labs(x = "Contig N50 threshold (kb)", y = "Genomes or species retained") +
  # The two linetype labels are long, and side by side the dashed key ran into
  # the text of the second. One per row instead.
  guides(colour = guide_legend(order = 1),
         linetype = guide_legend(order = 2, nrow = 2)) +
  TH + theme(legend.position = "bottom", legend.box = "vertical",
             legend.box.just = "left",
             legend.spacing.y = unit(1, "mm"),
             legend.margin = margin(t = 0, b = 0, l = 0, r = 0),
             legend.box.margin = margin(t = -2))

## --------------------- b. the threshold selects on quality as well ----
# Completeness only. The median assembly size was plotted here in an earlier
# version and was dropped: its curve is not monotonic between about 700 and
# 1,200 kb, which invites an explanation the paper has no reason to give. That
# dip is roughly two fifths a change in the phylum mix and the rest a shift
# inside Bacillota. The size comparison that does matter is in panel d, where
# two groups are compared directly and no such artefact arises.
#
# What this panel carries is the shape. Completeness saturates well below the
# chosen threshold, so raising the threshold further buys no quality and costs
# genomes. It does not show a point at which the selection stabilises.
pb <- ggplot(cur[!is.na(med_comp)], aes(thr_kb, med_comp)) +
  geom_line(linewidth = 0.5, colour = "grey25") +
  VLINE +
  # Short title. Spelled out as "Median completeness of retained genomes (%)" it
  # ran past the top of the panel and the closing bracket was cut off. What the
  # median is taken over is said in the figure legend.
  labs(x = "Contig N50 threshold (kb)", y = "Median completeness (%)") +
  TH

## --------------------------------------- c. which lineages leave ----
# Composition at six thresholds. Phyla below 2% of the full catalog are pooled so
# the legend stays readable; the pooling is stated in the legend.
shown <- c(0, 250, 500, 750, 1000, 1500)
keep_ph <- g[, .N, by = ph][N / nrow(g) >= 0.02, ph]
cat("\nphyla shown separately: ", paste(sort(keep_ph), collapse = ", "), "\n", sep = "")

cc <- rbindlist(lapply(shown, function(t) {
  h <- g[N50 >= t * 1e3]
  h[, .(n = .N), by = .(ph2 = ifelse(ph %in% keep_ph, ph, "Other phyla"))][
    , .(thr_kb = t, ph2, pct = 100 * n / sum(n), n = n)]
}))
lev <- c(sort(setdiff(unique(cc$ph2), "Other phyla")), "Other phyla")
cc[, ph2 := factor(ph2, levels = lev)]
cc[, thr_lab := factor(sprintf("%g", thr_kb), levels = sprintf("%g", shown))]

PPAL <- c("#1f6f8b", "#e0a458", "#9c6b9c", "#6b8f71", "#b4656f",
          "#7d8fa0")[seq_along(lev)]
names(PPAL) <- lev
PPAL["Other phyla"] <- "#dcdcdc"

pc <- ggplot(cc, aes(thr_lab, pct, fill = ph2)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = PPAL, name = NULL) +
  scale_y_continuous(expand = expansion(c(0, 0.02))) +
  labs(x = "Contig N50 threshold (kb)", y = "Genomes retained (%)") +
  guides(fill = guide_legend(nrow = 2)) +
  TH + theme(legend.position = "bottom", legend.margin = margin(t = -4))

## ------------------------- d. the analysis set against everything else ----
# Moved here from Fig S1. The 1,909 strains were selected on contiguity, so
# their N50 is higher by construction and comparing it would say nothing. The
# question a reviewer asks is whether selecting on contiguity also selected on
# quality or on assembly size, and that is what this panel answers.
#
# "Not selected" is everything else in the catalog, which includes the genomes
# that passed the 500 kb threshold but whose species did not reach five such
# strains. The panel therefore shows the two conditions together, not the N50
# condition alone, and the figure legend says so.
f_an <- file.path(FUN, "phase5_analysis_table_bakta.csv")
stopifnot(file.exists(f_an))
an <- fread(f_an)
stopifnot("genome_id" %in% names(an))
g[, in_analysis := genome_id %in% an$genome_id]
cat(sprintf("\nanalysis set matched in the catalog: %d of %d\n",
            g[in_analysis == TRUE, .N], nrow(an)))
if (g[in_analysis == TRUE, .N] != nrow(an))
  stop("some analysis-set genome ids are not in tableS_catalog_9999.csv")
# the table read from disk and the rule recomputed here must agree
if (g[in_analysis == TRUE, .N] != nrow(a0))
  stop(sprintf("analysis table has %d genomes but the rule gives %d",
               g[in_analysis == TRUE, .N], nrow(a0)))

gl <- melt(g[, .(in_analysis, `Completeness (%)` = completeness,
                 `Assembly size (Mb)` = mb)],
           id.vars = "in_analysis", variable.name = "metric")
gl[, grp := factor(ifelse(in_analysis, "Analysis set", "Not selected"),
                   levels = c("Analysis set", "Not selected"))]

pd <- ggplot(gl, aes(grp, value, fill = grp)) +
  geom_boxplot(outlier.size = 0.2, outlier.alpha = 0.25, linewidth = 0.25,
               width = 0.55, show.legend = FALSE) +
  scale_fill_manual(values = c("Analysis set" = "#1f6f8b",
                               "Not selected" = "grey80")) +
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = NULL) +
  TH + theme(axis.text.x = element_text(angle = 20, hjust = 1))

cat("\nanalysis set against the rest\n")
print(g[, .(n = .N, completeness = round(median(completeness), 1),
            size_mb = round(median(mb), 2),
            n50_kb = round(median(n50_kb))), by = in_analysis])

## ---------------------------------------------------------- assemble ----
# facet panels pull on the axis positions of their neighbours, so the row holding
# pd is laid out with free() (PATHS.md).
fig <- (pa | pb) / free(pc | pd) +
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
pan(ca, "FigS2a")
pan(cur[!is.na(med_comp)], "FigS2b")
pan(cc, "FigS2c")
pan(gl, "FigS2d")

ggsave(file.path(FIG, "FigS2_n50_thresholds.pdf"), fig,
       width = 180, height = 155, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "FigS2_n50_thresholds.png"), fig,
       width = 180, height = 155, units = "mm", dpi = 400)

cat(sprintf("\nwritten:\n  %s\n  %s\n",
            file.path(FIG, "FigS2_n50_thresholds.pdf"),
            file.path(FIG, "FigS2_n50_thresholds.png")))

fwrite(cur, file.path(FUN, "figS2_threshold_curve.csv"))
fwrite(cc,  file.path(FUN, "figS2_threshold_phylum.csv"))
cat(sprintf("  %s\n  %s\n",
            file.path(FUN, "figS2_threshold_curve.csv"),
            file.path(FUN, "figS2_threshold_phylum.csv")))

## ------------------------------------------------- values for the legend ----
cat("\nvalues to carry into the legend and FINAL_NUMBERS\n")
for (t in c(500, 750, 1000)) {
  r <- cur[thr_kb == t]
  cat(sprintf("  %4g kb: %s of 9,999 genomes pass N50, rule gives %d species / %s strains\n",
              t, comma(r$strains_all), r$species_set, comma(r$strains_set)))
}
r0 <- cur[thr_kb == 0]; r5 <- cur[thr_kb == 500]
cat(sprintf("  median completeness under the rule: %.1f%% at no threshold, %.1f%% at 500 kb\n",
            r0$med_comp, r5$med_comp))
# Where completeness stops improving. This is the sentence the Introduction uses,
# so it is read off the curve rather than eyeballed from the figure.
sat <- cur[!is.na(med_comp)][med_comp >= 0.99 * max(med_comp, na.rm = TRUE)][1]
cat(sprintf("  completeness reaches 99%% of its ceiling at %g kb (%.1f%%)\n",
            sat$thr_kb, sat$med_comp))
cat(sprintf("  species lost to the 5-strain rule at 500 kb: %d of %d\n",
            r5$species_all - r5$species_set, r5$species_all))

# What a different per-species minimum would have given, at the chosen contiguity
# threshold. Counted rather than computed, so it needs no re-annotation.
#
# The minimum of five was fixed in DECISION_RULES section 7, written before the
# elements were counted, and is not revisited here. These numbers exist so that
# the question "why not three" has an answer with a size attached. Note that
# lowering it would not change a verdict: the second condition of the section 11
# rule is a species-level meta-analysis that requires ten strains per species,
# which a species of three or four cannot enter whatever the minimum is.
# 2026-11-25. 이 셋을 화면에만 찍고 있었다. 계획서가 R1 재료로 적어 두었으므로
# 본문에 들어갈 수 있고, 그러면 등록부가 읽을 파일이 있어야 한다.
cat("\n  per-species minimum at 500 kb, for reference\n")
minrule <- rbindlist(lapply(c(3, 5, 10), function(m) {
  r <- an_rule(MIN_N50, m)
  data.table(min_strains = m, species = uniqueN(r$sp), strains = nrow(r))
}))
for (i in seq_len(nrow(minrule)))
  cat(sprintf("    %2d or more: %3d species, %s strains\n",
              minrule$min_strains[i], minrule$species[i], comma(minrule$strains[i])))
fwrite(minrule, file.path(FUN, "figS2_min_strains.csv"))
cat(sprintf("    written: %s\n", file.path(FUN, "figS2_min_strains.csv")))
cat("\nphylum composition at 0 and 500 kb\n")
print(dcast(cc[thr_kb %in% c(0, 500)], ph2 ~ thr_kb, value.var = "pct")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x, 1) else x)])

cat("\ncheck the panel tags and the italics in the PDF, not the PNG (PATHS.md)\n")
