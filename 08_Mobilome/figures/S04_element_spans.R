#!/usr/bin/env Rscript
# S04_element_spans.R
#
# Supplementary Figure S4: how long the detected elements are, and why spans
# over 100 kb are discarded.
#
# A conjugative element is detected as a conjugation system, and its span is the
# range from the first to the last gene of that system on one contig. When the
# system genes are scattered across a contig the span runs far beyond any real
# element, so spans over 100 kb are discarded whole rather than truncated. This
# figure is the evidence for that rule: the length distribution has a tail that
# reaches the megabase scale, far outside the 20 to 100 kb a conjugative element
# occupies.
#
# It also shows the limitation that survives the rule. The span is the range of
# the system genes, not the boundary of the element, so it is a lower bound on
# the element and the cargo denominator is correspondingly narrow
# (DECISION_RULES 13-4).
#
# Prophage lengths are drawn beside them. geNomad estimates element boundaries
# while CONJScan gives the range of a gene set, so the two are not the same kind
# of measurement, and showing them together is what makes that visible.
#
# The spans are rebuilt here from the same sources cargo_step1_membership.R uses,
# because bakta_ice_intervals.csv holds only the spans that survived the rule and
# the discarded ones are the point of the figure. The constants come from
# cargo_classes.R so that the two scripts cannot drift apart, and three counts
# are checked against what cargo_step1 reported: 681 systems, 850 spans kept and
# 60 discarded. If any differs the span logic here is not the span logic there.
#
# usage: Rscript S04_element_spans.R
#   environment: R44_env
#   output: figures_204/FigS4_element_spans.pdf and .png

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
PH2  <- file.path(ROOT, "phase2")
FIG  <- file.path(ROOT, "figures_204")
dir.create(FIG, showWarnings = FALSE)

# ICE_WHOLENESS and ICE_MAX_SPAN live in one place only (PATHS.md).
source(file.path(ROOT, "cargo_classes.R"))
cat(sprintf("from cargo_classes.R: wholeness >= %.2f, max span %s bp\n",
            ICE_WHOLENESS, comma(ICE_MAX_SPAN)))

N_SYS  <- 681
N_KEPT <- 850
N_LONG <- 60

## ------------------------------------------------- systems to include ----
sysf <- fread(file.path(PH2, "conjscan_bakta_systems.tsv"))
stopifnot(all(c("genome_id", "sys_id", "wholeness") %in% names(sysf)))
keep <- sysf[wholeness >= ICE_WHOLENESS]
cat(sprintf("conjugation systems: %s called, %s at wholeness >= %.2f\n",
            comma(nrow(sysf)), comma(nrow(keep)), ICE_WHOLENESS))
if (nrow(keep) != N_SYS)
  stop(sprintf("expected %d systems at the wholeness cutoff, found %d",
               N_SYS, nrow(keep)))

## ------------------------------------------------- system gene membership ----
# best_solution.tsv carries the gene membership. Its header is not on a fixed
# line, so it is located rather than counted (PATHS.md).
#
# The last column, used_in, is empty on some rows. With fill left at its default
# fread stops at the first such row, returns what it read and raises a warning,
# so a first version of this script recovered only 241 of the 681 systems. The
# body is therefore filtered before parsing and fill is set.
read_best <- function(g) {
  f <- file.path(PH2, "conjscan_bakta", g, "best_solution.tsv")
  if (!file.exists(f)) return(NULL)
  ln <- readLines(f, warn = FALSE)
  h <- grep("^replicon\thit_id", ln)
  if (!length(h)) return(NULL)
  hdr  <- ln[h[1]]
  body <- ln[-seq_len(h[1])]
  body <- body[!startsWith(body, "#")]     # further comment blocks
  body <- body[body != hdr]                 # repeated headers
  body <- body[nzchar(trimws(body))]
  if (!length(body)) return(NULL)
  b <- fread(text = c(hdr, body), sep = "\t", fill = TRUE,
             colClasses = "character", showProgress = FALSE)
  if (!nrow(b)) return(NULL)
  b[, genome_id := g]
  b
}

gs <- unique(keep$genome_id)
cat(sprintf("reading best_solution.tsv for %d genomes\n", length(gs)))
bs <- rbindlist(lapply(gs, read_best), fill = TRUE)
if (!nrow(bs)) stop("no best_solution.tsv could be read")
need <- c("hit_id", "sys_id", "genome_id")
miss <- setdiff(need, names(bs))
if (length(miss)) {
  cat("columns found in best_solution.tsv:\n"); print(names(bs))
  stop("columns missing: ", paste(miss, collapse = ", "))
}
bs <- bs[sys_id %in% keep$sys_id]
cat(sprintf("system genes: %s rows in %d systems\n",
            comma(nrow(bs)), uniqueN(bs$sys_id)))

# Every system that passed the wholeness cutoff must have genes. A shortfall
# means the files were parsed incompletely, which is what happened the first time
# this ran, so it is named here rather than left to the span count to reveal.
missing_sys <- setdiff(keep$sys_id, unique(bs$sys_id))
if (length(missing_sys)) {
  cat(sprintf("systems with no gene recovered: %d of %d\n",
              length(missing_sys), nrow(keep)))
  print(head(missing_sys, 5))
  stop("some systems lost their genes while reading best_solution.tsv")
}

## ----------------------------------------------------------- the spans ----
pos <- fread(file.path(FUN, "bakta_cds_positions.csv"))
stopifnot(all(c("genome_id", "contig", "start", "end", "locus") %in% names(pos)))

j <- merge(bs[, .(genome_id, sys_id, locus = hit_id)], pos,
           by = c("genome_id", "locus"))
cat(sprintf("system genes matched to coordinates: %s of %s\n",
            comma(nrow(j)), comma(nrow(bs))))
if (nrow(j) == 0) stop("no system gene matched a CDS position")

# One span per system and contig. A system whose genes fall on several contigs
# gives one span per contig.
sp <- j[, .(estart = min(start), estop = max(end), n_genes = .N),
        by = .(genome_id, sys_id, contig)]
sp[, len_kb := (estop - estart) / 1e3]
sp[, long := len_kb * 1e3 > ICE_MAX_SPAN]

n_long <- sp[long == TRUE, .N]
n_kept <- sp[long == FALSE, .N]
cat(sprintf("spans built %d, discarded for length %d, kept %d\n",
            nrow(sp), n_long, n_kept))
if (n_kept != N_KEPT || n_long != N_LONG)
  stop(sprintf("expected %d kept and %d discarded, found %d and %d; the span logic here differs from cargo_step1_membership.R",
               N_KEPT, N_LONG, n_kept, n_long))

cat(sprintf("kept spans: median %.1f kb, range %.1f to %.1f kb\n",
            median(sp[long == FALSE, len_kb]), min(sp[long == FALSE, len_kb]),
            max(sp[long == FALSE, len_kb])))
cat(sprintf("discarded spans: median %.0f kb, longest %.2f Mb\n",
            median(sp[long == TRUE, len_kb]), max(sp$len_kb) / 1e3))

# 2026-12-02. 이 수들을 화면에만 찍고 있었다. R3 은 남은 850 만 적고 버린 60 은
# 적지 않는데, 분모 없이 남은 수만 쓰면 규칙의 크기를 독자가 모른다. 그리고
# `bakta_ice_intervals.csv` 는 이미 자른 판이라 **저장된 파일 어디에도 910 이
# 없다.** 등록부가 읽을 파일을 남긴다.
span_counts <- data.table(
  built          = nrow(sp),
  discarded      = n_long,
  kept           = n_kept,
  max_span_bp    = ICE_MAX_SPAN,
  kept_median_kb = round(median(sp[long == FALSE, len_kb]), 1),
  disc_median_kb = round(median(sp[long == TRUE,  len_kb]), 1),
  longest_mb     = round(max(sp$len_kb) / 1e3, 2))
fwrite(span_counts, file.path(FUN, "figS_element_span_counts.csv"))
cat(sprintf("written: %s\n", file.path(FUN, "figS_element_span_counts.csv")))

## -------------------------------------------------------- prophages ----
pv <- fread(file.path(PH2, "prophage_intervals.tsv"))
pvn <- names(pv)
c_s <- intersect(c("start", "estart", "begin"), pvn)[1]
c_e <- intersect(c("end", "stop", "estop"), pvn)[1]
if (is.na(c_s) || is.na(c_e)) {
  cat("columns in prophage_intervals.tsv:\n"); print(pvn)
  stop("no start and end columns found")
}
setnames(pv, c(c_s, c_e), c("pstart", "pstop"))
pv[, len_kb := (pstop - pstart) / 1e3]
cat(sprintf("\nprophages %s, median %.1f kb, range %.1f to %.1f kb\n",
            comma(nrow(pv)), median(pv$len_kb), min(pv$len_kb), max(pv$len_kb)))

TH <- theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 10),
        strip.background = element_blank())

CUT <- ICE_MAX_SPAN / 1e3

## ------------------------------- a. span lengths and where the rule cuts ----
# Log scale: the lengths run from under a kilobase to over a megabase. The
# discarded spans are drawn, not removed, because they are the reason for the
# rule.
pa <- ggplot(sp, aes(len_kb, fill = long)) +
  geom_histogram(bins = 55, colour = NA) +
  geom_vline(xintercept = CUT, linetype = "22", linewidth = 0.3) +
  scale_fill_manual(values = c("FALSE" = "#1f6f8b", "TRUE" = "#b4656f"),
                    labels = c("FALSE" = "Kept", "TRUE" = "Discarded"),
                    name = NULL) +
  scale_x_log10(labels = comma) +
  # Real coordinates: the horizontal axis is log10 and a label at x = Inf would
  # survive while one at -Inf would not (PATHS.md).
  # Top left, where the histogram is empty. Beside the cut line the label ran
  # into the legend and off the panel edge.
  annotate("text", x = min(sp$len_kb), y = Inf, hjust = 0, vjust = 1.3,
           size = 2.3, lineheight = 0.95,
           # ASCII only; the png device has no glyph for the inequality signs.
           label = sprintf("over 100 kb: %d of %d spans\ndiscarded whole",
                           n_long, nrow(sp))) +
  labs(x = "Span length (kb, log scale)", y = "Spans") +
  TH + theme(legend.position = "bottom", legend.margin = margin(t = -4))

## ------------------------------- b. why the long spans are not elements ----
# A span is long because the system genes are spread out, not because the element
# is large. Plotting length against the number of system genes shows that: the
# discarded spans hold no more genes than the kept ones.
pb <- ggplot(sp, aes(n_genes, len_kb, colour = long)) +
  geom_point(size = 0.5, alpha = 0.4) +
  geom_hline(yintercept = CUT, linetype = "22", linewidth = 0.3) +
  scale_colour_manual(values = c("FALSE" = "#1f6f8b", "TRUE" = "#b4656f"),
                      guide = "none") +
  scale_y_log10(labels = comma) +
  labs(x = "Genes in the conjugation system",
       y = "Span length (kb, log scale)") +
  TH

## ----------------------------- c. the two element classes are not alike ----
# geNomad estimates element boundaries; CONJScan gives the range of a gene set.
# Showing the two length distributions together is the clearest way to say that
# the spans of the two classes are not the same kind of measurement.
cmp <- rbind(
  data.table(cls = "Prophage (geNomad boundary)", len_kb = pv$len_kb),
  data.table(cls = "Conjugation system (gene range)",
             len_kb = sp[long == FALSE, len_kb]))
cmp[, cls := factor(cls, levels = c("Prophage (geNomad boundary)",
                                    "Conjugation system (gene range)"))]

pc <- ggplot(cmp, aes(len_kb, cls, fill = cls)) +
  geom_boxplot(outlier.size = 0.2, outlier.alpha = 0.2, linewidth = 0.25,
               width = 0.5, show.legend = FALSE) +
  scale_fill_manual(values = c("#9c6b9c", "#1f6f8b")) +
  scale_x_log10(labels = comma) +
  labs(x = "Length (kb, log scale)", y = NULL) +
  TH + theme(axis.text.y = element_text(size = 6.5))

## ---------------------------------------------------------- assemble ----
# free() on the bottom row. Panel c carries long category labels on its vertical
# axis, and without free() patchwork reserves the same left margin on the row
# above, which pushed panels a and b to the right and narrowed both.
fig <- (pa | pb) / free(pc) +
  plot_layout(heights = c(1, 0.5)) +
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
pan(sp[, .(len_kb, long)], "FigS4a")
pan(sp[, .(n_genes, len_kb, long)], "FigS4b")
pan(cmp[, .(len_kb, cls)], "FigS4c")

ggsave(file.path(FIG, "FigS4_element_spans.pdf"), fig,
       width = 180, height = 125, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "FigS4_element_spans.png"), fig,
       width = 180, height = 125, units = "mm", dpi = 400)

cat(sprintf("\nwritten:\n  %s\n  %s\n",
            file.path(FIG, "FigS4_element_spans.pdf"),
            file.path(FIG, "FigS4_element_spans.png")))

fwrite(sp[, .(genome_id, sys_id, contig, estart, estop, n_genes,
              len_kb = round(len_kb, 2), discarded = long)],
       file.path(FUN, "figS4_element_spans.csv"))
cat(sprintf("  %s\n", file.path(FUN, "figS4_element_spans.csv")))

## ------------------------------------------------- values for the legend ----
cat("\nvalues to carry into the legend and FINAL_NUMBERS\n")
cat(sprintf("  spans built %d, kept %d, discarded %d (%.1f%%)\n",
            nrow(sp), n_kept, n_long, 100 * n_long / nrow(sp)))
cat(sprintf("  systems split across contigs: %d\n",
            sp[, uniqueN(contig), by = sys_id][V1 > 1, .N]))
cat(sprintf("  kept spans median %.1f kb, 90th percentile %.1f kb\n",
            median(sp[long == FALSE, len_kb]),
            quantile(sp[long == FALSE, len_kb], 0.9)))
cat(sprintf("  discarded spans median %.0f kb, longest %.2f Mb\n",
            median(sp[long == TRUE, len_kb]), max(sp$len_kb) / 1e3))
cat(sprintf("  genes per span, kept %.1f vs discarded %.1f (median)\n",
            median(sp[long == FALSE, n_genes]), median(sp[long == TRUE, n_genes])))
cat(sprintf("  prophages %s, median %.1f kb\n", comma(nrow(pv)), median(pv$len_kb)))

cat("\ncheck the panel tags in the PDF, not the PNG (PATHS.md)\n")
