#!/usr/bin/env Rscript
# bakta_vs_prokka.R
#
# Does Bakta change the gene counts this work rests on?
#
# Prokka leaves a large share of genes as "hypothetical protein", and Bakta's
# larger, more current reference database assigns function to more of them. Two
# measures here are built on Prokka product names — the transposase count and the
# integrase count — and if Prokka is missing some, those numbers are low.
#
# Everything else is unaffected. DefenseFinder, CONJScan and AntiDefenseFinder
# read protein sequences and match HMM profiles, so the product name is
# irrelevant to them; geNomad and CheckV predict their own genes.
#
# What matters is not whether the counts differ but whether they differ evenly.
# A shortfall spread across all genomes shifts the intercept and leaves the
# within-species associations alone. A shortfall that tracks contiguity or
# lineage does not.
#
# usage: Rscript bakta_vs_prokka.R
#   run from ~/Analysis/CRISPRome/bakta_test after the Bakta runs finish

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
HYB  <- "/kcgmSTO/userdata/MAGs/hybrid/annotation"
LIV  <- "/kcgmSTO/userdata/MAGs_liver_disease/annotation"
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

# the patterns the analysis uses, applied to whichever annotation is in hand
PAT_TP <- "transposase|is[0-9]|insertion sequence|transposon|tn[0-9]|tnpa|tnpb"
PAT_IG <- "integrase|recombinase|resolvase|site-specific recombin|xerc|xerd"

gl <- fread("test20.csv")
say("genomes %d", nrow(gl))

## -------------------------------------------------------- 1. read both ----
hr("1. reading annotations")

read_prokka <- function(g) {
  subj <- sub("C[0-9]+$", "", g)
  base <- if (grepl("^J", g)) HYB else LIV
  f <- file.path(base, subj, paste0(g, ".prokka"), paste0(g, ".tsv"))
  if (!file.exists(f)) {
    other <- if (base == HYB) LIV else HYB
    f <- file.path(other, subj, paste0(g, ".prokka"), paste0(g, ".tsv"))
  }
  if (!file.exists(f)) return(NULL)
  x <- fread(f, sep = "\t", quote = "")
  setnames(x, make.names(names(x)))
  x <- x[ftype == "CDS"]
  data.table(genome_id = g, tool = "prokka",
             product = tolower(paste(x$gene, x$product)))
}

read_bakta <- function(g) {
  f <- file.path(paste0("out_", g), paste0(g, ".tsv"))
  if (!file.exists(f)) return(NULL)
  # bakta's tsv has comment lines before the header
  x <- fread(f, sep = "\t", quote = "", skip = "#Sequence Id")
  setnames(x, make.names(names(x)))
  cds <- grep("^Type$|^type$", names(x), value = TRUE)[1]
  prod <- grep("Product|product", names(x), value = TRUE)[1]
  gene <- grep("^Gene$|^gene$", names(x), value = TRUE)[1]
  x <- x[get(cds) == "cds"]
  data.table(genome_id = g, tool = "bakta",
             product = tolower(paste(x[[gene]], x[[prod]])))
}

all <- rbindlist(c(lapply(gl$genome_id, read_prokka),
                   lapply(gl$genome_id, read_bakta)), fill = TRUE)
if (nrow(all) == 0) { say("no annotations read"); quit(status = 1) }
say("CDS rows %d (prokka %d, bakta %d)",
    nrow(all), all[tool == "prokka", .N], all[tool == "bakta", .N])

done <- all[, .(n = uniqueN(tool)), by = genome_id][n == 2, genome_id]
say("genomes with both %d", length(done))
all <- all[genome_id %in% done]

## ------------------------------------------------------ 2. hypothetical ----
hr("2. how much is left unannotated")
all[, hyp := grepl("hypothetical|uncharacteri|unknown function|^na $|^ $",
                   product)]
print(all[, .(cds = .N, hypothetical = sum(hyp),
              pct = as.double(round(100 * mean(hyp), 1))), by = tool])

## --------------------------------------------------------- 3. the counts ----
hr("3. transposase and integrase counts")
all[, `:=`(tp = grepl(PAT_TP, product), ig = grepl(PAT_IG, product))]
cnt <- dcast(all[, .(tp = sum(tp), ig = sum(ig), cds = .N),
                 by = .(genome_id, tool)],
             genome_id ~ tool, value.var = c("tp", "ig", "cds"))
cnt <- merge(cnt, gl, by = "genome_id")

cat("\n-- per genome --\n")
print(cnt[order(-N50), .(genome_id, N50_kb = round(N50 / 1e3),
                         cds_p = cds_prokka, cds_b = cds_bakta,
                         tp_p = tp_prokka, tp_b = tp_bakta,
                         ig_p = ig_prokka, ig_b = ig_bakta)])

cat("\n-- totals --\n")
say("  CDS          prokka %d, bakta %d  (%.1f%% more)",
    cnt[, sum(cds_prokka)], cnt[, sum(cds_bakta)],
    100 * (cnt[, sum(cds_bakta)] / cnt[, sum(cds_prokka)] - 1))
say("  transposase  prokka %d, bakta %d  (%.1f%% more)",
    cnt[, sum(tp_prokka)], cnt[, sum(tp_bakta)],
    100 * (cnt[, sum(tp_bakta)] / cnt[, sum(tp_prokka)] - 1))
say("  integrase    prokka %d, bakta %d  (%.1f%% more)",
    cnt[, sum(ig_prokka)], cnt[, sum(ig_bakta)],
    100 * (cnt[, sum(ig_bakta)] / cnt[, sum(ig_prokka)] - 1))

## -------------------------------------------------- 4. is it even ----
hr("4. is the difference even across genomes")
say("a shortfall spread evenly rescales the slope and leaves its direction and")
say("significance alone. one that varies with defence content or with contiguity")
say("does not, and that is what decides whether this has to be rerun.")
say("")
cnt[, `:=`(tp_ratio = (tp_bakta + 0.5) / (tp_prokka + 0.5),
           ig_ratio = (ig_bakta + 0.5) / (ig_prokka + 0.5))]
print(cnt[, .(tp_ratio_median = as.double(round(median(tp_ratio), 2)),
              tp_ratio_min = as.double(round(min(tp_ratio), 2)),
              tp_ratio_max = as.double(round(max(tp_ratio), 2)),
              ig_ratio_median = as.double(round(median(ig_ratio), 2)))])

# the defence density of the same genomes, to test the dangerous case
FUN <- file.path(ROOT, "analysis/rework/function_204")
pt <- fread(file.path(FUN, "phase5_analysis_table.csv"))[
      , .(genome_id, defence, mb)]
cnt <- merge(cnt, pt, by = "genome_id", all.x = TRUE)

cv <- function(v) sd(v) / mean(v)
say("")
say("-- the three that matter --")
say("")
say("  1. is the ratio steady across genomes (coefficient of variation)")
say("       transposase %.3f", cv(cnt$tp_ratio))
say("       integrase   %.3f", cv(cnt$ig_ratio))
say("     under 0.3: the shortfall is even")
say("")
say("  2. does the ratio track defence content")
say("       transposase %+.3f", cor(cnt$defence, cnt$tp_ratio,
                                    method = "spearman", use = "complete.obs"))
say("       integrase   %+.3f", cor(cnt$defence, cnt$ig_ratio,
                                    method = "spearman", use = "complete.obs"))
say("     this is the one that could flip a coefficient. under 0.3 in absolute")
say("     value is fine; above it the two annotations disagree in a way that")
say("     is correlated with the exposure")
say("")
say("  3. does the ratio track contiguity")
say("       transposase %+.3f", cor(cnt$N50, cnt$tp_ratio, method = "spearman"))
say("       integrase   %+.3f", cor(cnt$N50, cnt$ig_ratio, method = "spearman"))
say("")
say("-- for reference --")
say("  count correlation, transposase %.3f, integrase %.3f",
    cor(cnt$tp_prokka, cnt$tp_bakta, method = "spearman"),
    cor(cnt$ig_prokka, cnt$ig_bakta, method = "spearman"))

## ------------------------------------------- 4b. the slope itself ----
hr("4b. the slope, computed both ways")
say("20 genomes is too few to estimate this properly and it spans many species,")
say("so this is a sanity check on direction and rough size, not a test.")
say("")
if (all(c("defence", "mb") %in% names(cnt)) && cnt[!is.na(defence), .N] >= 10) {
  x <- cnt[!is.na(defence)]
  for (tool in c("prokka", "bakta")) {
    x[, y := get(paste0("tp_", tool)) / mb]
    f <- lm(y ~ defence, data = x)
    co <- summary(f)$coefficients
    say("  transposase/Mb ~ defence, %s   %+.4f (se %.4f, p %.2g)",
        tool, co["defence", 1], co["defence", 2], co["defence", 4])
  }
} else say("  not enough overlap with the analysis table")

## ------------------------------------------------------ 5. what bakta adds ----
hr("5. what Bakta calls transposase that Prokka does not")
b <- all[tool == "bakta" & tp == TRUE, .N, by = product][order(-N)]
p <- all[tool == "prokka" & tp == TRUE, .N, by = product][order(-N)]
cat("\n-- bakta, top 12 --\n"); print(head(b, 12))
cat("\n-- prokka, top 12 --\n"); print(head(p, 12))

## ------------------------------------------------------------ 6. reading ----
hr("6. how to read this")
say("  all three under 0.3          the Prokka numbers stand; note the")
say("                               difference in Limitation")
say("  ratio varies with defence    rerun on Bakta. this is the case that")
say("                               could change a coefficient")
say("  ratio varies with N50        rerun, or restrict the contiguity range")
say("")
say("only the transposase and integrase counts are at stake. the defence,")
say("anti-defence, prophage and ICE calls do not use product names.")

fwrite(cnt, "bakta_vs_prokka.csv")
say("")
say("written: bakta_vs_prokka.csv")
