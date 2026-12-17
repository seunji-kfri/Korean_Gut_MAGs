#!/usr/bin/env Rscript
# phase3_defence_islands_bakta.R
#
# Bakta version of phase3_defence_islands.sh.
#
# The original read DefenseFinder output run on Prokka proteins, Prokka GFF
# coordinates, the Prokka analysis table and the Prokka anti-defence counts. It
# was not part of bakta_recompute_all.R, so the island coefficients in
# FINAL_NUMBERS.csv (+0.063 for ICE) were Prokka values sitting beside Bakta ones.
#
# Island definition is unchanged: three or more defence systems on one contig,
# each within GAP of the previous one.
#
# Two checks are built in.
#   1. the share of defence proteins matched to Bakta coordinates is printed, and
#      the run stops below 99%; a silent mismatch is what broke the prophage
#      intervals
#   2. total defence against IS is refitted on the same table and must reproduce
#      +0.1520 from bakta_recompute_all.R; if it does not, the inputs are wrong
#
# output (nothing of the Prokka version is overwritten)
#   phase2/defence_positions_bakta.tsv
#   function_204/phase3_defence_islands_bakta.csv
#   function_204/phase3_island_counts_bakta.csv
#   function_204/phase3_island_estimates_bakta.csv   <- read by Fig 4
#
# usage: Rscript phase3_defence_islands_bakta.R [max_gap_kb]

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

GAP_KB <- suppressWarnings(as.numeric(commandArgs(TRUE)[1]))
if (is.na(GAP_KB)) GAP_KB <- 10
GAP <- GAP_KB * 1000

ROOT <- Sys.getenv("MAG_ROOT", unset = path.expand("~/Analysis/CRISPRome"))
FUN  <- file.path(ROOT, "analysis/rework/function_204")
P2   <- file.path(ROOT, "phase2")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

say("max gap between consecutive systems: %g kb", GAP_KB)

## ------------------------------------------- 1. defence system coordinates ----
hr("1. defence system coordinates")
d   <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
df  <- fread(file.path(P2, "defence_bakta_systems.tsv"))
cds <- fread(file.path(FUN, "bakta_cds_positions.csv"))

df  <- df[genome %in% d$genome_id]
cds <- cds[genome_id %in% d$genome_id]
say("analysis table: %d genomes", nrow(d))
say("defence systems: %d in %d genomes", nrow(df), uniqueN(df$genome))

pr <- df[, .(locus = trimws(unlist(strsplit(protein_in_syst, ",")))),
         by = .(genome, sys_id, type)]
m <- merge(pr, cds, by.x = c("genome", "locus"),
           by.y = c("genome_id", "locus"), all.x = TRUE)
hit <- mean(!is.na(m$start))
say("defence proteins %d, matched to coordinates %d (%.2f%%)",
    nrow(m), sum(!is.na(m$start)), 100 * hit)
if (hit < 0.99) stop("fewer than 99% of defence proteins matched; check locus tags")

# span of each system: first gene to last gene on one contig
s <- m[!is.na(start), .(start = min(start), end = max(end)),
       by = .(genome_id = genome, contig, sys_id, type)]
n_split <- s[, uniqueN(contig), by = sys_id][V1 > 1, .N]
say("system spans %d; systems split across contigs %d", nrow(s), n_split)

s[, cat := fifelse(type == "Cas", "CRISPR-Cas",
           fifelse(type == "RM" | grepl("^RM_", type), "RM",
           fifelse(grepl("^Abi", type), "Abi", "Other")))]
print(s[, .N, by = cat][order(-N)])
fwrite(s, file.path(P2, "defence_positions_bakta.tsv"), sep = "\t")

## -------------------------------------------------------------- 2. islands ----
hr("2. islands")
setorder(s, genome_id, contig, start)
s[, prev_end := shift(end), by = .(genome_id, contig)]
s[, newgrp := is.na(prev_end) | (start - prev_end) > GAP]
s[, grp := cumsum(newgrp), by = .(genome_id, contig)]

isl <- s[, .(n_sys = .N, n_cat = uniqueN(cat),
             span = max(end) - min(start)),
         by = .(genome_id, contig, grp)][n_sys >= 3]
say("islands (3+ systems within %g kb): %d in %d genomes",
    GAP_KB, nrow(isl), uniqueN(isl$genome_id))
if (nrow(isl) == 0) stop("no islands")

say("")
print(isl[, .(systems_median = as.double(median(n_sys)),
              systems_max = as.double(max(n_sys)),
              span_kb_median = round(median(span) / 1e3, 1),
              categories_median = as.double(median(n_cat)))])

in_isl <- merge(s, isl[, .(genome_id, contig, grp)],
                by = c("genome_id", "contig", "grp"))
say("")
say("systems in an island: %d of %d (%.1f%%)",
    nrow(in_isl), nrow(s), 100 * nrow(in_isl) / nrow(s))
say("  Beavogui 2024 reports about 11%% of the defensome in islands")
say("")
print(merge(s[, .(all = .N), by = cat],
            in_isl[, .(in_island = .N), by = cat], by = "cat", all.x = TRUE)[
      is.na(in_island), in_island := 0L][
      , .(cat, all, in_island, pct = round(100 * in_island / all, 1))][order(-all)])

## ----------------------------------------------------------- 3. per genome ----
hr("3. per genome")
cnt <- isl[, .(n_islands = .N, isl_systems = sum(n_sys)), by = genome_id]
d <- merge(d, cnt, by = "genome_id", all.x = TRUE)
d[is.na(n_islands), `:=`(n_islands = 0L, isl_systems = 0L)]
d[, `:=`(logn50 = log10(N50), sp = factor(species_cluster), isl = n_islands / mb)]

say("carriage %.0f%%, mean %.2f per genome, max %d",
    100 * mean(d$n_islands > 0), mean(d$n_islands), max(d$n_islands))
say("Spearman with N50 %+.3f", cor(d$N50, d$n_islands, method = "spearman"))

## ------------------------------------------------- 4. against the elements ----
hr("4. within species, adjusted for genome size, completeness and log10 N50")
fit <- function(y, x) {
  f <- suppressMessages(suppressWarnings(lmer(
    reformulate(c(x, "mb", "completeness", "logn50", "(1 | sp)"), response = y),
    data = d)))
  co <- summary(f)$coefficients
  data.table(outcome = y, exposure = x, beta = co[x, "Estimate"],
             se = co[x, "Std. Error"], p = co[x, "Pr(>|t|)"])
}
OUT <- c("internal_IS", "external_prophage", "external_ICE", "adf")

est <- rbindlist(lapply(OUT, function(y) fit(y, "isl")))
est[, p_adj := p.adjust(p, "BH")]
say("island density against each outcome (BH within these four)")
print(est[, .(outcome, beta = round(beta, 4), se = round(se, 4),
              p = signif(p, 3), p_adj = signif(p_adj, 3))])
say("Prokka values were: IS +0.2245, prophage -0.0293, ICE +0.0627 (p 0.00723), adf +0.0298")

chk <- rbindlist(lapply(OUT, function(y) fit(y, "defence")))
say("")
say("check, total defence on the same table:")
print(chk[, .(outcome, beta = round(beta, 4), se = round(se, 4), p = signif(p, 3))])
ok <- abs(chk[outcome == "internal_IS", beta] - 0.1520) < 5e-4
say("-> IS coefficient %s +0.1520 from bakta_recompute_all.R",
    if (ok) "matches" else "DOES NOT MATCH")

## ------------------------------------------------------------------ 5. save ----
hr("5. saving")
fwrite(isl, file.path(FUN, "phase3_defence_islands_bakta.csv"))
fwrite(d[, .(genome_id, species_cluster, N50, mb, defence, n_islands, isl_systems,
             internal_IS, external_prophage, external_ICE, adf_sys)],
       file.path(FUN, "phase3_island_counts_bakta.csv"))
fwrite(est, file.path(FUN, "phase3_island_estimates_bakta.csv"))
say("written: phase2/defence_positions_bakta.tsv")
say("         phase3_defence_islands_bakta.csv")
say("         phase3_island_counts_bakta.csv")
say("         phase3_island_estimates_bakta.csv")
