#!/usr/bin/env Rscript
# bakta_recompute_all.R
#
# Rebuild the analysis table on the Bakta annotation and rerun every result.
#
# Everything published so far was computed on Prokka gene names. Bakta finds 69%
# more transposases and 124% more integrases on essentially the same gene
# predictions, so all of it has to be recomputed. The defence, anti-defence and
# ICE calls were rerun on the Bakta proteins for the same reason: the locus tags
# differ, and coordinate analyses would misalign otherwise.
#
# Prophage calls are unchanged. geNomad predicts its own genes and never used
# Prokka.
#
# Two things changed in the counting beyond the tool:
#   Rpn, PD-(D/E)xK and YhgA-like proteins are excluded from the transposase
#   count. They carry a transposase-like catalytic domain without being
#   insertion sequences.
#   Conjugative transposon machinery (TraJ through TraO, TnpW, and anything
#   named "conjugative transposon") is excluded too. Those are ICE parts,
#   already counted by CONJScan, and the internal/external split depends on
#   keeping them out of the insertion sequence count. Prokka never found them.
#
# usage: Rscript bakta_recompute_all.R

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
P2   <- file.path(ROOT, "phase2")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ------------------------------------------------------- 1. build table ----
hr("1. building the analysis table")

old <- fread(file.path(FUN, "phase5_analysis_table.csv"))
d <- old[, .(genome_id, species_cluster, species, N50, mb)]
t <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[, .(genome_id, completeness)]
d <- merge(d, t, by = "genome_id")
say("strains %d, species %d", nrow(d), uniqueN(d$species_cluster))

# mobile element genes from Bakta
b <- fread(file.path(P2, "bakta_counts.tsv"))
d <- merge(d, b[, .(genome_id, cds, transposase, integrase)], by = "genome_id")
d[, `:=`(internal_IS = transposase / mb, integrase_per_Mb = integrase / mb)]

# prophages, unchanged
pv <- fread(file.path(FUN, "phase2_prophage_counts.csv"))[, .(genome_id, n_provirus)]
d <- merge(d, pv, by = "genome_id", all.x = TRUE)
d[is.na(n_provirus), n_provirus := 0L]
d[, external_prophage := n_provirus / mb]

# ICE from the Bakta rerun, wholeness >= 0.7 as decided
ic <- fread(file.path(P2, "conjscan_bakta_systems.tsv"))
icc <- ic[wholeness >= 0.7, .(ice_sys = .N), by = genome_id]
d <- merge(d, icc, by = "genome_id", all.x = TRUE)
d[is.na(ice_sys), ice_sys := 0L]
d[, external_ICE := ice_sys / mb]

# defence, counted as genes so the units match
df <- fread(file.path(P2, "defence_bakta_systems.tsv"))
df[, cat := fifelse(type == "Cas", "CRISPR-Cas",
            fifelse(grepl("^RM_", type), "RM",
             fifelse(grepl("^Abi", type), "Abi", "Other")))]
g <- unique(df[, .(gene = unlist(strsplit(protein_in_syst, ","))),
               by = .(genome, cat)])
dg <- g[, .(defence_genes = .N), by = genome]
d <- merge(d, dg, by.x = "genome_id", by.y = "genome", all.x = TRUE)
d[is.na(defence_genes), defence_genes := 0L]
d[, defence := defence_genes / mb]

wc <- dcast(g[, .N, by = .(genome, cat)], genome ~ cat, value.var = "N", fill = 0)
d <- merge(d, wc, by.x = "genome_id", by.y = "genome", all.x = TRUE)
for (cc in c("CRISPR-Cas", "RM", "Abi", "Other")) {
  if (!cc %in% names(d)) d[[cc]] <- 0L
  d[is.na(get(cc)), (cc) := 0L]
}

# anti-defence
ad <- fread(file.path(P2, "anti_bakta_systems.tsv"))
adc <- ad[, .(adf_sys = .N), by = genome_id]
d <- merge(d, adc, by = "genome_id", all.x = TRUE)
d[is.na(adf_sys), adf_sys := 0L]
d[, adf := adf_sys / mb]

d[, `:=`(logn50 = log10(N50), sp = factor(species_cluster))]

say("")
say("-- medians per Mb, Bakta against the Prokka-based values --")
say("  transposase   %.2f   (was 6.59)", median(d$internal_IS))
say("  integrase     %.2f   (was 2.96)", median(d$integrase_per_Mb))
say("  prophage      %.2f   (unchanged, %.2f before)",
    median(d$external_prophage), median(old$external_prophage))
say("  ICE           %.3f   (was %.3f)",
    median(d$external_ICE), median(old$external_ICE))
say("  defence genes %.2f   (was %.2f)", median(d$defence), median(old$defence))
say("  anti-defence  %.2f", median(d$adf))
say("")
say("-- detection rates --")
say("  ICE carried by %.0f%% of strains (was 26%% on the Prokka proteins)",
    100 * mean(d$ice_sys > 0))
say("  anti-defence in %.0f%% (was 60%%), %.2f per genome (was 1.28)",
    100 * mean(d$adf_sys > 0), mean(d$adf_sys))
say("  defence systems %d total (was 20,521)", nrow(df))

## ------------------------------------------------- 2. the three relations ----
hr("2. the three relations")
say("within species, adjusted for genome size, completeness and log10 N50")
say("")

fit <- function(y, x) {
  f <- suppressMessages(suppressWarnings(
    lmer(get(y) ~ get(x) + mb + completeness + logn50 + (1 | sp), data = d)))
  co <- summary(f)$coefficients
  r <- grep("^get\\(x\\)", rownames(co))[1]
  data.table(outcome = y, exposure = x,
             beta = co[r, "Estimate"], se = co[r, "Std. Error"],
             p = co[r, "Pr(>|t|)"])
}
MEAS <- c("internal_IS", "external_prophage", "external_ICE")
res <- rbindlist(c(
  lapply(MEAS, function(m) fit(m, "defence")),
  lapply(MEAS, function(m) fit(m, "adf"))))
res[, p_adj := p.adjust(p, "BH")]
print(res[, .(outcome, exposure, beta = round(beta, 4),
              se = round(se, 4), p_adj = signif(p_adj, 2))])

say("")
say("Prokka-based values for comparison:")
say("  IS ~ defence        +0.1317 (p 0.0003)")
say("  prophage ~ defence  -0.0066 (p 0.088)")
say("  ICE ~ defence       +0.0029 (p 0.092)")
say("  IS ~ adf            -0.2860 (p 0.267)")
say("  prophage ~ adf      +0.1724 (p 2.1e-10)")
say("  ICE ~ adf           +0.1595 (p 5.9e-42)")

## ----------------------------------------------- 3. the interaction test ----
hr("3. primary decision: interaction")
long <- melt(d[, c("genome_id", "sp", "defence", "mb", "completeness",
                   "logn50", MEAS), with = FALSE],
             id.vars = c("genome_id", "sp", "defence", "mb", "completeness",
                         "logn50"),
             variable.name = "measure", value.name = "density")
long[, class := factor(fifelse(grepl("^internal", measure),
                               "internal", "external"),
                       levels = c("internal", "external"))]
long[, y := scale(density)[, 1], by = measure]

fi <- suppressMessages(suppressWarnings(
  lmer(y ~ defence * class + mb + completeness + logn50 +
         (1 | sp) + (1 | genome_id), data = long)))
co <- summary(fi)$coefficients
ix <- grep("defence:class", rownames(co), value = TRUE)[1]
b_in <- co["defence", "Estimate"]
b_ex <- b_in + co[ix, "Estimate"]
say("internal slope  %+.4f   (was +0.0458)", b_in)
say("external slope  %+.4f   (was -0.0114)", b_ex)
say("interaction p   %.3g    (was 1.43e-15)", co[ix, "Pr(>|t|)"])
say("")
if (co[ix, "Pr(>|t|)"] < 0.05 && abs(b_ex) > abs(b_in)) {
  say("-> HYPOTHESIS SUPPORTED")
} else if (co[ix, "Pr(>|t|)"] < 0.05) {
  say("-> OPPOSITE TO THE PREDICTION, as before")
} else {
  say("-> the two classes are not distinguished")
}

## ------------------------------------------------- 4. defence vs anti ----
hr("4. defence against anti-defence")
f <- suppressMessages(suppressWarnings(
  lmer(adf ~ defence + mb + completeness + logn50 + (1 | sp), data = d)))
co <- summary(f)$coefficients
say("  beta %+.4f (se %.4f), p %.3g   (was +0.0008, p 0.80)",
    co["defence", "Estimate"], co["defence", "Std. Error"],
    co["defence", "Pr(>|t|)"])

## ------------------------------------------------------------ 5. save ----
hr("5. saving")
fwrite(d[, .(genome_id, species_cluster, species, N50, mb, completeness,
             cds, transposase, integrase, n_provirus, ice_sys,
             defence_genes, adf_sys,
             internal_IS, integrase_per_Mb, external_prophage, external_ICE,
             defence, adf,
             `CRISPR-Cas`, RM, Abi, Other)],
       file.path(FUN, "phase5_analysis_table_bakta.csv"))
fwrite(res, file.path(FUN, "phase5_separate_estimates_bakta.csv"))
say("written: phase5_analysis_table_bakta.csv")
say("         phase5_separate_estimates_bakta.csv")
say("")
say("the Prokka-based tables are left in place under their original names.")
