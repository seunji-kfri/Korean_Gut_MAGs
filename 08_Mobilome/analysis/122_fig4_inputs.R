#!/usr/bin/env Rscript
# 122_fig4_inputs.R
#
# Values Fig 4 needs that no existing table holds.
#
# 1. Interaction test. bakta_recompute_all.R printed the two slopes and the
#    interaction p but no standard errors. The external slope is the sum of the
#    defence and defence:class coefficients, so its SE needs their covariance.
#    The model is refitted exactly as there and must reproduce +0.0284 / -0.0058.
#
# 2. Standardised coefficients for the nine cells of the grid. The raw
#    coefficients have different units (IS per Mb per defence gene per Mb, ICE per
#    Mb per island per Mb, ...), so they cannot share an axis. Here outcome and
#    exposure are both scaled to SD over the analysis set, with the same
#    covariates and species intercept. Scaling does not change p; the raw-model p
#    is printed beside it as a check.
#
# 3. Anti-defense against defense content. Previously only in a log and typed
#    into the figure script.
#
# output
#   function_204/fig4_interaction_bakta.csv
#   function_204/fig4_std_effects_bakta.csv
#   function_204/fig4_defadf_bakta.csv
#
# usage: Rscript 122_fig4_inputs.R

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

ROOT <- Sys.getenv("MAG_ROOT", unset = path.expand("~/Analysis/CRISPRome"))
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ---------------------------------------------------------------- data ----
hr("data")
d  <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
ic <- fread(file.path(FUN, "phase3_island_counts_bakta.csv"))[, .(genome_id, n_islands)]
d  <- merge(d, ic, by = "genome_id", all.x = TRUE)
if (anyNA(d$n_islands)) stop("island counts missing for some genomes")
d[, `:=`(logn50 = log10(N50), sp = factor(species_cluster), isl = n_islands / mb)]
say("genomes %d, species %d", nrow(d), uniqueN(d$sp))
MEAS <- c("internal_IS", "external_prophage", "external_ICE")

## ------------------------------------------------------ 1. interaction ----
hr("1. interaction, refitted as in bakta_recompute_all.R")
long <- melt(d[, c("genome_id", "sp", "defence", "mb", "completeness",
                   "logn50", MEAS), with = FALSE],
             id.vars = c("genome_id", "sp", "defence", "mb", "completeness", "logn50"),
             variable.name = "measure", value.name = "density")
long[, class := factor(fifelse(grepl("^internal", measure), "internal", "external"),
                       levels = c("internal", "external"))]
long[, y := scale(density)[, 1], by = measure]

fi <- suppressMessages(suppressWarnings(
  lmer(y ~ defence * class + mb + completeness + logn50 +
         (1 | sp) + (1 | genome_id), data = long)))
co <- summary(fi)$coefficients
V  <- as.matrix(vcov(fi))
ix <- grep("defence:class", rownames(co), value = TRUE)[1]

b_in  <- co["defence", "Estimate"]
se_in <- co["defence", "Std. Error"]
b_ex  <- b_in + co[ix, "Estimate"]
se_ex <- sqrt(V["defence", "defence"] + V[ix, ix] + 2 * V["defence", ix])
p_ix  <- co[ix, "Pr(>|t|)"]

ia <- data.table(
  class = c("internal", "external"),
  elements = c("IS", "prophage + ICE"),
  slope = c(b_in, b_ex), se = c(se_in, se_ex))
ia[, `:=`(lo = slope - 1.96 * se, hi = slope + 1.96 * se,
          p_slope = 2 * pnorm(-abs(slope / se)), p_interaction = p_ix)]
print(ia[, .(class, slope = round(slope, 4), se = round(se, 4),
             lo = round(lo, 4), hi = round(hi, 4), p_slope = signif(p_slope, 3))])
say("interaction p %.3g", p_ix)

ok <- abs(b_in - 0.0284) < 5e-4 && abs(b_ex + 0.0058) < 5e-4
say("-> slopes %s the logged +0.0284 / -0.0058", if (ok) "match" else "DO NOT MATCH")
if (!ok) stop("interaction model does not reproduce the logged values")

## --------------------------------------------- 2. standardised effects ----
hr("2. standardised coefficients, all nine cells")
EXPO <- c(defence = "defence gene content", isl = "defence islands",
          adf = "anti-defense genes")

fit2 <- function(y, x) {
  dd <- copy(d)
  dd[, ys := scale(get(y))[, 1]]
  dd[, xs := scale(get(x))[, 1]]
  fs <- suppressMessages(suppressWarnings(
    lmer(ys ~ xs + mb + completeness + logn50 + (1 | sp), data = dd)))
  fr <- suppressMessages(suppressWarnings(lmer(
    reformulate(c(x, "mb", "completeness", "logn50", "(1 | sp)"), response = y),
    data = dd)))
  cs <- summary(fs)$coefficients
  cr <- summary(fr)$coefficients
  data.table(outcome = y, exposure = x, exposure_label = EXPO[[x]],
             beta_raw = cr[x, "Estimate"], p_raw = cr[x, "Pr(>|t|)"],
             beta_std = cs["xs", "Estimate"], se_std = cs["xs", "Std. Error"],
             p_std = cs["xs", "Pr(>|t|)"])
}
st <- rbindlist(lapply(names(EXPO), function(x)
  rbindlist(lapply(MEAS, function(y) fit2(y, x)))))
st[, `:=`(lo_std = beta_std - 1.96 * se_std, hi_std = beta_std + 1.96 * se_std)]
print(st[, .(outcome, exposure, beta_raw = round(beta_raw, 4),
             beta_std = round(beta_std, 3), se_std = round(se_std, 3),
             p_raw = signif(p_raw, 3), p_std = signif(p_std, 3))])

dev <- max(abs(log10(st$p_raw) - log10(st$p_std)))
say("")
say("largest |log10 p| difference between raw and standardised fits: %.3f", dev)
say("-> %s", if (dev < 0.05) "p unchanged by scaling, as expected"
             else "CHECK: scaling changed p")

## ------------------------------------- 3. anti-defense against defense ----
hr("3. anti-defense against defense content")
fd <- suppressMessages(suppressWarnings(
  lmer(adf ~ defence + mb + completeness + logn50 + (1 | sp), data = d)))
cd <- summary(fd)$coefficients
da <- data.table(outcome = "adf", exposure = "defence",
                 beta = cd["defence", "Estimate"], se = cd["defence", "Std. Error"],
                 p = cd["defence", "Pr(>|t|)"])
say("adf ~ defence  %+.4f (se %.4f), p %.3g   (logged +0.0003, p 0.923)",
    da$beta, da$se, da$p)

# the same on the SD scale, so the null can be set against anti-defense ~ ICE
dd <- copy(d)
dd[, `:=`(ys = scale(adf)[, 1], xs = scale(defence)[, 1])]
fs <- suppressMessages(suppressWarnings(
  lmer(ys ~ xs + mb + completeness + logn50 + (1 | sp), data = dd)))
cs <- summary(fs)$coefficients
da[, `:=`(beta_std = cs["xs", "Estimate"], se_std = cs["xs", "Std. Error"])]
da[, `:=`(lo_std = beta_std - 1.96 * se_std, hi_std = beta_std + 1.96 * se_std)]
say("standardized   %+.3f SD (95%% CI %+.3f to %+.3f)", da$beta_std, da$lo_std, da$hi_std)
say("  for comparison, ICE ~ anti-defense is %+.3f SD",
    st[outcome == "external_ICE" & exposure == "adf", beta_std])

## ---------------------------------------------------------------- save ----
hr("saving")
fwrite(ia, file.path(FUN, "fig4_interaction_bakta.csv"))
fwrite(st, file.path(FUN, "fig4_std_effects_bakta.csv"))
fwrite(da, file.path(FUN, "fig4_defadf_bakta.csv"))
say("written: fig4_interaction_bakta.csv")
say("         fig4_std_effects_bakta.csv")
say("         fig4_defadf_bakta.csv")
