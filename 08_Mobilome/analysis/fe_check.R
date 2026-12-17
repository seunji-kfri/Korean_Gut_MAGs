#!/usr/bin/env Rscript
# fe_check.R
#
# Is the "within species" association really within species?
#
# Every relation in the paper is fitted as lmer(y ~ x + covariates + (1 | sp)).
# A random species intercept does not remove between-species variation; the
# slope it returns mixes within- and between-species information. Two relations
# that are significant in that model (defence ~ IS, islands ~ ICE) did not hold
# up in the species-by-species meta-analysis, which is purely within species.
# This checks whether the pooled signal carries a between-species component.
#
# Three fits per relation, same covariates (genome size, completeness, log10 N50)
#   RE   lmer, (1 | sp)                           the model used in the paper
#   FE   lm, factor(sp)                           within species only
#   MD   lmer, x_within + x_species_mean + (1|sp) Mundlak: the two slopes apart
# If FE and the Mundlak within slope agree with RE, the paper's wording holds.
# If the between slope is large and the within slope small, the pooled result
# comes partly from differences between species.
#
# BH families follow the paper: the six defence / anti-defense tests, and the
# four island tests.
#
# output: function_204/fe_check_bakta.csv
# usage:  Rscript fe_check.R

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
say("strains %d, species %d", nrow(d), uniqueN(d$sp))

COV <- "mb + completeness + logn50"
fit3 <- function(y, x) {
  dd <- copy(d)
  dd[, `:=`(xm = mean(get(x))), by = sp]
  dd[, xw := get(x) - xm]

  re <- suppressMessages(suppressWarnings(lmer(
    as.formula(sprintf("%s ~ %s + %s + (1 | sp)", y, x, COV)), data = dd)))
  fe <- lm(as.formula(sprintf("%s ~ %s + %s + sp", y, x, COV)), data = dd)
  md <- suppressMessages(suppressWarnings(lmer(
    as.formula(sprintf("%s ~ xw + xm + %s + (1 | sp)", y, COV)), data = dd)))

  cr <- summary(re)$coefficients; cf <- summary(fe)$coefficients
  cm <- summary(md)$coefficients
  data.table(outcome = y, exposure = x,
             re_beta = cr[x, 1], re_se = cr[x, 2], re_p = cr[x, 5],
             fe_beta = cf[x, 1], fe_se = cf[x, 2], fe_p = cf[x, 4],
             within_beta = cm["xw", 1], within_p = cm["xw", 5],
             between_beta = cm["xm", 1], between_p = cm["xm", 5])
}

## ---------------------------------------------------------------- fits ----
hr("fits")
MEAS <- c("internal_IS", "external_prophage", "external_ICE")
famA <- rbindlist(c(lapply(MEAS, function(y) fit3(y, "defence")),
                    lapply(MEAS, function(y) fit3(y, "adf"))))
famA[, family := "defence / anti-defense (6)"]
famB <- rbindlist(lapply(c(MEAS, "adf"), function(y) fit3(y, "isl")))
famB[, family := "islands (4)"]
solo <- fit3("adf", "defence"); solo[, family := "single test"]

res <- rbind(famA, famB, solo)
res[, `:=`(re_padj = p.adjust(re_p, "BH"), fe_padj = p.adjust(fe_p, "BH")),
    by = family]

## --------------------------------------------------------------- check ----
hr("check: RE reproduces the paper")
ref <- data.table(outcome = c("internal_IS", "external_ICE", "external_ICE"),
                  exposure = c("defence", "adf", "isl"),
                  logged = c(0.1520, 0.1720, 0.0626))
chk <- merge(ref, res[, .(outcome, exposure, re_beta)], by = c("outcome", "exposure"))
print(chk[, .(outcome, exposure, logged, re_beta = round(re_beta, 4))])
ok <- all(abs(chk$logged - chk$re_beta) < 5e-4)
say("-> %s", if (ok) "reproduced" else "DOES NOT REPRODUCE")
if (!ok) stop("random-intercept fits differ from the paper")

## ------------------------------------------------------------- results ----
hr("random intercept against fixed effects")
print(res[, .(family, outcome, exposure,
              RE = sprintf("%+.4f (%.2g)", re_beta, re_padj),
              FE = sprintf("%+.4f (%.2g)", fe_beta, fe_padj),
              FE_over_RE = round(fe_beta / re_beta, 2))])
say("")
say("values are beta (BH-adjusted p within family); FE_over_RE near 1 means the")
say("random-intercept slope is essentially a within-species slope")

hr("Mundlak: within and between slopes")
print(res[, .(outcome, exposure,
              within = sprintf("%+.4f (p %.2g)", within_beta, within_p),
              between = sprintf("%+.4f (p %.2g)", between_beta, between_p))])
say("")
say("a between slope much larger than the within slope, with the within slope")
say("near zero, means the pooled signal comes from differences between species")

fwrite(res, file.path(FUN, "fe_check_bakta.csv"))
say("")
say("written: fe_check_bakta.csv")
