#!/usr/bin/env Rscript
# meta_islands.R
#
# Species-level random-effects meta-analysis for defence island density against
# IS, prophage and ICE, done exactly as the other relations in
# weekend_analyses.R section B (per-species lm with genome size, completeness and
# log10 N50; species with >= 10 strains; DerSimonian-Laird).
#
# Why: R4 says defence islands lean to ICE (+0.057 SD) while IS and prophage sit
# near zero. The other relations were checked species by species; this one was
# not. Whether the island row can be written as ICE-specific depends on it.
#
# weekend_analyses.R is not rerun, because it also rewrites the ICE interval file
# and the density table.
#
# check built in: defence ~ IS is refitted with the same functions and must give
# the logged +0.065 with 31/61 positive.
#
# islands are sparse (30% carriage, at most 3 per genome), so many species have
# no within-species variation; the number of informative species is reported.
#
# output (function_204/)
#   meta_island_summary.csv
#   meta_species_<outcome>_isl.csv
#
# usage: Rscript meta_islands.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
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

# 2026-12-06. 접합 보유량을 쓰는 species 수준 모형에서 Actinomycetota 를 뺀다.
# 그 門에서 제4형 분비 기구가 한 건도 검출되지 않아, 남는 신호는 relaxase 몇 건뿐이고
# 그것을 접합 보유량이라고 부를 수 없다. 125_fig5_inputs.R 과 같은 규칙이다.
# external_ICE 에만 걸고 internal_IS, external_prophage 와 아래 검증은 건드리지 않는다.
tax <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[
  is_species_representative == TRUE, .(species_cluster, phylum)]
DROP_PHYLUM_FOR_ICE <- "Actinomycetota"

## ------------------------------------ functions from weekend_analyses.R ----
meta_dl <- function(b, se) {
  w <- 1 / se^2
  fixed <- sum(w * b) / sum(w)
  Q <- sum(w * (b - fixed)^2)
  k <- length(b)
  C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (se^2 + tau2)
  est <- sum(wr * b) / sum(wr)
  sem <- sqrt(1 / sum(wr))
  I2 <- max(0, 100 * (Q - (k - 1)) / Q)
  list(est = est, se = sem, lo = est - 1.96 * sem, hi = est + 1.96 * sem,
       p = 2 * pnorm(-abs(est / sem)), I2 = I2, tau2 = tau2, k = k)
}

per_species <- function(outcome, exposure, min_n = 10, drop_phylum = NULL) {
  keep <- d[, .N, by = sp][N >= min_n, sp]
  if (!is.null(drop_phylum)) {
    out <- tax[phylum %in% drop_phylum, species_cluster]
    n0 <- length(keep)
    keep <- keep[!as.character(keep) %in% out]
    say("  %s 제외: %d 종에서 %d 종으로",
        paste(drop_phylum, collapse = ", "), n0, length(keep))
  }
  rbindlist(lapply(keep, function(s) {
    x <- d[sp == s]
    if (uniqueN(x[[exposure]]) < 3) return(NULL)
    f <- tryCatch(lm(as.formula(sprintf(
      "%s ~ %s + mb + completeness + logn50", outcome, exposure)), data = x),
      error = function(e) NULL)
    if (is.null(f)) return(NULL)
    co <- summary(f)$coefficients
    if (!exposure %in% rownames(co)) return(NULL)
    data.table(species_cluster = as.character(s), n = nrow(x),
               beta = co[exposure, 1], se = co[exposure, 2],
               p = co[exposure, 4])
  }))
}

run_pair <- function(outcome, exposure, drop_phylum = NULL) {
  v <- per_species(outcome, exposure, drop_phylum = drop_phylum)
  if (is.null(v) || nrow(v) < 5) return(NULL)
  v <- v[is.finite(beta) & is.finite(se) & se > 0]
  m <- meta_dl(v$beta, v$se)
  loo <- vapply(seq_len(nrow(v)), function(i)
    meta_dl(v$beta[-i], v$se[-i])$est, numeric(1))
  list(v = v, row = data.table(
    outcome = outcome, exposure = exposure, species = m$k,
    pooled = m$est, lo = m$lo, hi = m$hi, p = m$p, I2 = m$I2,
    positive = v[beta > 0, .N],
    sig_pos = v[p < 0.05 & beta > 0, .N], sig_neg = v[p < 0.05 & beta < 0, .N],
    loo_min = min(loo), loo_max = max(loo)))
}

## --------------------------------------------------------------- check ----
hr("check: defence ~ IS with the same functions")
chk <- run_pair("internal_IS", "defence")$row
say("pooled %+.3f, %d/%d positive, p %.2g   (logged +0.065, 31/61, p 0.18)",
    chk$pooled, chk$positive, chk$species, chk$p)
ok <- abs(chk$pooled - 0.065) < 0.001 && chk$positive == 31 && chk$species == 61
say("-> %s", if (ok) "reproduced" else "DOES NOT REPRODUCE")
if (!ok) stop("functions or data differ from weekend_analyses.R")

## -------------------------------------------------------------- islands ----
hr("island density, species level")
n10 <- d[, .N, by = sp][N >= 10, sp]
var_sp <- d[sp %in% n10, .(k = uniqueN(isl)), by = sp][k >= 3, .N]
say("species with >= 10 strains: %d; with island variation (>= 3 distinct values): %d",
    length(n10), var_sp)
say("")

OUT <- c("external_ICE", "internal_IS", "external_prophage")
res <- lapply(OUT, function(y) run_pair(
  y, "isl", drop_phylum = if (y == "external_ICE") DROP_PHYLUM_FOR_ICE))
names(res) <- OUT
for (y in OUT) if (!is.null(res[[y]]))
  fwrite(res[[y]]$v, file.path(FUN, sprintf("meta_species_%s_isl.csv", y)))
sm <- rbindlist(lapply(res, `[[`, "row"))

print(sm[, .(outcome, species, pooled = round(pooled, 4),
             CI = sprintf("%.4f to %.4f", lo, hi), p = signif(p, 2),
             I2 = round(I2), positive, sig_pos, sig_neg,
             loo = sprintf("%.4f to %.4f", loo_min, loo_max))])
say("")
# 2026-12-06. 비교 기준을 두 개 적는다. external_ICE ~ isl 이 이제 Actinomycetota 를
# 빼고 적합되므로, 짝이 맞는 비교 대상은 같은 규칙을 쓴 125_fig5_inputs.R 의 값이다.
# Mundlak 주 집합은 1,909 strains 를 그대로 쓰므로 집합이 다르다. 둘을 섞지 않는다.
say("for comparison, anti-defense ~ ICE")
say("  species level, same exclusion : +0.199, 40/49 positive   (125_fig5_inputs.R)")
say("  Mundlak pooled, full main set : +0.206, 41/50 positive, 20 individually significant")
say("coefficients are raw (per island per Mb), as in the pooled lmer")

fwrite(sm, file.path(FUN, "meta_island_summary.csv"))
say("")
say("written: meta_island_summary.csv, meta_species_*_isl.csv")
