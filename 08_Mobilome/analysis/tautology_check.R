#!/usr/bin/env Rscript
# tautology_check.R
#
# Is the anti-defence to ICE association just cargo counting?
#
# Anti-defence genes are enriched 5.8-fold inside prophage and ICE regions, and
# anti-defence burden tracks ICE burden in most species with enough strains to
# fit (40 of 49 once Actinomycetota is excluded; see section 5). Those two facts sit
# uneasily together: if a genome's anti-defence genes are largely carried by its
# ICEs, then counting more ICEs necessarily counts more anti-defence, and the
# association says nothing beyond the enrichment already reported.
#
# The test is to remove every anti-defence hit that falls inside a detected ICE
# boundary and redo the association on what remains. Both the numerator and the
# denominator change: the burden is recomputed over analysable sequence with the
# ICE regions subtracted, so a genome is not penalised for the sequence that was
# removed.
#
# Either outcome is usable. If the positive-species proportion holds up, cargo
# counting does not explain the association. If it collapses, ICEs are the main
# reservoir of anti-defence in these genomes, which is a finding of its own.
#
# The same covariates and species structure as the original model, so the two
# are directly comparable.
#
# usage: Rscript tautology_check.R

suppressPackageStartupMessages({
  library(data.table); library(lme4); library(lmerTest)
})
set.seed(1)

ROOT <- path.expand("~/Analysis/CRISPRome")
P2   <- file.path(ROOT, "phase2")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ------------------------------------------------------------- 1. input ----
hr("1. input")
d   <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
adl <- fread(file.path(FUN, "bakta_adf_location.csv"))
ice <- fread(file.path(FUN, "bakta_ice_intervals.csv"))
# An ICE is 20-100 kb. The spans here are the first to the last CONJScan gene of
# a system, which overshoots when a system's genes are scattered across a
# contig: 6.6% came out above 100 kb and 4% above 200 kb, up to 1.6 Mb. Those
# are not elements. Capping at 100 kb drops 6.6% of the spans and leaves the
# median at 14.5 kb.
ICE_MAX <- 100000
n_before <- nrow(ice)
ice <- ice[(end - start) <= ICE_MAX]
say("ICE spans capped at %.0f kb: %d of %d kept (%.1f%%)",
    ICE_MAX / 1e3, nrow(ice), n_before, 100 * nrow(ice) / n_before)
pos <- fread(file.path(FUN, "bakta_cds_positions.csv"))
d[, `:=`(logn50 = log10(N50), sp = factor(species_cluster))]
say("strains %d, species %d", nrow(d), uniqueN(d$species_cluster))

# 2026-12-06. species 별 적합에서 Actinomycetota 를 뺀다. 그 門에서 제4형 분비 기구가
# 한 건도 검출되지 않아, 남는 신호는 relaxase 몇 건뿐이고 그것을 접합 보유량이라고
# 부를 수 없다. 125_fig5_inputs.R 과 meta_islands.R 과 같은 규칙이다.
#
# 4절의 pooled lmer 에는 걸지 않는다. 거기는 123_mundlak.R 과 같은 성격의 통합
# 추정치이고, 주 집합 1,909 strains 를 유지하기로 했다. 규칙은 한 줄이다.
# pooled 는 주 집합, species 별은 제외. 5절 출력만 Fig. 6e 로 간다.
tax <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[
  is_species_representative == TRUE, .(species_cluster, phylum)]
DROP_PHYLUM_FOR_ICE <- "Actinomycetota"
say("anti-defence genes located %d", nrow(adl))
say("ICE intervals %d in %d genomes", nrow(ice), uniqueN(ice$genome_id))

## --------------------------------------------- 2. remove the ICE-internal ----
hr("2. removing anti-defence hits inside ICE boundaries")

# bakta_adf_location.csv was built against the uncapped spans, so the overlap
# is recomputed here against the capped ones.
setkey(ice, genome_id, contig, start, end)
adl2 <- merge(adl, pos[, .(genome_id, locus, g_start = start, g_end = end)],
              by = c("genome_id", "locus"), all.x = TRUE)
adl2 <- adl2[!is.na(g_start)]
adl2[, `:=`(s2 = g_start, e2 = g_end)]
ov <- foverlaps(adl2, ice, by.x = c("genome_id", "contig", "s2", "e2"),
                type = "any", nomatch = NA)
hit_ice <- unique(ov[!is.na(start), .(genome_id, locus)])
adl2[, in_ice_capped := paste(genome_id, locus) %in%
       hit_ice[, paste(genome_id, locus)]]

in_ice <- adl2[in_ice_capped == TRUE, .N]
in_pv  <- adl2[in_ice_capped == FALSE & inside == TRUE & kind == "prophage", .N]
say("hits inside an ICE       %d", in_ice)
say("hits inside a prophage   %d", in_pv)
say("hits elsewhere           %d",
    adl2[in_ice_capped == FALSE & (inside == FALSE | is.na(inside)), .N])

keep <- adl2[in_ice_capped == FALSE]
say("")
say("kept for the reduced model: %d of %d (%.1f%%)",
    nrow(keep), nrow(adl2), 100 * nrow(keep) / nrow(adl2))

## -------------------------------------------- 3. recompute the denominator ----
hr("3. recomputing burden over ICE-subtracted sequence")
say("the ICE sequence is removed from the denominator as well, so a genome is")
say("not penalised for the length that was taken out.")
say("")

# total sequence per genome, and how much of it is ICE
tot <- pos[, .(total_bp = max(end)), by = .(genome_id, contig)][
       , .(total_bp = sum(total_bp)), by = genome_id]
ice_bp <- ice[, .(ice_bp = sum(end - start)), by = genome_id]
den <- merge(tot, ice_bp, by = "genome_id", all.x = TRUE)
den[is.na(ice_bp), ice_bp := 0]
den[, free_mb := pmax(0.1, (total_bp - ice_bp) / 1e6)]

cnt_all  <- adl2[, .(n_all = .N), by = genome_id]
cnt_free <- keep[, .(n_free = .N), by = genome_id]
z <- Reduce(function(a, b) merge(a, b, by = "genome_id", all.x = TRUE),
            list(d, den[, .(genome_id, free_mb, ice_bp)], cnt_all, cnt_free))
z[is.na(n_all), n_all := 0L][is.na(n_free), n_free := 0L]
z[, `:=`(adf_all = n_all / mb, adf_free = n_free / free_mb)]

say("anti-defence per Mb: all %.3f, ICE-external only %.3f",
    median(z$adf_all), median(z$adf_free))
say("among the %d genomes that carry a capped ICE:", z[ice_bp > 0, .N])
say("  sequence removed, median %.1f kb (%.1f%% of the genome)",
    z[ice_bp > 0, median(ice_bp)] / 1e3,
    100 * z[ice_bp > 0, median(ice_bp / (mb * 1e6))])

## ------------------------------------------------- 4. the pooled models ----
hr("4. pooled within-species model, before and after")
fitp <- function(exposure) {
  f <- suppressMessages(suppressWarnings(
    lmer(external_ICE ~ get(exposure) + mb + completeness + logn50 + (1 | sp),
         data = z)))
  co <- summary(f)$coefficients
  r <- grep("^get", rownames(co))[1]
  c(co[r, "Estimate"], co[r, "Std. Error"], co[r, "Pr(>|t|)"])
}
a <- fitp("adf_all")
b <- fitp("adf_free")
say("  all anti-defence        %+.4f (se %.4f), p %.3g", a[1], a[2], a[3])
say("  ICE-external only       %+.4f (se %.4f), p %.3g", b[1], b[2], b[3])
say("  change %+.0f%%", 100 * (b[1] / a[1] - 1))

## ------------------------------------------------- 5. species by species ----
hr("5. species-level effects, before and after")
say("standardised within each species so the two are comparable.")
say("")

meta_dl <- function(bb, se) {
  w <- 1 / se^2
  fixed <- sum(w * bb) / sum(w)
  Q <- sum(w * (bb - fixed)^2); k <- length(bb)
  C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (se^2 + tau2)
  est <- sum(wr * bb) / sum(wr); sem <- sqrt(1 / sum(wr))
  list(est = est, lo = est - 1.96 * sem, hi = est + 1.96 * sem,
       p = 2 * pnorm(-abs(est / sem)),
       I2 = max(0, 100 * (Q - (k - 1)) / Q), k = k)
}

per_sp <- function(exposure, drop_phylum = DROP_PHYLUM_FOR_ICE) {
  keepsp <- z[, .N, by = sp][N >= 10, sp]
  if (!is.null(drop_phylum)) {
    outsp <- tax[phylum %in% drop_phylum, species_cluster]
    n0 <- length(keepsp)
    keepsp <- keepsp[!as.character(keepsp) %in% outsp]
    say("  %s 제외: %d 종에서 %d 종으로",
        paste(drop_phylum, collapse = ", "), n0, length(keepsp))
  }
  rbindlist(lapply(keepsp, function(s) {
    x <- z[sp == s]
    if (uniqueN(x[[exposure]]) < 3) return(NULL)
    x[, `:=`(ex = scale(get(exposure))[, 1], y = scale(external_ICE)[, 1])]
    if (any(!is.finite(x$ex)) || any(!is.finite(x$y))) return(NULL)
    f <- tryCatch(lm(y ~ ex + mb + completeness + logn50, data = x),
                  error = function(e) NULL)
    if (is.null(f) || !"ex" %in% rownames(summary(f)$coefficients)) return(NULL)
    co <- summary(f)$coefficients
    data.table(species_cluster = as.character(s), n = nrow(x),
               beta = co["ex", 1], se = co["ex", 2], p = co["ex", 4])
  }))
}

res <- list(all = per_sp("adf_all"), free = per_sp("adf_free"))
out <- rbindlist(lapply(names(res), function(nm) {
  v <- res[[nm]][is.finite(beta) & is.finite(se) & se > 0]
  m <- meta_dl(v$beta, v$se)
  data.table(model = nm, species = m$k,
             positive = v[beta > 0, .N],
             sig_pos = v[p < 0.05 & beta > 0, .N],
             sig_neg = v[p < 0.05 & beta < 0, .N],
             pooled = m$est, lo = m$lo, hi = m$hi, p = m$p, I2 = m$I2)
}))
print(out[, .(model, species, positive,
              pct_pos = round(100 * positive / species),
              sig_pos, sig_neg,
              pooled = round(pooled, 3),
              CI = sprintf("%.3f to %.3f", lo, hi),
              p = signif(p, 2), I2 = round(I2))])

say("")
# 2026-12-06. 비교 기준을 제외 규칙이 같은 값으로 바꿨다. 위 두 줄이 같은 門 제외를
# 쓰므로, 집합이 다른 Mundlak 주 집합 값(41/50, 20 유의)과 나란히 놓으면 변화량을
# 잘못 읽는다. 둘을 섞지 않는다.
say("the matched all-anti-defence model, same exclusion, gave 40 of 49 positive")
say("with 19 individually significant and none significantly negative.")
say("(the Mundlak pooled main set keeps all 1,909 strains: 41 of 50, 20 significant)")

## ------------------------------------------------------------ 6. verdict ----
hr("6. reading")
pa <- out[model == "all",  positive / species]
pf <- out[model == "free", positive / species]
say("positive species: all %.0f%%, ICE-external only %.0f%%",
    100 * pa, 100 * pf)
say("")
if (pf >= 0.7 && out[model == "free", p] < 0.05) {
  say("-> the association survives without the ICE-internal hits.")
  say("   cargo counting does not explain it.")
} else if (pf >= 0.55) {
  say("-> weakened but still leaning positive. ICEs carry much of the signal")
  say("   without accounting for all of it.")
} else {
  say("-> largely gone. ICEs are the main reservoir of anti-defence here,")
  say("   and the association is substantially cargo counting.")
}
say("")
say("either way this is reportable; the wording in the manuscript follows")
say("whichever holds.")

fwrite(res$all,  file.path(FUN, "tautology_species_all.csv"))
fwrite(res$free, file.path(FUN, "tautology_species_free.csv"))
fwrite(out,      file.path(FUN, "tautology_summary.csv"))
say("")
say("written: tautology_summary.csv, tautology_species_all.csv,")
say("         tautology_species_free.csv")
