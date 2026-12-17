#!/usr/bin/env Rscript
# weekend_analyses.R
#
# Three of the four follow-up analyses the PI asked for. The fourth,
# accessory-genome plasticity, needs per-species pangenomes and is left for
# Monday: Panaroo expects Prokka-style GFF and Bakta's GFF3 may need conversion,
# which is not something to discover on a Friday evening.
#
#   A  Defense island to ICE physical proximity, with matched random regions
#   B  Species-specific effects and random-effects meta-analysis
#   C  Anti-defence localisation using an analysable genomic denominator
#
# All three run on tables that already exist. A is the slowest because of the
# permutation, so it goes last.
#
# usage: Rscript weekend_analyses.R
#   nohup or screen; expect two to four hours

suppressPackageStartupMessages({
  library(data.table); library(lme4); library(lmerTest)
})
set.seed(1)

ROOT <- path.expand("~/Analysis/CRISPRome")
P2   <- file.path(ROOT, "phase2")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
BK   <- "/kcgmSTO/userdata/bakta_run/bakta"
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n\n########## ", t, " ##########\n", sep = "")

d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
d[, `:=`(logn50 = log10(N50), sp = factor(species_cluster))]
say("strains %d, species %d", nrow(d), uniqueN(d$species_cluster))

## ==================================================================== B ====
hr("B. species-specific effects and meta-analysis")
say("Protocol 3. Does the pooled result come from a few taxa?")
say("Species with 10 or more strains; 20 or more flagged as high confidence.")
say("")

# random-effects meta-analysis by DerSimonian-Laird, so no extra package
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

per_species <- function(outcome, exposure, min_n = 10) {
  keep <- d[, .N, by = sp][N >= min_n, sp]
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

PAIRS <- list(
  c("internal_IS",       "defence"),
  c("external_ICE",      "defence"),
  c("external_prophage", "adf"),
  c("external_ICE",      "adf"))

meta_out <- rbindlist(lapply(PAIRS, function(p) {
  v <- per_species(p[1], p[2])
  if (is.null(v) || nrow(v) < 5) return(NULL)
  v <- v[is.finite(beta) & is.finite(se) & se > 0]
  m <- meta_dl(v$beta, v$se)
  # leave-one-out
  loo <- vapply(seq_len(nrow(v)), function(i)
    meta_dl(v$beta[-i], v$se[-i])$est, numeric(1))
  fwrite(v, file.path(FUN, sprintf("meta_species_%s_%s.csv", p[1], p[2])))
  data.table(outcome = p[1], exposure = p[2], species = m$k,
             pooled = m$est, lo = m$lo, hi = m$hi, p = m$p,
             I2 = m$I2, positive = v[beta > 0, .N],
             loo_min = min(loo), loo_max = max(loo))
}))
print(meta_out[, .(outcome, exposure, species,
                   pooled = round(pooled, 4),
                   CI = sprintf("%.3f to %.3f", lo, hi),
                   p = signif(p, 2), I2 = round(I2),
                   positive, loo = sprintf("%.3f to %.3f", loo_min, loo_max))])
say("")
say("I2 is the share of variation between species beyond sampling error.")
say("loo is the pooled estimate with each species dropped in turn; a wide")
say("range means one species is carrying the result.")
fwrite(meta_out, file.path(FUN, "meta_analysis_summary.csv"))

## ==================================================================== C ====
hr("C. anti-defence localisation with a genomic denominator")
say("Protocol 4. Density per analysable Mb inside and outside elements,")
say("rather than a share of genes.")
say("")

adl <- fread(file.path(FUN, "bakta_adf_location.csv"))
pv  <- fread(file.path(P2, "prophage_intervals.tsv"))[
       , .(genome_id, contig, start, end, kind = "prophage")]
ice_sys <- fread(file.path(P2, "conjscan_bakta_systems.tsv"))[wholeness >= 0.7]


# ICE spans were computed inside the location script but never saved, so they
# are rebuilt here: first to last gene of each system that passed the wholeness
# filter, mapped onto the Bakta coordinates.
say("rebuilding ICE spans from the CONJScan solutions")
posf <- file.path(FUN, "bakta_cds_positions.csv")
if (file.exists(posf)) {
  pos0 <- fread(posf, showProgress = FALSE)
} else {
  pos0 <- rbindlist(lapply(d$genome_id, function(g) {
    f <- file.path(BK, g, paste0(g, ".tsv"))
    if (!file.exists(f)) return(NULL)
    b <- fread(f, skip = "#Sequence", sep = "\t", quote = "", header = TRUE)
    setnames(b, 1:9, c("seqid", "type", "start", "stop", "strand",
                       "locus", "gene", "product", "dbxrefs"))
    b[tolower(type) == "cds", .(genome_id = g, contig = seqid, start,
                                end = stop, locus)]
  }))
  fwrite(pos0, posf)
}
ice <- rbindlist(lapply(unique(ice_sys$genome_id), function(g) {
  f <- file.path(P2, "conjscan_bakta", g, "best_solution.tsv")
  if (!file.exists(f)) return(NULL)
  ln <- readLines(f, warn = FALSE)
  ln <- ln[!startsWith(ln, "#") & nzchar(ln)]
  if (length(ln) < 2) return(NULL)
  b <- fread(text = paste(ln, collapse = "\n"), sep = "\t", quote = "",
             header = TRUE, fill = TRUE)
  if (!"hit_id" %in% names(b)) return(NULL)
  b <- b[sys_id %in% ice_sys[genome_id == g, sys_id]]
  if (!nrow(b)) return(NULL)
  m <- merge(b[, .(sys_id, locus = hit_id)],
             pos0[genome_id == g, .(locus, contig, start, end)], by = "locus")
  if (!nrow(m)) return(NULL)
  m[, .(start = min(start), end = max(end)), by = .(sys_id, contig)][
    , .(genome_id = g, contig, start, end)]
}))
# capped at 100 kb, as elsewhere: spans built from the first to the last
# CONJScan gene overshoot when a system's genes are scattered across a contig
ICE_MAX <- 100000
n0 <- nrow(ice)
ice <- ice[(end - start) <= ICE_MAX]
say("  ICE spans %d in %d genomes (capped at %.0f kb, %d of %d kept)",
    nrow(ice), uniqueN(ice$genome_id), ICE_MAX / 1e3, nrow(ice), n0)
fwrite(ice, file.path(FUN, "bakta_ice_intervals.csv"))
el <- rbind(pv, ice[, .(genome_id, contig, start, end, kind = "ICE")])

# analysable bp: contigs that carry at least one element
clen <- pos0[, .(len = max(end)), by = .(genome_id, contig)]
ok <- unique(el[, .(genome_id, contig)])
ana <- merge(clen, ok, by = c("genome_id", "contig"))
inside_bp <- el[, .(inside = sum(end - start)), by = genome_id]
tot_bp    <- ana[, .(total = sum(len)), by = genome_id]
bp <- merge(tot_bp, inside_bp, by = "genome_id", all.x = TRUE)
bp[is.na(inside), inside := 0]
bp[, outside := pmax(0, total - inside)]

cnt <- adl[ok == TRUE, .(n_in = sum(inside), n_out = sum(!inside)),
           by = genome_id]
z <- merge(bp, cnt, by = "genome_id")
z <- z[inside > 0 & outside > 0]
z[, `:=`(dens_in = n_in / (inside / 1e6), dens_out = n_out / (outside / 1e6))]

say("genomes with both inside and outside analysable sequence: %d", nrow(z))
say("  anti-defence per Mb inside elements   %.2f", z[, sum(n_in) / sum(inside / 1e6)])
say("  anti-defence per Mb outside elements  %.2f", z[, sum(n_out) / sum(outside / 1e6)])
say("  ratio %.1fx", (z[, sum(n_in) / sum(inside / 1e6)]) /
                     (z[, sum(n_out) / sum(outside / 1e6)]))

# paired test within genome
say("")
say("paired within genome, Wilcoxon on the per-genome densities")
w <- wilcox.test(z$dens_in, z$dens_out, paired = TRUE)
say("  V = %.0f, p = %.3g", w$statistic, w$p.value)
fwrite(z, file.path(FUN, "adf_density_by_region.csv"))

## ==================================================================== A ====
hr("A. defence island to ICE proximity, permutation")
say("Protocol 2. Only contigs carrying both an island and an ICE are")
say("measurable; different contigs are unresolved, not distant.")
say("")

df <- fread(file.path(P2, "defence_bakta_systems.tsv"))
dfg <- unique(df[, .(genome_id = genome, sys_id,
                     locus = unlist(strsplit(protein_in_syst, ","))),
                 by = seq_len(nrow(df))])[, seq_len := NULL]
dfg <- merge(dfg, pos0, by = c("genome_id", "locus"))
sysp <- dfg[, .(start = min(start), end = max(end)),
            by = .(genome_id, contig, sys_id)]

GAP <- 10000
setorder(sysp, genome_id, contig, start)
sysp[, prev_end := shift(end), by = .(genome_id, contig)]
sysp[, newgrp := is.na(prev_end) | (start - prev_end) > GAP]
sysp[, grp := cumsum(newgrp), by = .(genome_id, contig)]
isl <- sysp[, .(n_sys = .N, start = min(start), end = max(end)),
            by = .(genome_id, contig, grp)][n_sys >= 3]
say("islands (3+ systems within 10 kb) %d in %d genomes",
    nrow(isl), uniqueN(isl$genome_id))

meas <- merge(isl, unique(ice[, .(genome_id, contig, has = TRUE)]),
              by = c("genome_id", "contig"))
say("islands on a contig that also carries an ICE: %d", nrow(meas))

if (nrow(meas) >= 20) {
  nearest <- function(x, e) {
    vapply(seq_len(nrow(x)), function(i) {
      cand <- e[genome_id == x$genome_id[i] & contig == x$contig[i]]
      if (!nrow(cand)) return(NA_real_)
      min(pmax(0, pmax(cand$start - x$end[i], x$start[i] - cand$end)))
    }, numeric(1))
  }
  meas[, d_obs := nearest(meas, ice)]
  meas <- merge(meas, clen, by = c("genome_id", "contig"))
  meas[, ilen := end - start]

  NPERM <- 2000
  say("permuting %d times, matched length on the same contig", NPERM)
  perm <- vapply(seq_len(nrow(meas)), function(i) {
    r <- meas[i]
    if (r$len <= r$ilen) return(rep(NA_real_, 4))
    cand <- ice[genome_id == r$genome_id & contig == r$contig]
    st <- sample.int(as.integer(r$len - r$ilen), NPERM, replace = TRUE)
    en <- st + r$ilen
    dd <- vapply(seq_len(NPERM), function(j)
      min(pmax(0, pmax(cand$start - en[j], st[j] - cand$end))), numeric(1))
    c(mean(dd == 0), mean(dd <= 10000), mean(dd <= 50000), median(dd))
  }, numeric(4))

  for (k in c(0, 10000, 50000)) {
    obs <- mean(meas$d_obs <= k, na.rm = TRUE)
    exp <- mean(perm[if (k == 0) 1 else if (k == 10000) 2 else 3, ], na.rm = TRUE)
    say("  within %3.0f kb: observed %.1f%%, expected %.1f%%, %.2fx",
        k / 1000, 100 * obs, 100 * exp, obs / exp)
  }
  say("  median distance: observed %.1f kb, expected %.1f kb",
      median(meas$d_obs, na.rm = TRUE) / 1e3,
      mean(perm[4, ], na.rm = TRUE) / 1e3)
  fwrite(meas, file.path(FUN, "island_ice_distance.csv"))
} else {
  say("  too few measurable islands for a permutation test")
}

hr("done")
say("written to %s:", FUN)
say("  meta_analysis_summary.csv, meta_species_*.csv")
say("  adf_density_by_region.csv")
say("  island_ice_distance.csv")
say("")
say("still to do on Monday: accessory-genome plasticity (Protocol 1).")
