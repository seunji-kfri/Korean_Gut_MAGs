#!/usr/bin/env Rscript
# 132_fig2_inputs.R   (v1, 2026-09-29)
#
# Inputs for Fig 2 (mobilome and defensome landscape), on the analysis set of
# 1,909 strains and Bakta-based annotation. The old 98_fig2_mobilome.R and
# 99_fig3_defence.R used the 1,383 representatives and Prokka counts, and left
# prophages out; they are not reused.
#
# a, c  per-order summaries (orders with >= 20 analysis-set strains; the rest
#       pooled as "Other"): transposase and integrase per Mb, prophages per
#       genome, ICE carriage, carriage and density of four defense categories,
#       and carriage of anti-defense overall and of its two largest types
#       (2026-10-22). The two types are added because the single anti-defense
#       column hides that orders differ in which type they carry: carriage of
#       Anti-RM spans 0 to 73% and of Anti-CRISPR 0 to 58% across orders, and the
#       two do not move together. Anti-Thoeris and the rest are left out, with
#       106 genes or fewer each, too few to split by order
# b     IS families: top 18 named families and the unassigned share
# d     defense islands: category make-up of systems inside islands against all
#       systems. The island rule of phase3_defence_islands_bakta.R (3+ systems,
#       <= 10 kb apart, one contig) is reapplied to the Bakta positions; the run
#       stops unless it gives 663 islands
# e     share of variance between species, from lmer(y ~ 1 + (1 | species)).
#       2026-10-26: extended from seven measures to the twelve of panel a, plus
#       defense islands. Panel a reports the defense and anti-defense categories
#       as carriage, and the intraclass correlation of a binary measure is not on
#       the same scale as that of a count, so the categories enter here as counts.
#       The unit of a category is not always the unit of its parent and each label
#       states its own: the four defense categories are system counts, because
#       DefenseFinder calls systems, while the overall defense measure is a gene
#       count; the two anti-defense types are gene counts, because the location
#       file holds genes, while the overall measure is a system count. Parent and
#       category therefore must not be added together, and the labels are written
#       so that nobody tries
#
# checks: median transposase per Mb must be 11.13 (FINAL_NUMBERS); islands 663.
#
# output (function_204/)
#   fig2_order_summary.csv, fig2_is_top.csv, fig2_island_categories.csv,
#   fig2_variance_share.csv, fig2_summary.csv (numbers for FINAL_NUMBERS)
#
# usage: conda activate R44_env ; Rscript 132_fig2_inputs.R

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
P2   <- file.path(ROOT, "phase2")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ---------------------------------------------------------------- data ----
hr("data")
d   <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
tax <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[, .(genome_id, order, phylum)]
ic  <- fread(file.path(FUN, "phase3_island_counts_bakta.csv"))[, .(genome_id, n_islands)]
d <- Reduce(function(a, b) merge(a, b, by = "genome_id", all.x = TRUE), list(d, tax, ic))
if (anyNA(d$order) || anyNA(d$n_islands)) stop("missing order or island count")
d[, `:=`(tn_mb = transposase / mb, ig_mb = integrase / mb)]
say("strains %d, species %d, orders %d", nrow(d), uniqueN(d$species_cluster), uniqueN(d$order))

fn <- fread(file.path(FUN, "FINAL_NUMBERS.csv"))
tn_final <- as.numeric(fn[item == "transposase per Mb, median", value])
tn_here <- round(median(d$tn_mb), 2)
say("check: median transposase per Mb %.2f (FINAL_NUMBERS %.2f)", tn_here, tn_final)
if (abs(tn_here - tn_final) > 0.005) stop("transposase density differs from FINAL_NUMBERS")

## defense systems per strain and category, from the Bakta DefenseFinder table
df <- fread(file.path(P2, "defence_bakta_systems.tsv"))[genome %in% d$genome_id]
catf <- function(t) fifelse(t == "Cas", "CRISPR-Cas",
                    fifelse(t == "RM" | grepl("^RM_", t), "RM",
                    fifelse(grepl("^Abi", t), "Abi", "Other")))
df[, cat := catf(type)]
CATS <- c("RM", "CRISPR-Cas", "Abi", "Other")
dc <- dcast(df[, .N, by = .(genome_id = genome, cat)], genome_id ~ cat,
            value.var = "N", fill = 0)
for (k in CATS) if (!k %in% names(dc)) dc[, (k) := 0L]
setnames(dc, CATS, paste0("sys_", CATS))
d <- merge(d, dc, by = "genome_id", all.x = TRUE)
for (k in paste0("sys_", CATS)) d[is.na(get(k)), (k) := 0L]

## anti-defense types. Only the two largest are used: Anti-CRISPR (1,452 genes)
## and Anti-RM (817). The next is Anti-Thoeris with 106, which gives 0% in most
## orders. The location file holds every anti-defense gene, placeable or not.
ad <- fread(file.path(FUN, "bakta_adf_location.csv"))[genome_id %in% d$genome_id]
ADF <- c(Anti_RM = "adf_RM", Anti_CRISPR = "adf_CRISPR")
for (ty in names(ADF)) d[[ADF[[ty]]]] <- d$genome_id %in% ad[type == ty, genome_id]
c_loc <- 100 * mean(d$genome_id %in% ad$genome_id)
c_sys <- 100 * mean(d$adf_sys > 0)
say("check: anti-defense carriage %.1f%% (location file) vs %.1f%% (adf_sys)", c_loc, c_sys)
if (abs(c_loc - c_sys) > 0.5) stop("anti-defense carriage differs between the two sources")
say("Anti-RM %.1f%%, Anti-CRISPR %.1f%% of the analysis set",
    100 * mean(d$adf_RM), 100 * mean(d$adf_CRISPR))

## counts for the variance panel. See the header note on units.
for (k in CATS) d[[paste0("sysmb_", k)]] <- d[[paste0("sys_", k)]] / d$mb
adn <- dcast(ad[type %in% names(ADF), .N, by = .(genome_id, type)],
             genome_id ~ type, value.var = "N", fill = 0)
for (ty in names(ADF)) if (!ty %in% names(adn)) adn[, (ty) := 0L]
setnames(adn, names(ADF), paste0("adfn_", names(ADF)))
d <- merge(d, adn, by = "genome_id", all.x = TRUE)
for (ty in names(ADF)) {
  k <- paste0("adfn_", ty)
  d[is.na(get(k)), (k) := 0L]
}
## the gene counts must agree with the carriage flags built above, or the two
## are not reading the same file
for (ty in names(ADF)) {
  k <- paste0("adfn_", ty)
  if (!identical(d[[k]] > 0, d[[ADF[[ty]]]])) stop("gene count and carriage disagree for ", ty)
}
say("Anti-RM genes per genome, mean %.2f; Anti-CRISPR %.2f",
    mean(d$adfn_Anti_RM), mean(d$adfn_Anti_CRISPR))

## ------------------------------------------------------- a, c. by order ----
hr("a, c. per-order summaries")
big <- d[, .N, by = order][N >= 20, order]
d[, order_grp := fifelse(order %in% big, order, "Other")]
ORD <- d[, .N, by = order_grp][order(-N)][, order_grp]
ORD <- c(setdiff(ORD, "Other"), "Other")
say("orders with >= 20 strains: %d; pooled as Other: %d strains",
    length(big), d[order_grp == "Other", .N])

osum <- rbindlist(lapply(c(ORD, "All"), function(o) {
  x <- if (o == "All") d else d[order_grp == o]
  r <- data.table(order_grp = o, strains = nrow(x), species = uniqueN(x$species_cluster),
                  tn_mb = median(x$tn_mb), ig_mb = median(x$ig_mb),
                  prophage = mean(x$n_provirus), prophage_carriage = 100 * mean(x$n_provirus > 0),
                  ice_carriage = 100 * mean(x$ice_sys > 0),
                  adf_carriage = 100 * mean(x$adf_sys > 0),
                  adf_RM_carriage = 100 * mean(x$adf_RM),
                  adf_CRISPR_carriage = 100 * mean(x$adf_CRISPR),
                  defence_mb = median(x$defence))
  for (k in CATS) {
    v <- x[[paste0("sys_", k)]]
    r[, (paste0("carr_", k)) := 100 * mean(v > 0)]
    r[, (paste0("dens_", k)) := if (any(v > 0)) median(v[v > 0] / x$mb[v > 0]) else NA_real_]
  }
  r
}))
print(osum[, .(order_grp, strains, species, tn_mb = round(tn_mb, 1), ig_mb = round(ig_mb, 1),
               prophage = round(prophage, 2), ice = round(ice_carriage),
               defence_mb = round(defence_mb, 1), adf = round(adf_carriage),
               adf_RM = round(adf_RM_carriage), adf_Acr = round(adf_CRISPR_carriage))])
fwrite(osum, file.path(FUN, "fig2_order_summary.csv"))

## per-strain values for the order panels (violins / points)
fwrite(d[, c("genome_id", "species_cluster", "order_grp", "tn_mb", "ig_mb", "n_provirus",
             "ice_sys", "defence", paste0("sys_", CATS), paste0("sysmb_", CATS),
             "adf_sys", "adf_RM", "adf_CRISPR", "adfn_Anti_RM", "adfn_Anti_CRISPR",
             "n_islands", "mb"),
         with = FALSE],
       file.path(FUN, "fig2_strain_values.csv"))

## ---------------------------------------------------------- b. IS families ----
hr("b. IS families")
isf <- fread(file.path(FUN, "bakta_is_families.csv"))
named <- isf[family != "UNASSIGNED"][order(-genes)]
top <- named[1:18]
unas <- isf[family == "UNASSIGNED"]
share_top_named <- 100 * sum(top$genes) / sum(named$genes)
say("named families %d; top 18 hold %.1f%% of named genes; unassigned %.1f%% of all genes",
    nrow(named), share_top_named, unas$pct_gene)
isout <- rbind(top[, .(family, genes, carriage = pct_genome, per_carrier, group = "top 18")],
               unas[, .(family = "Unassigned", genes, carriage = pct_genome, per_carrier,
                        group = "unassigned")])
fwrite(isout, file.path(FUN, "fig2_is_top.csv"))

## ----------------------------------------------------- d. island make-up ----
hr("d. defense islands, category make-up")
pos <- fread(file.path(P2, "defence_positions_bakta.tsv"))[genome_id %in% d$genome_id]
setorder(pos, genome_id, contig, start)
pos[, prev_end := shift(end), by = .(genome_id, contig)]
pos[, grp := cumsum(is.na(prev_end) | (start - prev_end) > 10000), by = .(genome_id, contig)]
isl <- pos[, .(n_sys = .N), by = .(genome_id, contig, grp)][n_sys >= 3]
say("islands %d in %d genomes (phase3_defence_islands_bakta.R: 663 in 567)",
    nrow(isl), uniqueN(isl$genome_id))
if (nrow(isl) != 663) stop("island rule does not reproduce 663 islands")
pos <- merge(pos, isl[, .(genome_id, contig, grp, in_island = TRUE)],
             by = c("genome_id", "contig", "grp"), all.x = TRUE)
pos[is.na(in_island), in_island := FALSE]
icat <- pos[, .(all = .N, in_island = sum(in_island)), by = cat][
  , `:=`(pct_in_island = 100 * in_island / all,
         share_all = 100 * all / sum(all), share_island = 100 * in_island / sum(in_island))]
print(icat[order(-all), .(cat, all, in_island, pct_in_island = round(pct_in_island, 1),
                          share_all = round(share_all, 1), share_island = round(share_island, 1))])
fwrite(icat, file.path(FUN, "fig2_island_categories.csv"))

## ------------------------------------------------ e. variance between species ----
hr("e. share of variance between species")
# the order is that of panel a, with defense islands appended; panel a has no
# island column because Fig 2c carries the islands
VARS <- c(tn_mb = "Transposases per Mb", ig_mb = "Integrases per Mb",
          n_provirus = "Prophages per genome", ice_sys = "Conjugation systems per genome",
          defence = "Defense genes per Mb",
          sysmb_RM = "RM systems per Mb",
          `sysmb_CRISPR-Cas` = "CRISPR-Cas systems per Mb",
          sysmb_Abi = "Abi systems per Mb",
          sysmb_Other = "Other defense systems per Mb",
          adf_sys = "Anti-defense systems per genome",
          adfn_Anti_RM = "Anti-RM genes per genome",
          adfn_Anti_CRISPR = "Anti-CRISPR genes per genome",
          n_islands = "Defense islands per genome")
BLK <- setNames(c(rep("Mobile elements", 4),
                  rep("Defense and anti-defense", 9)), names(VARS))
if (!all(names(VARS) %in% names(d)))
  stop("missing columns: ", paste(setdiff(names(VARS), names(d)), collapse = ", "))
vs <- rbindlist(lapply(names(VARS), function(v) {
  # backticks: one column name carries a hyphen and would otherwise be read as
  # a subtraction inside the formula
  f <- suppressMessages(suppressWarnings(
    lmer(as.formula(sprintf("`%s` ~ 1 + (1 | species_cluster)", v)), data = d)))
  vc <- as.data.frame(VarCorr(f))
  vb <- vc$vcov[vc$grp == "species_cluster"]; vw <- vc$vcov[vc$grp == "Residual"]
  data.table(var = v, label = VARS[[v]], block = BLK[[v]], between = vb, within = vw,
             share_between = 100 * vb / (vb + vw))
}))
if (nrow(vs) != length(VARS)) stop("a measure did not fit")
print(vs[order(-share_between), .(label, share_between = round(share_between, 1))])
fwrite(vs, file.path(FUN, "fig2_variance_share.csv"))

## ------------------------------------------- e2. the same split by order ----
hr("e2. the same split inside each order")
# 2026-11-24. Panel a says orders differ; panel e pools every order into one
# share per measure. The two never meet. Fitting the same model **inside** each
# order joins them, and the answer turns out to depend on the measure: the
# transposase split is the same in every order while the anti-defense split is
# not. A three-level model (order / species / strain) was tried first and is not
# usable here: of the twenty orders most hold only one or two species of the
# analysis set, so the order and species levels are not separable and the
# variance collects at the order level. See check_variance_by_taxon.R.
MIN_SP <- 5L    # pre-specified before the fits. A between-species variance from
GOOD_SP <- 10L  # four species is not an estimate. Ten and above is well determined
ords <- d[, .(strains = .N, species = uniqueN(species_cluster)), by = order][order(-strains)]
say("orders %d, with at least %d species %d, with at least %d %d",
    nrow(ords), MIN_SP, ords[species >= MIN_SP, .N], GOOD_SP,
    ords[species >= GOOD_SP, .N])
say("those with at least %d species hold %d of %d species and %d of %d strains",
    MIN_SP, ords[species >= MIN_SP, sum(species)], uniqueN(d$species_cluster),
    ords[species >= MIN_SP, sum(strains)], nrow(d))

vo <- rbindlist(lapply(seq_len(nrow(ords)), function(i) {
  o <- ords$order[i]; x <- d[order == o]
  rbindlist(lapply(names(VARS), function(v) {
    base <- data.table(order = o, strains = ords$strains[i], species = ords$species[i],
                       measure = VARS[[v]], column = v, block = BLK[[v]],
                       order_median = as.double(median(x[[v]])))
    if (ords$species[i] < MIN_SP)
      return(cbind(base, between_sd = NA_real_, within_sd = NA_real_,
                   within_cv = NA_real_, share_between = NA_real_,
                   status = sprintf("not estimable: %d species, fewer than %d",
                                    ords$species[i], MIN_SP)))
    f <- tryCatch(suppressMessages(suppressWarnings(
      lmer(as.formula(sprintf("`%s` ~ 1 + (1 | species_cluster)", v)), data = x))),
      error = function(.) NULL)
    if (is.null(f))
      return(cbind(base, between_sd = NA_real_, within_sd = NA_real_,
                   within_cv = NA_real_, share_between = NA_real_,
                   status = "not estimable: model did not fit"))
    vc <- as.data.frame(VarCorr(f))
    vb <- vc$vcov[vc$grp == "species_cluster"]; vw <- vc$vcov[vc$grp == "Residual"]
    cbind(base,
          between_sd = sqrt(vb), within_sd = sqrt(vw),
          within_cv = if (base$order_median > 0) sqrt(vw) / base$order_median else NA_real_,
          share_between = if ((vb + vw) > 0) 100 * vb / (vb + vw) else NA_real_,
          status = if (vb <= .Machine$double.eps^0.5)
                     "boundary: no detectable between-species variance"
                   else if (ords$species[i] >= GOOD_SP) "estimated"
                   else sprintf("estimated, %d species only", ords$species[i]))
  }))
}))
if (nrow(vo) != nrow(ords) * length(VARS)) stop("an order x measure cell went missing")
say("")
say("between-species share (%%) in the orders that can be fitted")
okv <- vo[grepl("^estimated|^boundary", status)]
print(dcast(okv, measure ~ order, value.var = "share_between")[
      , lapply(.SD, function(z) if (is.numeric(z)) round(z) else z)])
say("")
say("cells estimated at zero between species: %d", vo[grepl("^boundary", status), .N])
if (vo[grepl("^boundary", status), .N])
  print(vo[grepl("^boundary", status), .(order, measure)])
fwrite(vo, file.path(FUN, "variance_by_order.csv"))

## ------------------------------------------------------ numbers for FINAL ----
hr("summary for FINAL_NUMBERS")
all <- osum[order_grp == "All"]
summ <- data.table(
  item = c("orders shown (>= 20 strains)", "IS families, named", "IS top 18 share of named genes (%)",
           "IS unassigned share of genes (%)", "defense systems in islands (%)",
           "Anti-RM carriage (%)", "Anti-CRISPR carriage (%)",
           paste0("variance between species (%): ", vs$var)),
  value = c(length(big), nrow(named), round(share_top_named, 1), round(unas$pct_gene, 1),
            round(100 * sum(pos$in_island) / nrow(pos), 1),
            round(all$adf_RM_carriage, 1), round(all$adf_CRISPR_carriage, 1),
            round(vs$share_between, 1)))
print(summ)
fwrite(summ, file.path(FUN, "fig2_summary.csv"))
say("")
say("written: fig2_order_summary.csv, fig2_strain_values.csv, fig2_is_top.csv,")
say("         fig2_island_categories.csv, fig2_variance_share.csv, fig2_summary.csv")
