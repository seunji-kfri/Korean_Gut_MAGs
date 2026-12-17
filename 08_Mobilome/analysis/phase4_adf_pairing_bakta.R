#!/usr/bin/env Rscript
# phase4_adf_pairing_bakta.R
#
# Bakta version of phase4_adf_pairing.R.
#
# Does a genome carrying an anti-defense gene also carry the defense system that
# gene is supposed to inhibit? Co-occurrence, mutual exclusion and independence
# are all interpretable; this reports which one the data show, within species.
#
# Changes from the Prokka version
#   1. inputs: phase5_analysis_table_bakta.csv, phase2/anti_bakta_systems.tsv,
#      phase2/defence_bakta_systems.tsv
#   2. RM targets are every type containing "RM_Type"; the old "^RM_" missed
#      GmrSD_RM_Type_IV
#   3. the within-species model adds genome size, completeness and log10 N50, as
#      every other model in the paper does; larger, more complete genomes are more
#      likely to carry both partners, which biases an unadjusted OR upward. The
#      unadjusted version is kept as a sensitivity check
#   4. 95% CIs are reported; a null is only a finding if the interval is narrow
#   5. convergence warnings are recorded per pair instead of being suppressed
#   6. the within-species table is written to a file
#   7. (2026-09-23) the primary within-species model is now Mundlak, as for every
#      other relation (DECISION_RULES section 11); the random-intercept fits are
#      kept as the original model
#
# output (function_204/)
#   phase4_adf_pairing_bakta.csv          pooled, descriptive
#   phase4_adf_pairing_within_bakta.csv   within species, for Fig 4e
#
# usage: Rscript phase4_adf_pairing_bakta.R

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
})

ROOT <- Sys.getenv("MAG_ROOT", unset = path.expand("~/Analysis/CRISPRome"))
FUN  <- file.path(ROOT, "analysis/rework/function_204")
P2   <- file.path(ROOT, "phase2")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ------------------------------------------------------------- 1. input ----
hr("1. input")
d  <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
ad <- fread(file.path(P2, "anti_bakta_systems.tsv"))[genome_id %in% d$genome_id]
df <- fread(file.path(P2, "defence_bakta_systems.tsv"))[genome %in% d$genome_id]
d[, `:=`(logn50 = log10(N50), sp = factor(species_cluster))]
say("strains %d, defense systems %d, anti-defense systems %d",
    nrow(d), nrow(df), nrow(ad))

## --------------------------------------------------------- 2. the pairs ----
hr("2. pairing each anti-defense type with its target")
PAIR <- list(
  Anti_CRISPR  = list(label = "CRISPR-Cas",   match = function(x) x == "Cas"),
  Anti_RM      = list(label = "RM (I to IV)", match = function(x) grepl("RM_Type", x)),
  Anti_Thoeris = list(label = "Thoeris",      match = function(x) grepl("Thoeris", x, ignore.case = TRUE)),
  Anti_RecBCD  = list(label = "RecBCD / AddAB", match = function(x) grepl("RecBCD|AddAB", x, ignore.case = TRUE)),
  Anti_Pycsar  = list(label = "Pycsar",       match = function(x) grepl("Pycsar", x, ignore.case = TRUE)),
  Anti_CBASS   = list(label = "CBASS",        match = function(x) grepl("CBASS", x, ignore.case = TRUE)),
  Anti_Retron  = list(label = "Retron",       match = function(x) grepl("Retron", x, ignore.case = TRUE)))

sets <- rbindlist(lapply(names(PAIR), function(nm) {
  tgt <- unique(df[PAIR[[nm]]$match(type), genome])
  inh <- unique(ad[type == nm, genome_id])
  say("  %-13s -> %-15s genomes with inhibitor %4d, with target %4d",
      nm, PAIR[[nm]]$label, length(inh), length(tgt))
  data.table(anti = nm, n_inh = length(inh), n_tgt = length(tgt))
}))
say("")
say("types present in the anti-defense file:")
print(ad[, .N, by = type][order(-N)])
skip <- sets[n_tgt == 0, anti]
if (length(skip)) say("no DefenseFinder target, skipped: %s", paste(skip, collapse = ", "))

## ------------------------------------------------------- 3. pooled OR ----
hr("3. pooled co-occurrence (descriptive; species not fixed)")
res <- rbindlist(lapply(names(PAIR), function(nm) {
  tgt <- unique(df[PAIR[[nm]]$match(type), genome])
  inh <- unique(ad[type == nm, genome_id])
  if (length(inh) < 10 || length(tgt) == 0) return(NULL)
  x <- data.table(genome_id = d$genome_id)
  x[, `:=`(has_inh = genome_id %in% inh, has_tgt = genome_id %in% tgt)]
  a  <- x[has_inh & has_tgt, .N];  b  <- x[has_inh & !has_tgt, .N]
  cc <- x[!has_inh & has_tgt, .N]; dd <- x[!has_inh & !has_tgt, .N]
  or <- ((a + 0.5) * (dd + 0.5)) / ((b + 0.5) * (cc + 0.5))
  data.table(anti = nm, target = PAIR[[nm]]$label, n_inh = a + b, n_tgt = a + cc,
             tgt_if_inh = a / (a + b), tgt_if_not = cc / (cc + dd), OR = or,
             p = fisher.test(matrix(c(a, b, cc, dd), 2))$p.value)
}))
res[, p_adj := p.adjust(p, "BH")]
print(res[, .(anti, target, n_inh, n_tgt,
              tgt_if_inh = round(100 * tgt_if_inh), tgt_if_not = round(100 * tgt_if_not),
              OR = round(OR, 2), p_adj = signif(p_adj, 2))])

## ---------------------------------------------------- 4. within species ----
hr("4. within species, adjusted for genome size, completeness and log10 N50")
say("species kept only where both inhibitor and target vary among strains")
say("")

fitg <- function(fml, x) {
  w <- character(0)
  f <- withCallingHandlers(
    tryCatch(suppressMessages(glmer(fml, data = x, family = binomial,
               control = glmerControl(optimizer = "bobyqa",
                                      optCtrl = list(maxfun = 2e5)))),
             error = function(e) { w <<- c(w, conditionMessage(e)); NULL }),
    warning = function(wn) { w <<- c(w, conditionMessage(wn))
                             invokeRestart("muffleWarning") })
  list(f = f, warn = paste(unique(w), collapse = "; "))
}

res2 <- rbindlist(lapply(names(PAIR), function(nm) {
  tgt <- unique(df[PAIR[[nm]]$match(type), genome])
  inh <- unique(ad[type == nm, genome_id])
  if (length(inh) < 20 || length(tgt) == 0) return(NULL)
  x <- copy(d)
  x[, `:=`(has_inh = as.integer(genome_id %in% inh),
           has_tgt = as.integer(genome_id %in% tgt))]
  keep <- x[, .(a = uniqueN(has_inh), b = uniqueN(has_tgt)), by = sp][a == 2 & b == 2, sp]
  x <- x[sp %in% keep]
  if (uniqueN(x$sp) < 5) { say("  %-13s fewer than 5 informative species", nm); return(NULL) }
  x[, `:=`(mb_z = scale(mb)[, 1], comp_z = scale(completeness)[, 1],
           n50_z = scale(logn50)[, 1])]

  # Mundlak (primary, DECISION_RULES section 11): inhibitor presence split into
  # the species mean and the deviation from it. The random-intercept fits are
  # kept as the original model (section 10).
  x[, inh_m := mean(has_inh), by = sp]
  x[, inh_w := has_inh - inh_m]
  FML <- list(
    mundlak       = has_tgt ~ inh_w + inh_m + mb_z + comp_z + n50_z + (1 | sp),
    re_adjusted   = has_tgt ~ has_inh + mb_z + comp_z + n50_z + (1 | sp),
    re_unadjusted = has_tgt ~ has_inh + (1 | sp))
  TERM <- c(mundlak = "inh_w", re_adjusted = "has_inh", re_unadjusted = "has_inh")
  out <- list()
  for (mdl in names(FML)) {
    g <- fitg(FML[[mdl]], x)
    base <- data.table(anti = nm, model = mdl, species = uniqueN(x$sp),
                       strains = nrow(x), with_inh = sum(x$has_inh),
                       both = sum(x$has_inh & x$has_tgt))
    if (is.null(g$f)) {
      out[[mdl]] <- cbind(base, log_or = NA_real_, se = NA_real_, p = NA_real_, warn = g$warn)
      next
    }
    co <- summary(g$f)$coefficients
    out[[mdl]] <- cbind(base, log_or = co[TERM[[mdl]], "Estimate"],
                        se = co[TERM[[mdl]], "Std. Error"],
                        p = co[TERM[[mdl]], "Pr(>|z|)"], warn = g$warn)
  }
  rbindlist(out)
}))

res2[, `:=`(OR = exp(log_or), lo = exp(log_or - 1.96 * se), hi = exp(log_or + 1.96 * se))]
res2[, p_adj := p.adjust(p, "BH"), by = model]

say("Mundlak within-species (primary, DECISION_RULES section 11)")
print(res2[model == "mundlak", .(anti, species, strains, with_inh, both,
           OR = round(OR, 2), lo = round(lo, 2), hi = round(hi, 2),
           p_adj = signif(p_adj, 2))])
say("")
say("random intercept, adjusted and unadjusted (original model, section 10)")
print(res2[model != "mundlak", .(anti, model, OR = round(OR, 2), lo = round(lo, 2),
           hi = round(hi, 2), p_adj = signif(p_adj, 2))])
say("")
say("fitting warnings")
w <- res2[nzchar(warn), .(anti, model, warn)]
if (nrow(w)) print(w) else say("  none")

say("")
say("reading: an interval that stays within about 0.5 to 2 supports independence;")
say("one that spans an order of magnitude means the pair cannot be judged")

## ------------------------------------------------------------- 5. save ----
hr("5. saving")
fwrite(res,  file.path(FUN, "phase4_adf_pairing_bakta.csv"))
fwrite(res2, file.path(FUN, "phase4_adf_pairing_within_bakta.csv"))
say("written: phase4_adf_pairing_bakta.csv")
say("         phase4_adf_pairing_within_bakta.csv")
