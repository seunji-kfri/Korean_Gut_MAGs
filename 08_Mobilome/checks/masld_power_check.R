#!/usr/bin/env Rscript
# masld_power_check.R
#
# Can the analysis set support a MASLD against healthy comparison at all?
#
# This counts what is available and stops there. No test is run, because the
# rule for reading a test has to be written before the test, not after. The
# numbers here decide whether writing that rule is worth the trouble.
#
# What matters is not the 149 against 54 subject split but how many species
# carry strains from both groups, and from how many distinct subjects. The
# comparison is made within species, so a species with strains from one group
# only contributes nothing. And the exposure varies at subject level, not
# strain level, so a species whose MASLD strains all come from one person
# carries one observation, not five.
#
# usage: Rscript masld_power_check.R
#   environment: R44_env

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
stopifnot(all(c("genome_id", "species_cluster") %in% names(d)))

# Subject id is the genome id without the trailing bin number. The group rule
# is the one phase2_genomad.sh uses: ids starting with J are healthy. If that
# is wrong everything below is wrong, so the split is printed for checking.
d[, subj := sub("C[0-9]+$", "", genome_id)]
d[, grp  := ifelse(grepl("^J", subj), "healthy", "MASLD")]

hr("1. the cohort as the analysis set sees it")
say("strains %d, subjects %d, species %d",
    nrow(d), uniqueN(d$subj), uniqueN(d$species_cluster))
print(d[, .(strains = .N, subjects = uniqueN(subj)), by = grp][order(-strains)])
say("")
say("strains per subject: median %d, range %d to %d",
    as.integer(median(d[, .N, by = subj]$N)),
    min(d[, .N, by = subj]$N), max(d[, .N, by = subj]$N))
say("check the group rule before reading further:")
print(head(d[, .(subj, grp)][order(subj)][!duplicated(subj)], 6))
print(tail(d[, .(subj, grp)][order(subj)][!duplicated(subj)], 6))

hr("2. species that can contribute")
s <- d[, .(n = .N,
           n_h = sum(grp == "healthy"), n_m = sum(grp == "MASLD"),
           sj_h = uniqueN(subj[grp == "healthy"]),
           sj_m = uniqueN(subj[grp == "MASLD"])),
       by = species_cluster]
say("species in the analysis set                     %d", nrow(s))
say("with strains from both groups                   %d", s[n_h > 0 & n_m > 0, .N])
say("with at least 2 strains in each group           %d", s[n_h >= 2 & n_m >= 2, .N])
say("with at least 3 strains in each group           %d", s[n_h >= 3 & n_m >= 3, .N])
say("with at least 2 SUBJECTS in each group          %d", s[sj_h >= 2 & sj_m >= 2, .N])
say("with at least 3 SUBJECTS in each group          %d", s[sj_h >= 3 & sj_m >= 3, .N])
say("")
say("strains living in species that can contribute (both groups present): %d of %d",
    d[species_cluster %in% s[n_h > 0 & n_m > 0, species_cluster], .N], nrow(d))

hr("3. the ten species with the most balanced contribution")
# setorder takes column names, not expressions, so the balance measure is
# made a column first.
s[, balance := pmin(sj_h, sj_m)]
setorder(s, -balance, -n)
print(head(s, 10))

hr("4. how concentrated is the MASLD side")
# If a species' MASLD strains come from one person, the species contributes one
# subject-level observation however many strains it has. This is the number
# that governs what the comparison can see.
say("species where every MASLD strain comes from one subject: %d of %d with both groups",
    s[n_h > 0 & n_m > 0 & sj_m == 1, .N], s[n_h > 0 & n_m > 0, .N])
say("median MASLD subjects per contributing species: %.1f",
    median(s[n_h > 0 & n_m > 0, sj_m]))

hr("verdict to discuss, not to act on")
say("The comparison is worth a pre-specified test if a useful number of")
say("species carry at least two or three SUBJECTS on each side. If most")
say("contributing species have a single MASLD subject, the test is a")
say("comparison of individuals dressed as a comparison of groups, and the")
say("honest outcome is one sentence saying the study was not designed for it.")
