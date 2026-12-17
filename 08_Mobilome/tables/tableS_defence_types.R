#!/usr/bin/env Rscript
# S04_defence_types.R   (v2, 2026-10-13)
#
# Supplementary tables of defense system types and subtypes. No figure.
#
# v1 drew the three-panel layout used for the insertion sequence families in
# Fig S3. That was the wrong shape for these data and the figure was dropped.
# Two reasons, both visible only once it had been drawn.
#
#   DefenseFinder called 205 types here and two thirds are a single system in a
#   single strain out of 1,909. Raising the threshold to the types in at least
#   1% of strains still left 115 rows.
#
#   Defense systems are almost all single copy, so systems per carrying strain
#   is close to 1.0 for every type except RM and Cas. That panel was a column of
#   identical bars, and because copies per carrier is near constant, the system
#   count and the carriage were the same curve drawn twice.
#
# What the figure would have shown is one sentence: RM and Cas dominate, the
# remaining types form a long tail, and almost every system is present at one
# copy per genome. That belongs in the text. The full list belongs in a table,
# where a reader can search for a system by name.
#
# Fig 2c groups defense systems into four categories without naming what is in
# them, so these tables are what a reader follows to find out.
#
# Counted on the analysis set only, because that is where the detection tools
# were run. The run stops if the genomes in the table do not match the analysis
# set.
#
# usage: Rscript S04_defence_types.R
#   environment: R44_env
#   output: tableS_defence_types.csv, tableS_defence_subtypes.csv

suppressPackageStartupMessages({
  library(data.table)
  library(scales)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
PH2  <- file.path(ROOT, "phase2")

N_STRAINS <- 1909

f <- file.path(PH2, "defence_bakta_systems.tsv")
stopifnot(file.exists(f))
d <- fread(f)
need <- c("genome", "sys_id", "type", "subtype", "genes_count")
miss <- setdiff(need, names(d))
if (length(miss)) {
  cat("columns present in defence_bakta_systems.tsv:\n"); print(names(d))
  stop("columns missing: ", paste(miss, collapse = ", "))
}

## ------------------------------------------------------------- checks ----
# The analysis set is the denominator for every carriage percentage here. A
# strain with no defense system contributes no row to this file, so the
# denominator cannot be taken from the file itself.
f_an <- file.path(FUN, "phase5_analysis_table_bakta.csv")
stopifnot(file.exists(f_an))
an <- fread(f_an)
stopifnot("genome_id" %in% names(an))
if (nrow(an) != N_STRAINS)
  stop(sprintf("expected %d analysis-set strains, found %d", N_STRAINS, nrow(an)))

extra <- setdiff(unique(d$genome), an$genome_id)
if (length(extra))
  stop(sprintf("%d genomes in the defence table are not in the analysis set, first: %s",
               length(extra), paste(head(extra, 3), collapse = ", ")))

# DefenseFinder wrote some systems twice; fix_defence_dups.R removed them and
# patched the aggregation in bakta_rerun_systems.sh. If duplicates are back, the
# file was regenerated with the old aggregation.
if (uniqueN(d$sys_id) != nrow(d))
  stop(sprintf("sys_id is not unique: %s rows, %s identifiers. Run fix_defence_dups.R",
               comma(nrow(d)), comma(uniqueN(d$sys_id))))

n_with <- uniqueN(d$genome)
cat(sprintf("systems %s, types %d, subtypes %d\n",
            comma(nrow(d)), uniqueN(d$type), uniqueN(d$subtype)))
cat(sprintf("strains carrying at least one system: %s of %s (%.1f%%)\n",
            comma(n_with), comma(N_STRAINS), 100 * n_with / N_STRAINS))

## -------------------------------------------------------------- tables ----
ty <- d[, .(systems = .N, strains = uniqueN(genome)), by = type]
ty[, carriage := 100 * strains / N_STRAINS]
ty[, per_carrier := systems / strains]
setorder(ty, -systems)

sub <- d[, .(systems = .N, strains = uniqueN(genome)), by = .(type, subtype)]
sub[, carriage := 100 * strains / N_STRAINS]
setorder(sub, type, -systems)

fwrite(ty[, .(type, systems, strains, carriage = round(carriage, 2),
              per_carrier = round(per_carrier, 3))],
       file.path(FUN, "tableS_defence_types.csv"))
fwrite(sub[, .(type, subtype, systems, strains, carriage = round(carriage, 2))],
       file.path(FUN, "tableS_defence_subtypes.csv"))
cat(sprintf("\nwritten:\n  %s\n  %s\n",
            file.path(FUN, "tableS_defence_types.csv"),
            file.path(FUN, "tableS_defence_subtypes.csv")))

## -------------------------------------------- values for the manuscript ----
# These are the numbers the sentence in the text rests on, so they are printed
# rather than read off a figure.
cat("\nvalues to carry into the text and FINAL_NUMBERS\n")
cat(sprintf("  %s systems in %d types and %d subtypes, across %s strains\n",
            comma(nrow(d)), uniqueN(d$type), uniqueN(d$subtype), comma(N_STRAINS)))
cat(sprintf("  strains with no detected defense system: %d\n", N_STRAINS - n_with))
cat(sprintf("  types in fewer than 1%% of strains: %d of %d\n",
            ty[carriage < 1, .N], nrow(ty)))
cat(sprintf("  types found as a single system in a single strain: %d\n",
            ty[systems == 1 & strains == 1, .N]))
cat(sprintf("  the 5 most common types hold %.1f%% of systems\n",
            100 * sum(head(ty$systems, 5)) / nrow(d)))
cat(sprintf("  median systems per carrying strain across types: %.2f\n",
            median(ty$per_carrier)))
cat(sprintf("  types above 1.2 systems per carrier: %s\n",
            paste(ty[per_carrier > 1.2 & strains >= 19, type], collapse = ", ")))

cat("\nten most common types\n")
print(head(ty[, .(type, systems, strains, carriage = round(carriage, 1),
                  per_carrier = round(per_carrier, 2))], 10))
cat("\ntypes split into the most subtypes\n")
print(head(d[, .(subtypes = uniqueN(subtype)), by = type][order(-subtypes)], 5))

cat("\nsentence this supports, for the Results or the Fig 2 legend\n")
cat("  Restriction-modification systems and CRISPR-Cas dominate the catalog;\n")
cat("  the remaining types form a long tail, and apart from those two groups\n")
cat("  almost every system is present at one copy per carrying genome.\n")
