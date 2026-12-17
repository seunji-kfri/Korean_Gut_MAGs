#!/usr/bin/env Rscript
# fix_defence_dups.R
#
# defence_bakta_systems.tsv holds duplicate rows. 20,465 rows reduce to 19,828
# unique rows, 637 extra across 620 system identifiers, 3.1% of the file.
#
# The duplicates are not an artefact of the aggregation. The rows are identical
# in all nine columns of the DefenseFinder output, including the two the
# aggregation drops, so DefenseFinder wrote the same system twice. One system is
# one system, so the correct count is the deduplicated one.
#
# anti_bakta_systems.tsv and conjscan_bakta_systems.tsv were checked and have no
# duplicates, so the anti-defense and ICE results are unaffected.
#
# This script writes a backup once and then rewrites the file deduplicated. It
# is safe to run twice: if the file is already unique it says so and stops.
#
# Scripts that read this file and will have to be rerun afterwards:
#   phase3_defence_islands_bakta.R   defense islands, no dedup, counts systems
#   132_fig2_inputs.R                Fig 2a and 2c, no dedup, counts systems
#   phase4_adf_pairing_bakta.R       reports nrow(df) as the system count
#   bakta_location_analysis.R        check grab() before deciding
# These do their own dedup and are not affected:
#   bakta_recompute_all.R            unique() on the exploded gene list
#   weekend_analyses.R               unique() on the exploded gene list
#   cargo_step1_membership.R         marks genes, so a repeat is a no-op
#
# usage: Rscript fix_defence_dups.R
#   environment: R44_env

suppressPackageStartupMessages({
  library(data.table)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
PH2  <- file.path(ROOT, "phase2")

f   <- file.path(PH2, "defence_bakta_systems.tsv")
bak <- file.path(PH2, "defence_bakta_systems.tsv.withdups")
stopifnot(file.exists(f))

d <- fread(f, sep = "\t")
cat(sprintf("rows %s, unique rows %s, unique sys_id %s\n",
            format(nrow(d), big.mark = ","),
            format(nrow(unique(d)), big.mark = ","),
            format(uniqueN(d$sys_id), big.mark = ",")))

if (nrow(unique(d)) == nrow(d)) {
  cat("the file is already free of duplicate rows; nothing written\n")
  quit(status = 0)
}

## ------------------------------------------------------------- report ----
dup <- d[duplicated(d)]
cat(sprintf("\nduplicate rows to remove: %d, across %d system identifiers\n",
            nrow(dup), uniqueN(dup$sys_id)))

cat("\ntypes losing the most rows\n")
print(head(dup[, .(rows_removed = .N), by = type][order(-rows_removed)], 10))

before <- d[, .(systems = .N, strains = uniqueN(genome)), by = type]
u <- unique(d)
after  <- u[, .(systems = .N, strains = uniqueN(genome)), by = type]
cmp <- merge(before, after, by = "type", suffixes = c("_before", "_after"))
cmp[, pct := round(100 * (systems_before - systems_after) / systems_before, 1)]
cat("\ntypes whose system count changes\n")
print(cmp[systems_before != systems_after][order(-pct)])

cat(sprintf("\nstrains carrying at least one system: %d before, %d after\n",
            uniqueN(d$genome), uniqueN(u$genome)))

## -------------------------------------------------------------- write ----
# The backup is written once. If it already exists it is left alone, so that a
# second run cannot overwrite the original with an already cleaned file.
if (!file.exists(bak)) {
  file.copy(f, bak)
  cat(sprintf("\nbackup written: %s\n", bak))
} else {
  cat(sprintf("\nbackup already exists, left untouched: %s\n", bak))
}

fwrite(u, f, sep = "\t")
cat(sprintf("rewritten: %s (%s rows)\n", f, format(nrow(u), big.mark = ",")))

cat("\nnext\n")
cat("  1. patch the aggregation in bakta_rerun_systems.sh so this cannot recur\n")
cat("  2. rerun phase3_defence_islands_bakta.R and read the island count\n")
cat("  3. rerun 132_fig2_inputs.R; its guard stops if the island count moved\n")
cat("  4. rerun phase4_adf_pairing_bakta.R and bakta_location_analysis.R\n")
cat("  5. update FINAL_NUMBERS, Fig 2 and the figure legends with the new values\n")
