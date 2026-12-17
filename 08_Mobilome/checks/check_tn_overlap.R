#!/usr/bin/env Rscript
# check_tn_overlap.R
#
# Do the conjugative transposon genes counted as insertion sequences also lie
# inside the ICE spans counted as external elements?
#
# The insertion sequence measure is built from Bakta product names, and the
# annotation names a few transposon families alongside the insertion sequences.
# Three of them, Tn916, Tn1545 and Tn1549, are conjugative: they move between
# cells, which is what the external element measure is for, not within a genome,
# which is what the internal measure is for. They are 1.2% of the genes assigned
# to a named family, too small to change any estimate, so the question is not
# whether to remove them but what the Methods footnote should say.
#
# If those genes sit inside CONJScan ICE spans, then the same genes entered both
# sides of the internal against external contrast and the footnote has to say so.
# If they sit outside, the footnote is shorter: the annotation named them, they
# were counted as internal, and that is all.
#
# Nothing is written. This prints counts.
#
# usage: Rscript check_tn_overlap.R
#   environment: R44_env

suppressPackageStartupMessages({
  library(data.table)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
PH2  <- file.path(ROOT, "phase2")

CONJ_TN <- c("TN916", "TN1545", "TN1549")

## ------------------------------------------------------ the IS genes ----
f_is <- file.path(PH2, "bakta_is_positions.tsv")
stopifnot(file.exists(f_is))
isg <- fread(f_is)
cat("bakta_is_positions.tsv columns:\n"); print(names(isg))
cat(sprintf("rows: %s\n\n", format(nrow(isg), big.mark = ",")))

pick <- function(dt, cands, what) {
  k <- intersect(cands, names(dt))[1]
  if (is.na(k)) {
    cat(sprintf("columns available:\n")); print(names(dt))
    stop("no ", what, " column found; add its name to the candidate list")
  }
  k
}
c_fam <- pick(isg, c("family", "is_family", "IS_family"), "family")
c_gen <- pick(isg, c("genome_id", "genome", "bin", "mag"), "genome")
c_ctg <- pick(isg, c("contig", "sequence_id", "seqid", "replicon"), "contig")
c_sta <- pick(isg, c("start", "begin", "estart"), "start")
c_sto <- pick(isg, c("stop", "end", "estop"), "stop")
setnames(isg, c(c_fam, c_gen, c_ctg, c_sta, c_sto),
         c("family", "genome_id", "contig", "start", "stop"))
isg[, family := toupper(family)]

tn <- isg[family %in% CONJ_TN]
cat("conjugative transposon genes found in the IS position table\n")
print(tn[, .(genes = .N, genomes = uniqueN(genome_id)), by = family])
if (!nrow(tn)) stop("no Tn916, Tn1545 or Tn1549 genes in bakta_is_positions.tsv")

## ---------------------------------------------------------- ICE spans ----
f_ice <- file.path(FUN, "bakta_ice_intervals.csv")
stopifnot(file.exists(f_ice))
ice <- fread(f_ice)
cat("\nbakta_ice_intervals.csv columns:\n"); print(names(ice))
cat(sprintf("rows: %s\n", nrow(ice)))

i_gen <- pick(ice, c("genome_id", "genome", "bin", "mag"), "genome")
i_ctg <- pick(ice, c("contig", "sequence_id", "seqid", "replicon"), "contig")
i_sta <- pick(ice, c("estart", "start", "begin"), "start")
i_sto <- pick(ice, c("estop", "stop", "end"), "stop")
setnames(ice, c(i_gen, i_ctg, i_sta, i_sto),
         c("genome_id", "contig", "estart", "estop"))
ice <- ice[, .(genome_id, contig, estart, estop)]

## ------------------------------------------------------------ overlap ----
# A gene counts as inside when it lies wholly within a span, the same rule the
# cargo membership uses.
setkey(ice, genome_id, contig, estart, estop)
ov <- foverlaps(tn[, .(family, genome_id, contig, start, stop)],
                ice, by.x = c("genome_id", "contig", "start", "stop"),
                type = "within", nomatch = NA, mult = "first")
ov[, inside_ice := !is.na(estart)]

cat("\nconjugative transposon genes against the ICE spans\n")
print(ov[, .(genes = .N,
             inside_ice = sum(inside_ice),
             pct_inside = round(100 * mean(inside_ice), 1)), by = family])
cat(sprintf("\ntotal: %d genes, %d inside an ICE span (%.1f%%)\n",
            nrow(ov), sum(ov$inside_ice), 100 * mean(ov$inside_ice)))

# For comparison: how often does any insertion sequence gene fall inside an ICE
# span. If the conjugative families are no different from the rest, the overlap
# is incidental rather than the same element counted twice.
all_ov <- foverlaps(isg[, .(family, genome_id, contig, start, stop)],
                    ice, by.x = c("genome_id", "contig", "start", "stop"),
                    type = "within", nomatch = NA, mult = "first")
all_ov[, inside_ice := !is.na(estart)]
cat(sprintf("all IS genes inside an ICE span: %s of %s (%.1f%%)\n",
            format(sum(all_ov$inside_ice), big.mark = ","),
            format(nrow(all_ov), big.mark = ","),
            100 * mean(all_ov$inside_ice)))

cat("\nreading\n")
cat("  if the conjugative families are far above the all-IS rate, the same\n")
cat("  elements were counted on both sides of the internal against external\n")
cat("  contrast and the Methods footnote must say so. If they are close to it,\n")
cat("  the overlap is the ordinary one and the footnote stays short.\n")
