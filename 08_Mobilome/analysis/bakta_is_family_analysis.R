#!/usr/bin/env Rscript
# bakta_is_family_analysis.R
#
# The insertion sequence family composition, recomputed on Bakta.
#
# Prokka resolved 34 families and left 2.9% unassigned, on 340 transposases per
# 20 genomes. Bakta resolves 66 families on 69% more genes, but leaves 33.7%
# unassigned: it names a large block of them only "Transposase" or "DDE
# transposase" with no family. That is a limit of the annotation rather than of
# the parsing, and the figure has to say so rather than drop them.
#
# Conjugative transposon genes are already excluded upstream. They are ICE
# machinery, counted by CONJScan, and would double-count against the external
# class.
#
# usage: Rscript bakta_is_family_analysis.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
P2   <- file.path(ROOT, "phase2")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

x <- fread(file.path(P2, "bakta_is_positions.tsv"))
d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
t <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[
     , .(genome_id, phylum, order, family_tax = family)]
d <- merge(d, t, by = "genome_id")
x <- x[genome_id %in% d$genome_id]

hr("1. overall")
say("genes %d, families %d, strains %d", nrow(x), uniqueN(x$family), nrow(d))

s <- x[, .(genes = .N, strains = uniqueN(genome_id)), by = family]
s[, `:=`(pct_gene = 100 * genes / sum(genes),
         carriage = 100 * strains / nrow(d),
         per_carrier = genes / strains)]
setorder(s, -genes)

named <- s[family != "UNASSIGNED"]
say("named families %d covering %.1f%% of genes",
    nrow(named), sum(named$pct_gene))
say("unassigned %.1f%% — Bakta names these only 'Transposase' with no family",
    s[family == "UNASSIGNED", pct_gene])

hr("2. families above 1% of genes")
top <- named[pct_gene >= 1]
print(top[, .(family, genes, strains,
              pct_gene = round(pct_gene, 1),
              carriage = round(carriage, 1),
              per_carrier = round(per_carrier, 1))])
say("")
say("families at or above 1%%: %d, covering %.1f%% of named genes",
    nrow(top), 100 * sum(top$genes) / sum(named$genes))

hr("3. carriage and copy number pull apart")
say("a family can be in many strains at low copy, or few strains at high copy.")
say("the two say different things and the figure shows both.")
say("")
setorder(named, -carriage)
say("-- widest spread --")
print(head(named[, .(family, carriage = round(carriage, 1),
                     per_carrier = round(per_carrier, 1))], 6))
setorder(named, -per_carrier)
say("")
say("-- highest copy number among carriers (families in 5%%+ of strains) --")
print(head(named[carriage >= 5, .(family, carriage = round(carriage, 1),
                                  per_carrier = round(per_carrier, 1))], 6))

hr("4. by phylum")
xp <- merge(x, d[, .(genome_id, phylum, mb)], by = "genome_id")
np <- d[, .(strains = .N, mb = sum(mb)), by = phylum]
byp <- xp[, .(genes = .N), by = .(phylum, family)]
byp <- merge(byp, np, by = "phylum")
byp[, per_mb := genes / mb]

TOPF <- head(top$family, 8)
w <- dcast(byp[family %in% TOPF], phylum ~ family, value.var = "per_mb", fill = 0)
w <- merge(np[, .(phylum, strains)], w, by = "phylum")
setorder(w, -strains)
say("genes per Mb, top families, phyla with 20+ strains")
print(w[strains >= 20][, lapply(.SD, function(v)
  if (is.numeric(v) && !is.integer(v)) round(v, 2) else v)])

hr("5. total transposase load by order")
byo <- merge(x[, .(genes = .N), by = genome_id],
             d[, .(genome_id, order, mb)], by = "genome_id", all.y = TRUE)
byo[is.na(genes), genes := 0L]
byo[, per_mb := genes / mb]
o <- byo[, .(strains = .N,
             median_per_mb = as.double(round(median(per_mb), 2)),
             max_per_mb = as.double(round(max(per_mb), 1))), by = order]
print(o[strains >= 20][order(-median_per_mb)])

fwrite(s[order(-genes)], file.path(FUN, "bakta_is_families_full.csv"))
fwrite(byp, file.path(FUN, "bakta_is_family_by_phylum.csv"))
say("")
say("written: bakta_is_families_full.csv, bakta_is_family_by_phylum.csv")
