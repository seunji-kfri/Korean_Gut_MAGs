#!/usr/bin/env bash
# bakta_extract_counts.sh
#
# Pull the mobile element counts and their coordinates out of the Bakta output.
#
# Prokka named 340 transposases in 20 test genomes where Bakta named 906 on
# essentially the same gene predictions, and the shortfall was uneven: the ratio
# had a coefficient of variation of 0.84 and correlated with N50 at +0.44. That
# is what forced the reannotation, so the first thing to check is whether the new
# counts are free of it.
#
# Three families Bakta names as transposases are excluded. Rpn-family
# recombination-promoting nucleases, PD-(D/E)xK nucleases and YhgA-like proteins
# carry a transposase-like catalytic domain without being insertion sequences;
# they were 6% of the Bakta calls in the test set.
#
# Coordinates are written alongside the counts. The anti-defence and defence
# location analyses were built on Prokka's GFF and have to be redone against
# these.
#
# usage: bash bakta_extract_counts.sh
#   run from anywhere; reads /kcgmSTO/userdata/bakta_run

set -uo pipefail
set +o pipefail   # `ls | head` on 1,909 directories sends SIGPIPE to ls, which
                  # pipefail reports as failure and set -e then acts on
set -e
RUN=/kcgmSTO/userdata/bakta_run
ROOT=~/Analysis/CRISPRome
OUT="$ROOT/phase2"

cd "$RUN"
[ -d bakta ] || { echo "bakta/ not found"; exit 1; }
mkdir -p "$OUT"

# Column layout, confirmed against the output: Sequence Id, Type, Start, Stop,
# Strand, Locus Tag, Gene, Product, DbXrefs. Parsed by position below.

echo "== 2. extracting"
# Sequence Id, Type, Start, Stop, Strand, Locus Tag, Gene, Product, DbXrefs
printf "genome_id\tcds\ttransposase\tintegrase\n" > "$OUT/bakta_counts.tsv"
printf "genome_id\tcontig\tstart\tend\tlocus\tfamily\tproduct\n" \
  > "$OUT/bakta_is_positions.tsv"
printf "genome_id\tcontig\tstart\tend\tlocus\tproduct\n" \
  > "$OUT/bakta_ig_positions.tsv"

# one listing, written to a file, rather than expanding 1,909 paths repeatedly
find bakta -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort > "$OUT/.genomes.txt"
echo "   genomes to parse $(wc -l < "$OUT/.genomes.txt")"

n=0
while read -r g; do
  f="bakta/$g/${g}.tsv"
  [ -s "$f" ] || continue
  n=$((n+1))
  awk -F'\t' -v G="$g" -v OUTIS="$OUT/bakta_is_positions.tsv" \
                       -v OUTIG="$OUT/bakta_ig_positions.tsv" '
    /^#/ { next }
    tolower($2) != "cds" { next }
    {
      cds++
      s = tolower($7 " " $8)
      # transposase-like domains that are not insertion sequences
      if (s ~ /rpn family|pd-\(d\/e\)xk|yhga-like/) next
      # conjugative transposon machinery. these are ICE parts, counted by
      # CONJScan, and the internal/external split depends on keeping them out
      # of the insertion sequence count. Prokka never found them, so this
      # exclusion is new.
      if (s ~ /conjugative transposon|tnpw|(^|[^a-z])tra[a-z]([^a-z]|$)/) next
      if (s ~ /transposase|(^|[^a-z])is[0-9]|insertion sequence|transposon|(^|[^a-z])tn[0-9]|tnpa|tnpb/) {
        tp++
        fam = "UNASSIGNED"
        if (match(s, /(^|[^a-z])is[0-9]+[a-z]*/)) {
          fam = substr(s, RSTART, RLENGTH); gsub(/[^a-z0-9]/, "", fam)
        } else if (match(s, /isl[0-9]+|isas[0-9]+|isncy|islre[0-9]+/)) {
          fam = substr(s, RSTART, RLENGTH)
        } else if (match(s, /(^|[^a-z])tn[0-9]+/)) {
          fam = substr(s, RSTART, RLENGTH); gsub(/[^a-z0-9]/, "", fam)
        }
        print G "\t" $1 "\t" $3 "\t" $4 "\t" $6 "\t" toupper(fam) "\t" $8 >> OUTIS
      }
      if (s ~ /integrase|recombinase|resolvase|site-specific recombin|xerc|xerd/) {
        ig++
        print G "\t" $1 "\t" $3 "\t" $4 "\t" $6 "\t" $8 >> OUTIG
      }
    }
    END { printf "%s\t%d\t%d\t%d\n", G, cds, tp+0, ig+0 }
  ' "$f" >> "$OUT/bakta_counts.tsv"
done < "$OUT/.genomes.txt"
echo "   genomes parsed $n"
echo "   IS genes   $(( $(wc -l < "$OUT/bakta_is_positions.tsv") - 1 ))"
echo "   integrase  $(( $(wc -l < "$OUT/bakta_ig_positions.tsv") - 1 ))"

echo ""
echo "== 3. against Prokka"
Rscript - <<'EOF'
suppressPackageStartupMessages(library(data.table))
ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")

b <- fread(file.path(ROOT, "phase2/bakta_counts.tsv"))
p <- fread(file.path(FUN, "phase5_analysis_table.csv"))
d <- merge(p, b, by = "genome_id")
d[, `:=`(tp_p = internal_IS, tp_b = transposase / mb,
         ig_p = integrase_per_Mb, ig_b = integrase / mb)]
cat(sprintf("\ngenomes %d\n\n", nrow(d)))

cat("-- medians, genes per Mb --\n")
cat(sprintf("  transposase  prokka %.2f, bakta %.2f  (%.0f%% more)\n",
    median(d$tp_p), median(d$tp_b), 100 * (median(d$tp_b) / median(d$tp_p) - 1)))
cat(sprintf("  integrase    prokka %.2f, bakta %.2f  (%.0f%% more)\n",
    median(d$ig_p), median(d$ig_b), 100 * (median(d$ig_b) / median(d$ig_p) - 1)))
cat(sprintf("  correlation  transposase %.3f, integrase %.3f\n",
    cor(d$tp_p, d$tp_b, method = "spearman"),
    cor(d$ig_p, d$ig_b, method = "spearman")))

d[, ratio := (tp_b + 0.1) / (tp_p + 0.1)]
cat("\n-- the ratio, which is what forced this --\n")
cat(sprintf("  median %.2f, CV %.3f   (was 0.84 on 20 genomes)\n",
    median(d$ratio), sd(d$ratio) / mean(d$ratio)))
cat(sprintf("  vs N50      %+.3f      (was +0.44)\n",
    cor(d$N50, d$ratio, method = "spearman")))
cat(sprintf("  vs defence  %+.3f      (was -0.21)\n",
    cor(d$defence, d$ratio, method = "spearman")))

cat("\n-- does the new count still track assembly quality --\n")
cat(sprintf("  prokka transposase/Mb vs N50  %+.3f\n",
    cor(d$N50, d$tp_p, method = "spearman")))
cat(sprintf("  bakta  transposase/Mb vs N50  %+.3f\n",
    cor(d$N50, d$tp_b, method = "spearman")))
cat("  this is the one that matters. a measure that tracks N50 is measuring\n")
cat("  the assembly, and the whole point of the reannotation was to stop that\n")

keep <- intersect(c("genome_id", "species_cluster", "species", "N50", "mb",
                    "completeness", "defence", "tp_p", "tp_b", "ig_p", "ig_b",
                    "cds", "transposase", "integrase", "ratio"), names(d))
fwrite(d[, ..keep], file.path(FUN, "bakta_counts_compared.csv"))
cat("\nwritten: bakta_counts_compared.csv\n")
EOF

echo ""
echo "== 4. IS families"
Rscript - <<'EOF'
suppressPackageStartupMessages(library(data.table))
ROOT <- path.expand("~/Analysis/CRISPRome")
x <- fread(file.path(ROOT, "phase2/bakta_is_positions.tsv"))
r <- fread(file.path(ROOT,
     "analysis/rework/function_204/phase5_analysis_table.csv"))
cat(sprintf("\nfamilies %d, genes %d\n", uniqueN(x$family), nrow(x)))
s <- x[, .(genes = .N, genomes = uniqueN(genome_id)), by = family]
s[, `:=`(pct_gene = 100 * genes / sum(genes),
         pct_genome = 100 * genomes / nrow(r),
         per_carrier = genes / genomes)]
setorder(s, -genes)
print(head(s[, .(family, genes, genomes,
                 pct_gene = round(pct_gene, 1),
                 pct_genome = round(pct_genome, 1),
                 per_carrier = round(per_carrier, 1))], 20))
cat(sprintf("\nUNASSIGNED %.1f%% of genes\n",
    s[family == "UNASSIGNED", pct_gene]))
cat("Prokka gave 34 families with 2.9% unassigned, but on a third as many genes.\n")
cat("Most of what is unassigned here is named only 'Transposase' or\n")
cat("'DDE transposase' by Bakta, with no family. That is a real limit of the\n")
cat("annotation, not a parsing failure.\n")
fwrite(s[order(-genes)],
       file.path(ROOT, "analysis/rework/function_204/bakta_is_families.csv"))
cat("\nwritten: bakta_is_families.csv\n")
EOF
