#!/usr/bin/env bash
# fix_prophage_contigs.sh
#
# Strip the trailing pipe from the contig names in prophage_intervals.tsv.
#
# geNomad names a provirus <contig>|provirus_<start>_<end>. The parsing that
# built this file split on "|provirus_" but kept the separator on the contig
# side, so 2,920 of 3,265 intervals carry a name like "opera_contig_144311|"
# and match nothing. Every join against Bakta coordinates silently dropped
# them: only 23 anti-defence genes were placed inside a prophage, from the 345
# intervals that happened to be whole-contig calls without the suffix.
#
# Everything downstream of the prophage intervals has to be recomputed.
#
# usage: bash fix_prophage_contigs.sh

set -uo pipefail
P2=~/Analysis/CRISPRome/phase2
f="$P2/prophage_intervals.tsv"

[ -s "$f" ] || { echo "not found: $f"; exit 1; }
cp -n "$f" "$f.orig"
n_before=$(awk -F'\t' 'NR>1 && $2 ~ /\|$/' "$f" | wc -l)
awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print; next} {sub(/\|$/, "", $2); print}' \
  "$f.orig" > "$f"
n_after=$(awk -F'\t' 'NR>1 && $2 ~ /\|$/' "$f" | wc -l)
echo "intervals $(( $(wc -l < "$f") - 1 ))"
echo "names ending in a pipe: $n_before before, $n_after after"
echo "original kept at $f.orig"
