#!/usr/bin/env bash
# phase2_amrfinder.sh
#
# AMRFinderPlus on the Bakta proteins of the 1,909 analysis strains.
#
# Why genome-wide rather than element interiors only: the question is whether
# acquired resistance determinants are denser inside ICEs than in the rest of
# the same genome, so the outside of every element is the comparison group and
# has to be counted too.
#
# Protein-only search, no -O organism. With an organism AMRFinderPlus also
# screens point mutations that confer resistance, and those are changes to the
# resident chromosome rather than element cargo. Mixing them in would put
# host mutations into a cargo count.
#
# --plus is included so stress and virulence determinants are reported as
# well. The analysis keeps Element type AMR and the rest is available if a
# reviewer asks.
#
# The protein identifier in the output is the Bakta locus tag, which joins
# directly to cargo_cds_counts.tsv and cargo_cds_inside.tsv.gz.
#
# Timing: 9 seconds per genome at 4 threads on this machine, so 1,909 genomes
# at 6 parallel jobs is roughly 50 minutes and uses 24 of 52 cores. Check
# uptime before raising the job count.
#
# Interrupting is safe. Finished genomes are skipped.
#
# usage: bash phase2_amrfinder.sh [parallel_jobs] [threads_each]
#   run it in screen:  screen -S amr
#   monitor:           ls amr/*.tsv | wc -l
#
# The database version is printed and written to a file. It belongs in Methods,
# because the counts depend on it.

set -uo pipefail
JOBS="${1:-6}"
THREADS="${2:-4}"
ROOT=~/Analysis/CRISPRome
WORK="$ROOT/phase2"
FAA="$WORK/faa_bakta"

cd "$WORK"
[ -d "$FAA" ] || { echo "$FAA not found; run bakta_rerun_systems.sh first"; exit 1; }
command -v amrfinder >/dev/null || { echo "amrfinder not on PATH; conda activate amrfinder"; exit 1; }

mkdir -p amr amr_log

echo "== versions"
amrfinder --version
DBDIR=$(ls -d "$(dirname "$(command -v amrfinder)")"/../share/amrfinderplus/data/*/ 2>/dev/null | tail -1)
echo "database: ${DBDIR:-unknown}"
printf "amrfinder\t%s\ndatabase\t%s\n" \
  "$(amrfinder --version)" "$(basename "${DBDIR%/}")" > amrfinder_versions.tsv

echo ""
echo "== load before starting"
uptime
n_in=$(ls "$FAA"/*.faa 2>/dev/null | wc -l)
todo=$(ls "$FAA"/*.faa | sed "s|.*/||; s|\.faa$||" | \
       while read -r g; do [ -s "amr/${g}.tsv" ] || echo "$g"; done | wc -l)
echo "proteomes: $n_in, to do: $todo"
echo "parallel jobs: $JOBS x $THREADS threads = $((JOBS * THREADS)) cores"
echo "estimate: about $(( todo * 9 / JOBS / 60 )) minutes"
echo "press Ctrl-C within 5 seconds to abort"
sleep 5

export THREADS FAA
run_one() {
  g="$1"
  [ -s "amr/${g}.tsv" ] && return 0
  amrfinder -p "$FAA/${g}.faa" -o "amr/${g}.tsv" --plus \
    --threads "$THREADS" > "amr_log/${g}.log" 2>&1 \
    || { echo "   failed: $g"; rm -f "amr/${g}.tsv"; }
}
export -f run_one

echo ""
echo "== running"
ls "$FAA"/*.faa | sed "s|.*/||; s|\.faa$||" | \
  xargs -P "$JOBS" -n 1 bash -c 'run_one "$0"'

done_n=$(ls amr/*.tsv 2>/dev/null | wc -l)
echo "   finished $done_n of $n_in"

## ---------------------------------------------------------- collecting ----
# Columns by position, because the header carries spaces and percent signs
# that every reader mangles differently:
#   1 protein id  2 gene symbol  3 sequence name  4 scope  5 element type
#   6 element subtype  7 class  8 subclass  9 method  13 % identity
echo ""
echo "== collecting"
OUTF="$WORK/amr_bakta_hits.tsv"
printf "genome_id\tlocus_tag\tgene_symbol\tseq_name\tscope\telement_type\telement_subtype\tdrug_class\tdrug_subclass\tmethod\tpct_identity\n" \
  > "$OUTF"
for f in amr/*.tsv; do
  g=$(basename "$f" .tsv)
  awk -F'\t' -v G="$g" 'NR > 1 && NF >= 13 {
    print G"\t"$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$13
  }' "$f" >> "$OUTF"
done
echo "   hits: $(( $(wc -l < "$OUTF") - 1 ))"

echo ""
echo "== summary"
awk -F'\t' 'NR>1 {t[$6]++} END {for (k in t) printf "   %-20s %d\n", k, t[k]}' "$OUTF"
echo ""
echo "   AMR hits by method"
awk -F'\t' 'NR>1 && $6 == "AMR" {m[$10]++} END {for (k in m) printf "   %-14s %d\n", k, m[k]}' "$OUTF"
echo ""
echo "   genomes with at least one AMR hit:"
awk -F'\t' 'NR>1 && $6 == "AMR" {g[$1]=1} END {print "   " length(g)}' "$OUTF"

echo ""
echo "== next"
echo "   cargo_step3_amr.R joins amr_bakta_hits.tsv to the element membership"
echo "   and runs the same within-genome Mantel-Haenszel test used in step 2."
echo "   Element type AMR is the primary set; HMM-only calls are a sensitivity."
