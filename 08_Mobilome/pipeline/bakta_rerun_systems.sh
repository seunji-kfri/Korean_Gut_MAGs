#!/usr/bin/env bash
# bakta_rerun_systems.sh
#
# Rerun DefenseFinder, CONJScan and AntiDefenseFinder on the Bakta proteins.
#
# All three read protein sequences and match HMM profiles, so the product names
# that changed do not matter to them. What does matter is that Bakta and Prokka
# predict slightly different gene sets: 54,528 CDS against 54,940 on the test
# genomes, a difference of 0.7%. Small, but the locus tags are different and
# every coordinate analysis downstream keys on them, so mixing Prokka-based
# system calls with Bakta-based positions would silently misalign.
#
# geNomad and CheckV are not rerun. They predict their own genes and never saw
# the Prokka output.
#
# Each tool writes beside the others under phase2/, with the old Prokka-based
# directories left in place under their original names.
#
# usage: bash bakta_rerun_systems.sh [tool] [parallel_jobs]
#   tool: defence | conj | anti | all   (default all)
#
# The three tools live in different conda environments, so `all` will fail on
# whichever is not active. Run them one at a time:
#   conda activate dfinder  && bash bakta_rerun_systems.sh defence 8
#   conda activate conjscan && bash bakta_rerun_systems.sh conj 8
#   conda activate dfinder  && bash bakta_rerun_systems.sh anti 8

set -uo pipefail
set +o pipefail
set -e

TOOL="${1:-all}"
JOBS="${2:-8}"
RUN=/kcgmSTO/userdata/bakta_run
ROOT=~/Analysis/CRISPRome
WORK="$ROOT/phase2"

cd "$WORK"
[ -d "$RUN/bakta" ] || { echo "$RUN/bakta not found"; exit 1; }

echo "== load before starting"
uptime
echo "parallel jobs: $JOBS"
echo ""

## ------------------------------------------------------- protein symlinks ----
# The tools want a directory of .faa files. Symlinks rather than copies: the
# Bakta output is on shared storage and the files are large.
mkdir -p faa_bakta
n=0
for d in "$RUN"/bakta/*/; do
  g=$(basename "${d%/}")
  f="$d/${g}.faa"
  [ -s "$f" ] || continue
  [ -L "faa_bakta/${g}.faa" ] || ln -s "$f" "faa_bakta/${g}.faa"
  n=$((n+1))
done
echo "proteins linked: $n"

run_defence() {
  echo ""
  echo "== DefenseFinder"
  mkdir -p defence_bakta df_log
  one() {
    g="$1"
    [ -s "defence_bakta/$g/${g}_defense_finder_systems.tsv" ] && return 0
    mkdir -p "defence_bakta/$g"
    defense-finder run "faa_bakta/${g}.faa" -o "defence_bakta/$g" --workers 1 \
      > "df_log/${g}.log" 2>&1 || true
  }
  export -f one
  ls faa_bakta/*.faa | sed 's|faa_bakta/||; s|\.faa$||' | \
    xargs -P "$JOBS" -n 1 bash -c 'one "$0"'
  echo "   done $(ls -d defence_bakta/*/ 2>/dev/null | wc -l)"

  printf "genome\tsys_id\ttype\tsubtype\tgenes_count\tprotein_in_syst\n" \
    > defence_bakta_systems.tsv
  for d in defence_bakta/*/; do
    g=$(basename "${d%/}")
    f="$d/${g}_defense_finder_systems.tsv"
    [ -s "$f" ] || continue
    awk -F'\t' -v G="$g" 'NR>1 && NF>=8 {print G"\t"$1"\t"$2"\t"$3"\t"$8"\t"$7}' \
      "$f" >> defence_bakta_systems.tsv
  done
  echo "   systems $(( $(wc -l < defence_bakta_systems.tsv) - 1 ))"
}

run_conj() {
  echo ""
  echo "== CONJScan"
  mkdir -p conjscan_bakta conj_log_bakta
  one() {
    g="$1"
    [ -s "conjscan_bakta/$g/best_solution.tsv" ] && return 0
    rm -rf "conjscan_bakta/$g"
    macsyfinder --db-type ordered_replicon --sequence-db "faa_bakta/${g}.faa" \
      --models CONJScan/Chromosome all -o "conjscan_bakta/$g" -w 1 \
      > "conj_log_bakta/${g}.log" 2>&1 || true
  }
  export -f one
  ls faa_bakta/*.faa | sed 's|faa_bakta/||; s|\.faa$||' | \
    xargs -P "$JOBS" -n 1 bash -c 'one "$0"'
  echo "   done $(ls -d conjscan_bakta/*/ 2>/dev/null | wc -l)"

  printf "genome_id\tsys_id\tmodel\tn_genes\twholeness\tscore\n" \
    > conjscan_bakta_systems.tsv
  for d in conjscan_bakta/*/; do
    g=$(basename "${d%/}")
    f="$d/best_solution.tsv"
    [ -s "$f" ] || continue
    awk -F'\t' -v G="$g" '
      /^#/ || $1 == "replicon" || NF < 10 { next }
      { n[$6]++; m[$6]=$5; w[$6]=$9; s[$6]=$10 }
      END { for (k in n) print G"\t"k"\t"m[k]"\t"n[k]"\t"w[k]"\t"s[k] }
    ' "$f" >> conjscan_bakta_systems.tsv
  done
  echo "   systems $(( $(wc -l < conjscan_bakta_systems.tsv) - 1 ))"
}

run_anti() {
  echo ""
  echo "== AntiDefenseFinder"
  mkdir -p anti_bakta adf_log_bakta
  one() {
    g="$1"
    [ -s "anti_bakta/$g/${g}_defense_finder_systems.tsv" ] && return 0
    mkdir -p "anti_bakta/$g"
    defense-finder run -A "faa_bakta/${g}.faa" -o "anti_bakta/$g" -w 1 \
      > "adf_log_bakta/${g}.log" 2>&1 || true
  }
  export -f one
  ls faa_bakta/*.faa | sed 's|faa_bakta/||; s|\.faa$||' | \
    xargs -P "$JOBS" -n 1 bash -c 'one "$0"'
  echo "   done $(ls -d anti_bakta/*/ 2>/dev/null | wc -l)"

  printf "genome_id\tsys_id\ttype\tsubtype\tgenes_count\tprotein_in_syst\n" \
    > anti_bakta_systems.tsv
  for d in anti_bakta/*/; do
    g=$(basename "${d%/}")
    f="$d/${g}_defense_finder_systems.tsv"
    [ -s "$f" ] || continue
    awk -F'\t' -v G="$g" 'NR>1 && NF>=8 {print G"\t"$1"\t"$2"\t"$3"\t"$8"\t"$7}' \
      "$f" >> anti_bakta_systems.tsv
  done
  echo "   systems $(( $(wc -l < anti_bakta_systems.tsv) - 1 ))"
}

export JOBS
case "$TOOL" in
  defence) run_defence ;;
  conj)    run_conj ;;
  anti)    run_anti ;;
  all)     run_defence; run_conj; run_anti ;;
  *) echo "unknown tool: $TOOL"; exit 1 ;;
esac

echo ""
echo "== next"
echo "   once all three are done, the counts and coordinate analyses have to be"
echo "   recomputed against these and against bakta_is_positions.tsv"
