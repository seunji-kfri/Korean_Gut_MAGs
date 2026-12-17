#!/usr/bin/env bash
# phase2_conjscan.sh
#
# CONJScan on the 1,909 strains the within-species comparison uses.
#
# The set is defined by phase6_candidate_strains.csv: strains with N50 >= 500 kb
# belonging to species that have at least five such strains. 138 species. The
# contiguity threshold is what ICE detection needs and the species threshold is
# what the within-species contrast needs; both were fixed before any of this was
# counted (DECISION_RULES.md).
#
# minion-super is shared. The default of 6 parallel jobs is deliberately low —
# check the load before raising it, and remember VirSorter2 or anything else may
# be running. Each job is a single macsyfinder process; the tool does not
# parallelise a single genome usefully, so the parallelism is across genomes.
#
# Interrupting is safe. Genomes with a finished best_solution.tsv are skipped, so
# rerunning picks up where it stopped.
#
# usage: bash phase2_conjscan.sh [parallel_jobs]
#   check first:  uptime   (load should leave room)
#   monitor:      ls -d conjscan/*/ | wc -l

set -euo pipefail
JOBS="${1:-6}"
ROOT=~/Analysis/CRISPRome
LIST="$ROOT/analysis/rework/function_204/phase6_candidate_strains.csv"
HYB=/kcgmSTO/userdata/MAGs/hybrid/annotation
LIV=/kcgmSTO/userdata/MAGs_liver_disease/annotation
WORK="$ROOT/phase2"

cd "$ROOT"
mkdir -p "$WORK/faa" "$WORK/conjscan" "$WORK/conj_log"
cd "$WORK"

echo "== load before starting"
uptime
echo ""
echo "parallel jobs: $JOBS"
echo "press Ctrl-C within 5 seconds to abort"
sleep 5

## ------------------------------------------------------------ 1. inputs ----
echo ""
echo "== 1. gathering protein FASTA"
# Prokka wrote these. Subject ids starting with J are the healthy cohort,
# everything else is MASLD (PATHS.md).
n=0; miss=0
while IFS=, read -r gid rest; do
  [ "$gid" = "genome_id" ] && continue
  [ -f "faa/${gid}.faa" ] && { n=$((n+1)); continue; }
  subj="${gid%C*}"
  case "$gid" in
    J*) base="$HYB" ;;
    *)  base="$LIV" ;;
  esac
  src="$base/$subj/${gid}.prokka/${gid}.faa"
  [ -f "$src" ] || { other=$([ "$base" = "$HYB" ] && echo "$LIV" || echo "$HYB");
                     src="$other/$subj/${gid}.prokka/${gid}.faa"; }
  [ -f "$src" ] || { miss=$((miss+1)); echo "   missing: $gid"; continue; }
  cp "$src" "faa/${gid}.faa"
  n=$((n+1))
done < "$LIST"
echo "   have $n, missing $miss"
[ "$n" -eq 0 ] && exit 1

## ------------------------------------------------------------- 2. run ----
echo ""
echo "== 2. CONJScan"
todo=$(ls faa/*.faa | sed 's|faa/||; s|\.faa$||' | \
       while read g; do [ -s "conjscan/$g/best_solution.tsv" ] || echo "$g"; done | wc -l)
echo "   $todo to do of $n"

# macsyfinder refuses a non-empty output directory, so the log goes beside it.
run_one() {
  g="$1"
  [ -s "conjscan/$g/best_solution.tsv" ] && return 0
  rm -rf "conjscan/$g"
  macsyfinder --db-type ordered_replicon --sequence-db "faa/${g}.faa" \
    --models CONJScan/Chromosome all -o "conjscan/$g" -w 1 \
    > "conj_log/${g}.log" 2>&1 || true
}
export -f run_one

ls faa/*.faa | sed 's|faa/||; s|\.faa$||' | \
  xargs -P "$JOBS" -n 1 bash -c 'run_one "$0"'

done_n=$(ls -d conjscan/*/ 2>/dev/null | wc -l)
echo "   finished $done_n"

## --------------------------------------------------------- 3. collect ----
echo ""
echo "== 3. collecting"
# one row per system. sys_id (col 6) identifies it, model_fqn (col 5) names the
# model, sys_wholeness (col 9) is the fraction of the model's genes found.
printf "genome_id\tsys_id\tmodel\tn_genes\twholeness\tscore\n" > conjscan_systems.tsv
for d in conjscan/*/; do
  g=$(basename "${d%/}")
  f="$d/best_solution.tsv"
  [ -s "$f" ] || continue
  awk -F'\t' -v G="$g" '
    /^#/ || $1 == "replicon" || NF < 10 { next }
    { n[$6]++; model[$6] = $5; whole[$6] = $9; score[$6] = $10 }
    END { for (s in n) print G "\t" s "\t" model[s] "\t" n[s] "\t" whole[s] "\t" score[s] }
  ' "$f" >> conjscan_systems.tsv
done
echo "   systems: $(( $(wc -l < conjscan_systems.tsv) - 1 ))"

## ---------------------------------------------------------- 4. summary ----
echo ""
echo "== 4. summary"
Rscript - <<'EOF'
suppressPackageStartupMessages(library(data.table))
ROOT <- path.expand("~/Analysis/CRISPRome")
m <- fread(file.path(ROOT, "analysis/rework/function_204/phase6_candidate_strains.csv"))
f <- "conjscan_systems.tsv"
if (!file.exists(f) || file.size(f) < 50) { cat("nothing called\n"); quit(status = 0) }
s <- fread(f)
s[, model_short := sub("^.*/", "", model)]

cat("\n-- by model --\n")
print(s[, .(n = .N, genomes = uniqueN(genome_id),
            genes_median = as.double(median(n_genes)),
            wholeness = as.double(round(median(wholeness), 2)))
        , by = model_short][order(-n)])

# MOB alone is a relaxase with loner=1 in the model, so it fires on a single
# gene. The T4SS models are the ones that require an apparatus.
for (lab in c("all systems", "wholeness >= 0.7", "T4SS models only")) {
  x <- switch(lab,
    "all systems"      = s,
    "wholeness >= 0.7" = s[wholeness >= 0.7],
    "T4SS models only" = s[grepl("^T4SS", model_short)])
  cnt <- x[, .(n_sys = .N), by = genome_id]
  d <- merge(m, cnt, by = "genome_id", all.x = TRUE)
  d[is.na(n_sys), n_sys := 0L]
  cat(sprintf("\n%-18s carriage %.0f%%, mean %.2f per genome, N50 rho %+.3f\n",
      lab, 100 * mean(d$n_sys > 0), mean(d$n_sys),
      cor(d$N50, d$n_sys, method = "spearman")))
}

cat("\nreference: ICEs reported in 10-25% of gut bacterial genomes\n")
cat("feasibility test on 155 genomes gave 35% at wholeness >= 0.7\n")

cnt <- s[, .(ice_sys = .N, ice_genes = sum(n_genes)), by = genome_id]
cnt7 <- s[wholeness >= 0.7, .(ice_sys_strict = .N), by = genome_id]
out <- merge(merge(m, cnt, by = "genome_id", all.x = TRUE),
             cnt7, by = "genome_id", all.x = TRUE)
for (c in c("ice_sys", "ice_genes", "ice_sys_strict")) out[is.na(get(c)), (c) := 0L]
fwrite(out, file.path(ROOT, "analysis/rework/function_204/phase2_ice_counts.csv"))
cat("\nwritten: phase2_ice_counts.csv\n")
EOF
