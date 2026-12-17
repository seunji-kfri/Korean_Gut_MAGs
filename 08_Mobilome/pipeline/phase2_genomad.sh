#!/usr/bin/env bash
# phase2_genomad.sh
#
# geNomad on the 1,909 strains the within-species comparison uses.
#
# Default score cutoff, not --relaxed. The feasibility test ran both: --relaxed
# gave 1.90 to 4.15 calls per genome depending on contiguity, correlated with N50
# at -0.221, and CheckV returned Not-determined for 20% of them. The default gave
# 1.67 to 1.96 across the same strata, N50 correlation -0.090, and 9%
# Not-determined. The pig gut study this design most resembles reports 1.43
# prophages per genome.
#
# CheckV runs afterwards on all calls at once, which is much faster than per
# genome. Its completeness estimate is reported alongside the counts rather than
# used as a filter: filtering at 50% turned the N50 correlation from -0.090 to
# +0.240, trading an overestimate for an underestimate. The unfiltered count is
# the one that does not track assembly quality.
#
# minion-super is shared. Six parallel jobs is the default and is deliberately
# low. geNomad wants several threads per genome, so this is 6 x 4 = 24 of 52
# cores, leaving room. Check uptime before raising it.
#
# Interrupting is safe; finished genomes are skipped.
#
# usage: bash phase2_genomad.sh [parallel_jobs] [threads_each]
#   check first:  uptime
#   monitor:      ls -d genomad/*/ | wc -l

set -euo pipefail
JOBS="${1:-6}"
THREADS="${2:-4}"
ROOT=~/Analysis/CRISPRome
LIST="$ROOT/analysis/rework/function_204/phase6_candidate_strains.csv"
REPS="$ROOT/catalog_rebuild/representative_genomes"
HYB=/kcgmSTO/userdata/MAGs/hybrid/annotation
LIV=/kcgmSTO/userdata/MAGs_liver_disease/annotation
GDB="${GENOMAD_DB:-$HOME/database/genomad_db}"
WORK="$ROOT/phase2"

cd "$ROOT"
mkdir -p "$WORK/fna" "$WORK/genomad" "$WORK/genomad_log"
cd "$WORK"
[ -d "$GDB" ] || { echo "geNomad DB not found: $GDB"; exit 1; }

echo "== load before starting"
uptime
echo ""
echo "parallel jobs: $JOBS, threads each: $THREADS  (= $((JOBS * THREADS)) cores)"
echo "press Ctrl-C within 5 seconds to abort"
sleep 5

## ------------------------------------------------------------ 1. inputs ----
echo ""
echo "== 1. gathering contigs"
# Representative genomes are in catalog_rebuild; the rest come from the Prokka
# directories. Subject ids starting with J are healthy, everything else MASLD.
n=0; miss=0
while IFS=, read -r gid rest; do
  [ "$gid" = "genome_id" ] && continue
  [ -f "fna/${gid}.fna" ] && { n=$((n+1)); continue; }
  src="$REPS/${gid}.fna"
  if [ ! -f "$src" ]; then
    subj="${gid%C*}"
    case "$gid" in
      J*) base="$HYB" ;;
      *)  base="$LIV" ;;
    esac
    src="$base/$subj/${gid}.prokka/${gid}.fna"
    [ -f "$src" ] || { other=$([ "$base" = "$HYB" ] && echo "$LIV" || echo "$HYB");
                       src="$other/$subj/${gid}.prokka/${gid}.fna"; }
  fi
  [ -f "$src" ] || { miss=$((miss+1)); echo "   missing: $gid"; continue; }
  cp "$src" "fna/${gid}.fna"
  n=$((n+1))
done < "$LIST"
echo "   have $n, missing $miss"
[ "$n" -eq 0 ] && exit 1

## ------------------------------------------------------------- 2. run ----
echo ""
echo "== 2. geNomad"
todo=$(ls fna/*.fna | sed 's|fna/||; s|\.fna$||' | \
       while read g; do
         [ -f "genomad/$g/${g}_summary/${g}_virus_summary.tsv" ] || echo "$g"
       done | wc -l)
echo "   $todo to do of $n"
echo "   at roughly 2.5 min each this is about $(( todo * 25 / JOBS / 10 / 60 )) hours"

export GDB THREADS
run_one() {
  g="$1"
  [ -f "genomad/$g/${g}_summary/${g}_virus_summary.tsv" ] && return 0
  rm -rf "genomad/$g"
  genomad end-to-end --cleanup --threads "$THREADS" \
    "fna/${g}.fna" "genomad/$g" "$GDB" \
    > "genomad_log/${g}.log" 2>&1 || echo "   failed: $g"
}
export -f run_one

ls fna/*.fna | sed 's|fna/||; s|\.fna$||' | \
  xargs -P "$JOBS" -n 1 bash -c 'run_one "$0"'

done_n=$(ls -d genomad/*/ 2>/dev/null | wc -l)
echo "   finished $done_n"

## --------------------------------------------------------- 3. collect ----
echo ""
echo "== 3. collecting"
printf "genome_id\tn_provirus\tprovirus_bp\tn_plasmid\tplasmid_bp\n" > genomad_counts.tsv
for d in genomad/*/; do
  g=$(basename "${d%/}")
  pv="$d/${g}_summary/${g}_virus_summary.tsv"
  pl="$d/${g}_summary/${g}_plasmid_summary.tsv"
  nv=0; bv=0; np=0; bp=0
  if [ -f "$pv" ]; then
    nv=$(awk 'NR>1' "$pv" | wc -l)
    bv=$(awk -F'\t' 'NR>1 {s+=$2} END {print s+0}' "$pv")
  fi
  if [ -f "$pl" ]; then
    np=$(awk 'NR>1' "$pl" | wc -l)
    bp=$(awk -F'\t' 'NR>1 {s+=$2} END {print s+0}' "$pl")
  fi
  printf "%s\t%s\t%s\t%s\t%s\n" "$g" "$nv" "$bv" "$np" "$bp" >> genomad_counts.tsv
done
echo "   genomes: $(( $(wc -l < genomad_counts.tsv) - 1 ))"

## ----------------------------------------------------------- 4. CheckV ----
echo ""
echo "== 4. CheckV"
echo "   (needs the checkv environment; run this part separately if it fails)"
: > all_virus.fna
for d in genomad/*/; do
  g=$(basename "${d%/}")
  f="$d/${g}_summary/${g}_virus.fna"
  [ -s "$f" ] || continue
  awk -v G="$g" '/^>/ {sub(/^>/, ">" G "|"); print; next} {print}' "$f" >> all_virus.fna
done
echo "   sequences: $(grep -c '^>' all_virus.fna || echo 0)"

CVDB="${CHECKVDB:-$(ls -d ~/database/checkv-db-* 2>/dev/null | head -1)}"
if command -v checkv >/dev/null 2>&1 && [ -s all_virus.fna ] && \
   [ ! -f checkv_out/quality_summary.tsv ]; then
  checkv end_to_end all_virus.fna checkv_out -t 16 -d "$CVDB" \
    > checkv.log 2>&1 || echo "   CheckV failed, see checkv.log"
fi

## ---------------------------------------------------------- 5. summary ----
echo ""
echo "== 5. summary"
Rscript - <<'EOF'
suppressPackageStartupMessages(library(data.table))
ROOT <- path.expand("~/Analysis/CRISPRome")
m <- fread(file.path(ROOT, "analysis/rework/function_204/phase6_candidate_strains.csv"))
g <- fread("genomad_counts.tsv")
d <- merge(m, g, by = "genome_id", all.x = TRUE)
for (c in c("n_provirus", "provirus_bp", "n_plasmid", "plasmid_bp"))
  d[is.na(get(c)), (c) := 0]

cat(sprintf("\nprophage: mean %.2f per genome, %.2f per Mb, %.0f%% carry one\n",
    mean(d$n_provirus), mean(d$n_provirus / d$mb), 100 * mean(d$n_provirus > 0)))
cat(sprintf("  median call length %.1f kb\n",
    d[n_provirus > 0, median(provirus_bp / n_provirus)] / 1e3))
cat(sprintf("  N50 correlation %+.3f\n",
    cor(d$N50, d$n_provirus, method = "spearman")))
cat("  reference: pig gut study reports 1.43 per genome\n")

cat(sprintf("\nplasmid: mean %.2f, N50 correlation %+.3f\n",
    mean(d$n_plasmid), cor(d$N50, d$n_plasmid, method = "spearman")))
cat("  not used: 93% of the most contiguous genomes had none in the\n")
cat("  feasibility test, and binning does not recover plasmid contigs\n")

if (file.exists("checkv_out/quality_summary.tsv")) {
  cv <- fread("checkv_out/quality_summary.tsv"); setnames(cv, make.names(names(cv)))
  cv[, genome_id := sub("[|].*$", "", contig_id)]
  cv[, comp := as.numeric(completeness)][is.na(comp), comp := 0]
  cat("\nCheckV quality of the calls\n")
  print(cv[, .(n = .N, len_kb = as.double(round(median(contig_length) / 1e3, 1)))
           , by = checkv_quality][order(-n)])
  s50 <- cv[comp >= 50, .(n_pv50 = .N), by = genome_id]
  d <- merge(d, s50, by = "genome_id", all.x = TRUE)
  d[is.na(n_pv50), n_pv50 := 0L]
  cat(sprintf("\nat completeness >= 50%%: mean %.2f, N50 correlation %+.3f\n",
      mean(d$n_pv50), cor(d$N50, d$n_pv50, method = "spearman")))
  cat("  reported alongside, not used as a filter (DECISION_RULES.md 8-2)\n")
}

fwrite(d, file.path(ROOT, "analysis/rework/function_204/phase2_prophage_counts.csv"))
cat("\nwritten: phase2_prophage_counts.csv\n")
EOF
