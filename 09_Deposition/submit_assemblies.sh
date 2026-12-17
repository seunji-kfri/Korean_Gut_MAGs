#!/usr/bin/env bash
# submit_assemblies.sh
#
# Submit the remaining MAG assemblies to ENA with webin-cli.
#
# All 9,999 samples are registered. Five assemblies went up already during
# testing (SVH5057C36, J0123C77, J0104C62, J0270C15, HY1112C1); those are
# skipped by the done list rather than by name, so a rerun after an
# interruption picks up wherever it stopped.
#
# One genome at a time, no parallelism. The FTP account had a mapping fault
# that ENA has since fixed, and several concurrent sessions is the kind of
# thing that brings it back. Throughput is not the constraint here.
#
# The password comes from the WEBIN_PW environment variable, which must be
# exported before running. Putting it on the command line lets the shell at it,
# and the password contains characters the shell will eat.
#
# usage:
#   read -rs -p "ENA password: " WEBIN_PW; export WEBIN_PW; echo
#   screen -S ena
#   conda activate qiime2-2023.7        # the java that reads the jar
#   bash submit_assemblies.sh
#
# monitor from another shell:
#   wc -l ~/Analysis/CRISPRome/submission/ena_done.tsv
#   grep -c . ~/Analysis/CRISPRome/submission/ena_failed.txt

set -uo pipefail

SUB=~/Analysis/CRISPRome/submission
JAR="$SUB/webin-cli.jar"
MANI="$SUB/ena_manifests_acc"
DONE="$SUB/ena_done.tsv"
FAIL="$SUB/ena_failed.txt"
LOG="$SUB/ena_submit.log"
USER_NAME=Webin-45200

cd "$SUB"
[ -s "$JAR" ] || { echo "webin-cli.jar not found at $JAR"; exit 1; }
[ -d "$MANI" ] || { echo "manifest directory not found"; exit 1; }
[ -n "${WEBIN_PW:-}" ] || { echo "WEBIN_PW is not set. export it first."; exit 1; }

java -version >/dev/null 2>&1 || { echo "no java on PATH"; exit 1; }

[ -f "$DONE" ] || printf "genome_id\tanalysis_accession\n" > "$DONE"
touch "$FAIL"

# genomes already submitted, from the done list and from the five test runs
declare -A SKIP
while IFS=$'\t' read -r g a; do
  [ "$g" = "genome_id" ] && continue
  SKIP["$g"]=1
done < "$DONE"
for g in SVH5057C36 J0123C77 J0104C62 J0270C15 HY1112C1; do SKIP["$g"]=1; done

ALL=$(ls "$MANI"/*.manifest | sed 's|.*/||; s|\.manifest$||' | sort)
TOTAL=$(echo "$ALL" | wc -l)
TODO=0
for g in $ALL; do [ -n "${SKIP[$g]:-}" ] || TODO=$((TODO+1)); done

echo "manifests $TOTAL, already done ${#SKIP[@]}, to submit $TODO"
echo "starting $(date '+%F %T')" | tee -a "$LOG"

n=0; ok=0; bad=0
for g in $ALL; do
  [ -n "${SKIP[$g]:-}" ] && continue
  n=$((n+1))

  out=$(java -jar "$JAR" -context genome -userName "$USER_NAME" \
          -passwordEnv WEBIN_PW -manifest "$MANI/$g.manifest" -submit 2>&1)

  # the accession is the only thing worth keeping from a successful run
  acc=$(echo "$out" | grep -oP 'analysis accession was assigned to the submission: \K\S+' | tr -d '.')
  if [ -n "$acc" ]; then
    printf "%s\t%s\n" "$g" "$acc" >> "$DONE"
    ok=$((ok+1))
  else
    echo "$g" >> "$FAIL"
    {
      echo "=== FAILED $g $(date '+%F %T')"
      echo "$out"
    } >> "$LOG"
    bad=$((bad+1))
    # a failure that is not about this genome, such as the FTP login breaking
    # again, will repeat on every genome after it. stopping after a run of them
    # is better than burning through 9,000 manifests against a dead connection.
    if [ "$bad" -ge 20 ] && [ "$ok" -eq 0 ]; then
      echo "20 failures with no success. stopping; see $LOG" | tee -a "$LOG"
      exit 1
    fi
  fi

  if [ $((n % 50)) -eq 0 ]; then
    echo "$(date '+%F %T')  $n / $TODO   ok $ok   failed $bad" | tee -a "$LOG"
  fi
done

echo "finished $(date '+%F %T')  submitted $ok, failed $bad" | tee -a "$LOG"
echo ""
echo "done list:   $DONE  ($(( $(wc -l < "$DONE") - 1 )) accessions)"
echo "failed list: $FAIL  ($(grep -c . "$FAIL" || echo 0) genomes)"
echo ""
echo "rerunning this script retries only what is in neither list."
