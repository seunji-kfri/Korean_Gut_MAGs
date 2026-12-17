#!/usr/bin/env bash
# submit_single_contig.sh
#
# Submit the MAGs that ENA rejected for having one contig.
#
# webin-cli refuses a CONTIG-type assembly with fewer than two sequences. The 64
# genomes this affects are the best-assembled ones in the catalogue, with a
# median completeness near 100%, so excluding them would mean leaving out
# exactly the genomes a reader would most want. Declaring the single sequence in
# a chromosome list satisfies the requirement.
#
# The list has three columns: the FASTA sequence name, an object name, and the
# chromosome type. A fourth column is read as the organelle location, not as
# topology, and "linear" there fails validation. Three columns is correct for a
# bacterial chromosome.
#
# Naming the sequence a chromosome asserts more than a MAG strictly supports:
# binning does not establish that the molecule is complete or closed. The
# alternative was to exclude them, which asserts less but loses the data. The
# manuscript should say plainly that single-contig MAGs were deposited with a
# chromosome list to meet the archive's requirements.
#
# J0745C19 went up during testing and is skipped.
#
# usage:
#   conda activate qiime2-2023.7
#   read -rs -p "ENA password: " WEBIN_PW; export WEBIN_PW; echo
#   bash submit_single_contig.sh

set -uo pipefail

SUB=~/Analysis/CRISPRome/submission
JAR="$SUB/webin-cli.jar"
MANI="$SUB/ena_manifests_acc"
CHR="$SUB/chromosome_lists"
MANI2="$SUB/ena_manifests_chr"
DONE="$SUB/ena_done.tsv"
FAIL="$SUB/ena_failed_chr.txt"
LOG="$SUB/ena_submit_chr.log"
USER_NAME=Webin-45200

cd "$SUB"
[ -n "${WEBIN_PW:-}" ] || { echo "WEBIN_PW is not set"; exit 1; }
mkdir -p "$CHR" "$MANI2"
touch "$FAIL"

# the genomes that failed validation for sequence count, taken from the reports
# rather than from a hand-written list
mapfile -t TARGETS < <(
  for g in $(cat "$SUB/ena_failed.txt"); do
    r="$MANI/genome/$g/validate/webin-cli.report"
    [ -s "$r" ] && grep -q "Minimum number of sequences" "$r" && echo "$g"
  done | sort -u)

echo "single-contig genomes to submit: ${#TARGETS[@]}"
echo "starting $(date '+%F %T')" | tee -a "$LOG"

n=0; ok=0; bad=0
for g in "${TARGETS[@]}"; do
  grep -qP "^$g\t" "$DONE" && continue
  [ "$g" = "J0745C19" ] && continue
  n=$((n+1))

  fna="$SUB/mag_fasta/$g.fna.gz"
  [ -s "$fna" ] || { echo "$g  (no fasta)" >> "$FAIL"; bad=$((bad+1)); continue; }

  # the sequence name has to match the FASTA header exactly
  seq=$(zcat "$fna" | awk '/^>/{sub(/^>/,""); sub(/ .*/,""); print; exit}')
  [ -n "$seq" ] || { echo "$g  (no header)" >> "$FAIL"; bad=$((bad+1)); continue; }

  nseq=$(zcat "$fna" | grep -c '^>')
  if [ "$nseq" -ne 1 ]; then
    echo "$g  ($nseq sequences, not 1)" >> "$FAIL"; bad=$((bad+1)); continue
  fi

  printf "%s\tchr1\tChromosome\n" "$seq" | gzip > "$CHR/$g.chrlist.gz"
  { cat "$MANI/$g.manifest"
    printf "CHROMOSOME_LIST\t%s/%s.chrlist.gz\n" "$CHR" "$g"
  } > "$MANI2/$g.manifest"

  out=$(java -jar "$JAR" -context genome -userName "$USER_NAME" \
          -passwordEnv WEBIN_PW -manifest "$MANI2/$g.manifest" -submit 2>&1)
  acc=$(echo "$out" | grep -oP 'analysis accession was assigned to the submission: \K\S+' | tr -d '.')

  if [ -n "$acc" ]; then
    printf "%s\t%s\n" "$g" "$acc" >> "$DONE"
    ok=$((ok+1))
    echo "  $g  $acc"
  else
    echo "$g" >> "$FAIL"
    { echo "=== FAILED $g $(date '+%F %T')"; echo "$out"; } >> "$LOG"
    bad=$((bad+1))
    echo "  $g  FAILED"
  fi
done

echo "" | tee -a "$LOG"
echo "finished $(date '+%F %T')  submitted $ok, failed $bad" | tee -a "$LOG"
echo "done list now holds $(( $(wc -l < "$DONE") - 1 )) accessions"
[ "$bad" -gt 0 ] && echo "failures listed in $FAIL, details in $LOG"
exit 0
