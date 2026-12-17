#!/usr/bin/env bash
# 70_checkm2_longshort.sh
#
# Runs CheckM2 on the long-only and short-only bins so that the assembly
# strategy comparison in Fig1b rests on the same quality table as the rest of
# the paper.
#
# The hybrid catalog was rebuilt after the quality table handed to dRep was
# found to have misassigned genome identifiers. Leaving Fig1b on the old table
# would compare a rebuilt catalog against two that were not.
#
# Bin file names already carry the identifier (J0003C1.fna), as they do for the
# hybrid set, so no renaming step is needed and the failure mode that caused the
# rebuild cannot recur here.
#
# usage:
#   bash 70_checkm2_longshort.sh check          # target counts only
#   bash 70_checkm2_longshort.sh run [threads]
#   bash 70_checkm2_longshort.sh collect

set -u
MODE="${1:-check}"
THREADS="${2:-40}"

BASE="$HOME/Analysis/CRISPRome"
EXC="$BASE/excluded_20_pooled.txt"
OUT="$BASE/checkm2_longshort"
BATCH=1000
mkdir -p "$OUT"

declare -A SET
SET[long]="/kcgmSTO/userdata/MAGs/long_only/merged/bins /kcgmSTO/userdata/MAGs_liver_disease/long_only/merged/bins"
SET[short]="/kcgmSTO/userdata/MAGs/short_only/merged/bins /kcgmSTO/userdata/MAGs_liver_disease/short_only/merged/bins"

for k in long short; do
  L="$OUT/targets_${k}.txt"
  if [ ! -s "$L" ]; then
    : > "$OUT/_all_${k}.txt"
    for d in ${SET[$k]}; do
      ls -1 "$d"/*.fna >> "$OUT/_all_${k}.txt" 2>/dev/null
    done
    # the 20 pooled samples are dropped here, as in the hybrid run
    sed 's/$/C/' "$EXC" > "$OUT/_ex.txt"
    grep -vFf "$OUT/_ex.txt" "$OUT/_all_${k}.txt" > "$L"
    rm -f "$OUT/_all_${k}.txt" "$OUT/_ex.txt"
  fi
  echo "[$k] targets: $(wc -l < "$L")"
done

[ "$MODE" = "check" ] && { echo; echo "실행: bash $0 run 40"; exit 0; }

if [ "$MODE" = "run" ]; then
  command -v checkm2 >/dev/null 2>&1 || { echo "conda activate checkm2 후 다시"; exit 1; }
  checkm2 --version
  for k in long short; do
    L="$OUT/targets_${k}.txt"
    mkdir -p "$OUT/batches_${k}"
    split -l "$BATCH" -d -a 3 "$L" "$OUT/batches_${k}/b"
    nb=$(ls "$OUT/batches_${k}"/b* | wc -l)
    echo "===== $k : $nb batches ====="
    i=0
    for bf in "$OUT/batches_${k}"/b*; do
      i=$((i+1)); tag=$(basename "$bf"); odir="$OUT/out_${k}_$tag"
      if [ -s "$odir/quality_report.tsv" ]; then
        echo "  [$i/$nb] $tag 완료됨"; continue
      fi
      idir="$OUT/in_${k}_$tag"; rm -rf "$idir"; mkdir -p "$idir"
      while read -r f; do ln -sf "$f" "$idir/$(basename "$f")"; done < "$bf"
      echo "  [$i/$nb] $tag $(date +%H:%M:%S)"
      checkm2 predict --threads "$THREADS" --input "$idir" \
        --output-directory "$odir" -x fna --force > "$OUT/${k}_${tag}.log" 2>&1
      rm -rf "$idir"
    done
  done
fi

if [ "$MODE" = "collect" ] || [ "$MODE" = "run" ]; then
  echo
  for k in long short; do
    M="$OUT/checkm2_quality_${k}.tsv"; first=1; : > "$M"
    for q in "$OUT"/out_${k}_b*/quality_report.tsv; do
      [ -s "$q" ] || continue
      [ "$first" -eq 1 ] && { head -1 "$q" >> "$M"; first=0; }
      tail -n +2 "$q" >> "$M"
    done
    n=$(( $(wc -l < "$M") - 1 ))
    echo "[$k] $n / $(wc -l < "$OUT/targets_${k}.txt")  -> $M"

    # dRep needs genome,completeness,contamination with the file name as key
    awk -F'\t' 'NR==1{next}{printf "%s.fna,%s,%s\n",$1,$2,$3}' "$M" \
      > "$BASE/inputs/genomeInfo_checkm2_${k}.csv.tmp"
    (echo "genome,completeness,contamination"; cat "$BASE/inputs/genomeInfo_checkm2_${k}.csv.tmp") \
      > "$BASE/inputs/genomeInfo_checkm2_${k}.csv"
    rm -f "$BASE/inputs/genomeInfo_checkm2_${k}.csv.tmp"
    cp "$OUT/targets_${k}.txt" "$BASE/inputs/drep_genomes_${k}.lst"
    echo "     dRep 입력: inputs/genomeInfo_checkm2_${k}.csv, inputs/drep_genomes_${k}.lst"
  done
  echo
  echo "다음: dRep 을 hybrid 와 같은 파라미터로 두 세트에 돌린다"
  echo "  -l 50000 -comp 50 -con 10 --S_algorithm skani -pa 0.9 -nc 0.3 -sa 0.95 / 0.99"
fi
