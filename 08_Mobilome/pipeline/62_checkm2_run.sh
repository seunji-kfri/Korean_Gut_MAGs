#!/usr/bin/env bash
# 62_checkm2_run.sh
#
# Re-assesses genome quality with CheckM2 for the 204 subject cohort.
#
# Why: the quality table that was handed to dRep had its genome identifiers
# misassigned. Completeness correlated with genome size at rho 0.20 where a
# correctly assigned table gives 0.54, and as a result 759 of the genomes that
# passed the contamination filter actually exceed it while 674 that were
# excluded actually meet the thresholds.
#
# The bin files are named exactly as the bin identifiers (DT6022C1.fna), so the
# CheckM2 output carries the identifier directly and no renaming step is needed.
# That is what removes the failure mode above.
#
# usage:
#   bash 62_checkm2_run.sh test          # 50 genomes, checks the setup
#   bash 62_checkm2_run.sh run [threads] # the full cohort
#   bash 62_checkm2_run.sh collect       # merge batch outputs into one table

set -u
MODE="${1:-test}"
THREADS="${2:-24}"

BASE="$HOME/Analysis/CRISPRome"
BINS=/kcgmSTO/userdata/MAGs_bigliver/bins_HaLD
OUT="$BASE/checkm2_204"
LIST="$OUT/targets.txt"
EXC="$BASE/excluded_20_pooled.txt"
BATCH=1000

mkdir -p "$OUT"

# ------------------------------------------------------------------ targets
if [ ! -s "$LIST" ]; then
  echo "== building target list =="
  ls -1 "$BINS"/*.fna > "$OUT/_all.txt"
  echo "  all bins: $(wc -l < "$OUT/_all.txt")"
  # the 20 pooled samples are dropped here rather than after dereplication.
  # leaving them in lets a genome from an excluded subject become a cluster
  # representative, which then has to be reassigned afterwards.
  sed 's/$/C/' "$EXC" > "$OUT/_excl_prefix.txt"
  grep -vFf "$OUT/_excl_prefix.txt" "$OUT/_all.txt" > "$LIST"
  echo "  after excluding $(wc -l < "$EXC") pooled samples: $(wc -l < "$LIST")"
  rm -f "$OUT/_all.txt" "$OUT/_excl_prefix.txt"
fi
N=$(wc -l < "$LIST")
echo "targets: $N"

# sanity: the file name must equal the bin identifier
echo "== name check =="
head -3 "$LIST" | while read -r f; do
  b=$(basename "$f" .fna)
  h=$(head -1 "$f" | cut -c1-40)
  echo "  $b  first header: $h"
done

command -v checkm2 >/dev/null 2>&1 || { echo "conda activate checkm2 후 다시"; exit 1; }
checkm2 --version

# ------------------------------------------------------------------ test
if [ "$MODE" = "test" ]; then
  echo
  echo "== test run on 50 genomes =="
  TDIR="$OUT/test"
  rm -rf "$TDIR"; mkdir -p "$TDIR/in"
  shuf -n 50 --random-source=<(yes) "$LIST" | while read -r f; do
    ln -sf "$f" "$TDIR/in/$(basename "$f")"
  done
  start=$(date +%s)
  checkm2 predict --threads "$THREADS" --input "$TDIR/in" \
    --output-directory "$TDIR/out" -x fna --force \
    > "$TDIR/run.log" 2>&1
  rc=$?
  end=$(date +%s)
  if [ $rc -ne 0 ]; then
    echo "실패. 로그 마지막 20줄:"; tail -20 "$TDIR/run.log"; exit 1
  fi
  echo "  50 genomes in $((end-start)) s"
  echo "  전체 $N 개 예상: 약 $(( (end-start) * N / 50 / 60 )) 분"
  echo
  head -3 "$TDIR/out/quality_report.tsv"
  echo
  echo "다음: Rscript 63_checkm2_validate.R $TDIR/out/quality_report.tsv"
  exit 0
fi

# ------------------------------------------------------------------ run
if [ "$MODE" = "run" ]; then
  echo
  echo "== full run in batches of $BATCH =="
  mkdir -p "$OUT/batches"
  split -l "$BATCH" -d -a 3 "$LIST" "$OUT/batches/b"
  nb=$(ls "$OUT/batches"/b* | wc -l)
  echo "  batches: $nb"

  i=0
  for bf in "$OUT/batches"/b*; do
    i=$((i+1))
    tag=$(basename "$bf")
    odir="$OUT/out_$tag"
    # a finished batch is skipped, so an interrupted run can be resumed
    if [ -s "$odir/quality_report.tsv" ]; then
      echo "  [$i/$nb] $tag 이미 완료"
      continue
    fi
    idir="$OUT/in_$tag"
    rm -rf "$idir"; mkdir -p "$idir"
    while read -r f; do
      ln -sf "$f" "$idir/$(basename "$f")"
    done < "$bf"
    echo "  [$i/$nb] $tag 시작 $(date +%H:%M:%S)"
    checkm2 predict --threads "$THREADS" --input "$idir" \
      --output-directory "$odir" -x fna --force \
      > "$OUT/${tag}.log" 2>&1
    if [ ! -s "$odir/quality_report.tsv" ]; then
      echo "    실패. $OUT/${tag}.log 확인"
    fi
    rm -rf "$idir"
  done
  echo "완료. 다음: bash $0 collect"
fi

# ------------------------------------------------------------------ collect
if [ "$MODE" = "collect" ] || [ "$MODE" = "run" ]; then
  echo
  echo "== collecting =="
  MERGED="$OUT/checkm2_quality_204.tsv"
  first=1
  : > "$MERGED"
  for q in "$OUT"/out_b*/quality_report.tsv; do
    [ -s "$q" ] || continue
    if [ "$first" -eq 1 ]; then
      head -1 "$q" >> "$MERGED"; first=0
    fi
    tail -n +2 "$q" >> "$MERGED"
  done
  n=$(( $(wc -l < "$MERGED") - 1 ))
  echo "  rows: $n / targets: $N"
  if [ "$n" -ne "$N" ]; then
    echo "  경고: 수가 맞지 않는다. 실패한 배치를 확인할 것"
  fi
  echo "  저장: $MERGED"
  echo
  echo "다음: Rscript 63_checkm2_validate.R $MERGED"
fi
