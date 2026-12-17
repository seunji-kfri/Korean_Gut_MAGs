#!/usr/bin/env bash
# 66_skani_rerun.sh
#
# Re-runs the skani matching against UHGG and HRGM2 for the rebuilt catalog.
#
# 65_rebuild_external.sh called scripts 30 and 31 in compare mode, and those
# reused the existing skani_hits.tsv instead of matching the new
# representatives. The evidence is that the hit counts came back identical
# (30,201 rows for HRGM2, 1,185 matches) with only the denominator changing from
# 1,466 to 1,410. Representatives that entered the catalog in the rebuild are
# absent from those tables entirely.
#
# This runs skani directly so the reference lists and the query set are both
# explicit, then hands off to 32_catalog_overlap.R for the tables.
#
# usage: bash 66_skani_rerun.sh [threads]

set -u
THREADS="${1:-16}"

BASE="$HOME/Analysis/CRISPRome"
CAT="$BASE/catalog_rebuild"
LIVE="$CAT/representative_genomes"
UHGG="$HOME/database/UHGG"
HRGM="$HOME/database/HRGM2"
STAMP=$(date +%Y%m%d)

say() { printf "%s\n" "$*"; }
hr()  { printf "\n===== %s =====\n" "$*"; }

command -v skani >/dev/null 2>&1 || { say "skani 를 찾을 수 없다"; exit 1; }
skani --version 2>&1 | head -1

hr "0. 질의 집합"
NQ=$(ls "$LIVE"/*.fna 2>/dev/null | wc -l)
say "대표: $NQ"
[ "$NQ" -gt 100 ] || { say "대표 수가 이상하다. 65번이 디렉터리를 바꿨는지 확인"; exit 1; }
ls -1 "$LIVE"/*.fna > "$CAT/query_list_new.txt"

hr "1. 참조 목록"
build_ref() {
  local dir="$1" out="$2" nm="$3"
  if [ -s "$out" ]; then
    say "  [$nm] 기존 목록 사용: $(wc -l < "$out") 개"
    return
  fi
  find "$dir" -name "*.fna" -o -name "*.fna.gz" 2>/dev/null | sort > "$out"
  say "  [$nm] 목록 생성: $(wc -l < "$out") 개"
}
build_ref "$UHGG" "$CAT/ref_uhgg.txt" UHGG
build_ref "$HRGM" "$CAT/ref_hrgm2.txt" HRGM2

for f in "$CAT/ref_uhgg.txt" "$CAT/ref_hrgm2.txt"; do
  if [ ! -s "$f" ]; then
    say "참조 목록이 비었다: $f"
    say "  UHGG 와 HRGM2 유전체 경로를 확인할 것"
    exit 1
  fi
done

hr "2. skani dist"
# Scripts 30 and 31 used --min-af 50 -s 90. The screening ANI stays at 90, well
# below the 95 we judge on, but the alignment fraction floor is lowered from 50
# to 20: overlap is called at 30% in either direction, and a floor of 50 removes
# the pairs that decision is meant to cover. Counts will therefore differ from
# the earlier tables for that reason as well as because the representatives
# changed.
# the old tables are kept rather than overwritten, so the previous state can be
# recovered if anything here goes wrong
for nm in uhgg hrgm2; do
  OLD="$CAT/${nm}_skani_hits.tsv"
  [ -s "$OLD" ] && cp -n "$OLD" "$CAT/${nm}_skani_hits_old_$STAMP.tsv"
done

date
say "  [UHGG] 시작"
skani dist --ql "$CAT/query_list_new.txt" --rl "$CAT/ref_uhgg.txt" \
  -t "$THREADS" --min-af 20 -s 90 -o "$CAT/uhgg_skani_hits.tsv"
say "  [UHGG] $(wc -l < "$CAT/uhgg_skani_hits.tsv") 행"
date

say "  [HRGM2] 시작"
skani dist --ql "$CAT/query_list_new.txt" --rl "$CAT/ref_hrgm2.txt" \
  -t "$THREADS" --min-af 20 -s 90 -o "$CAT/hrgm2_skani_hits.tsv"
say "  [HRGM2] $(wc -l < "$CAT/hrgm2_skani_hits.tsv") 행"
date

# 30 and 31 also look for the tables under the database directories, so both
# locations are kept in step
cp -f "$CAT/uhgg_skani_hits.tsv"  "$UHGG/skani_hits.tsv"  2>/dev/null || true
cp -f "$CAT/hrgm2_skani_hits.tsv" "$HRGM/skani_hits.tsv"  2>/dev/null || true

hr "3. 중복 집계"
Rscript "$BASE/32_catalog_overlap.R" 2>&1 | tail -40
date

hr "4. barrnap 과 짝지은 비교"
rm -f "$CAT/rrna_qc/targets.txt" "$CAT/rrna_qc/targets_bac.txt" \
      "$CAT/rrna_qc/targets_arc.txt"
bash "$BASE/33b_paired_quality.sh" run "$THREADS" 2>&1 | tail -30
date
Rscript "$BASE/34b_paired_quality.R" 2>&1 | tail -60
date

hr "완료"
say "확인할 것"
say "  1. skani 행 수가 이전(UHGG 21,822 / HRGM2 30,201)과 달라졌는가"
say "     같으면 여전히 옛 결과를 쓰고 있다는 뜻이다"
say "  2. 일치 수가 1,410 대비 몇 개인가"
say "  3. 짝지은 비교의 짝 수와 16S 격차"
