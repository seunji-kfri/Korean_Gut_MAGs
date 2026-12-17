#!/usr/bin/env bash
# 30_uhgg_download_compare.sh
#
# UHGG(Unified Human Gastrointestinal Genome) v2.0.2 의 species representative 4,744개를
# 내려받아 우리 대표 1,466개와 종 수준(95% ANI, 85% AF)으로 맞춘다.
#
# 전체 289,232 유전체가 아니라 대표만 받으므로 수 GB 수준이다.
#
# 실행:
#   bash 30_uhgg_download_compare.sh meta      # 메타데이터만 받아 규모 확인
#   bash 30_uhgg_download_compare.sh download  # 대표 유전체 내려받기
#   bash 30_uhgg_download_compare.sh compare   # skani 매칭

set -u
MODE="${1:-meta}"
BASE="$HOME/Analysis/CRISPRome"
UH="$HOME/database/UHGG"          # DB 는 프로젝트 밖 공용 위치에 둔다
OUTDIR="$BASE/catalog_rebuild"    # 비교 결과는 프로젝트 안으로
FTP="https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2"
REPDIR="$BASE/catalog_rebuild/representative_genomes"
WORK="$UH"
mkdir -p "$UH/genomes" "$OUTDIR"

# ---------------------------------------------------------------- meta
if [ "$MODE" = "meta" ] || [ ! -s "$UH/genomes-all_metadata.tsv" ]; then
  echo "===== 메타데이터 ====="
  wget -c -O "$UH/genomes-all_metadata.tsv" "$FTP/genomes-all_metadata.tsv"
  echo "행 수: $(( $(wc -l < "$UH/genomes-all_metadata.tsv") - 1 ))"
  echo "컬럼:"; head -1 "$UH/genomes-all_metadata.tsv" | tr '\t' '\n' | nl | head -25
  # Genome 과 Species_rep 이 같은 행이 대표
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="Genome")g=i; if($i=="Species_rep")s=i;
                    if($i ~ /FTP_download/)f=i} print g, s, f > "/dev/stderr"; next}
              $g==$s {print $g"\t"$f}' "$UH/genomes-all_metadata.tsv" > "$UH/reps_urls.tsv"
  echo "species representative: $(wc -l < "$UH/reps_urls.tsv") 개 (4,744 이면 정상)"
  head -2 "$UH/reps_urls.tsv"
fi
[ "$MODE" = "meta" ] && { echo; echo "다음: bash $0 download"; exit 0; }

# ---------------------------------------------------------------- download
if [ "$MODE" = "download" ]; then
  JOBS="${2:-8}"
  echo "===== 대표 유전체 내려받기 (병렬 $JOBS) ====="
  # all_genomes 폴더에는 fna 가 없고 gff.gz 만 있다.
  # species_catalogue 쪽에 fna 가 있으면 그게 가볍다. 먼저 시도하고 없으면 gff 에서 뽑는다.
  get_one() {
    acc="$1"; url="$2"; dest="$3"; ftp="$4"
    out="$dest/${acc}.fna"
    [ -s "$out" ] && return 0
    d1="${acc:0:11}"
    if wget -q -O "$out" "$ftp/species_catalogue/$d1/$acc/genome/${acc}.fna" && [ -s "$out" ]; then
      return 0
    fi
    rm -f "$out"
    u=$(echo "$url" | sed 's|^ftp://|https://|; s|/v2\.0/|/v2.0.2/|')
    tmp=$(mktemp)
    if wget -q -O "$tmp" "$u" && [ -s "$tmp" ]; then
      zcat "$tmp" | awk 'f{print} /^##FASTA/{f=1}' > "$out"
      rm -f "$tmp"
      [ -s "$out" ] || { rm -f "$out"; echo "빈 결과: $acc" >&2; return 1; }
    else
      rm -f "$tmp"; echo "실패: $acc" >&2; return 1
    fi
  }
  export -f get_one
  awk -F'\t' '{print $1"\t"$2}' "$UH/reps_urls.tsv" | \
    xargs -P "$JOBS" -n 1 -d '\n' bash -c \
      'IFS=$'"'"'\t'"'"' read -r a u <<< "$0"; get_one "$a" "$u" "'"$UH/genomes"'" "'"$FTP"'"'
  echo "완료: $(ls -1 "$UH/genomes" | wc -l) / 4744 개, $(du -sh "$UH/genomes" | cut -f1)"
  echo "빠진 것이 있으면 같은 명령을 다시 실행하면 이어서 받는다."
  exit 0
fi

# ---------------------------------------------------------------- compare
if [ "$MODE" = "compare" ]; then
  command -v skani >/dev/null 2>&1 || { echo "skani 없음: conda install -y -c bioconda skani"; exit 1; }
  echo "===== skani 매칭 ====="
  ls -1 "$UH/genomes"/*.fna > "$WORK/ref_list.txt"
  ls -1 "$REPDIR"/*.fna > "$WORK/query_list.txt"
  echo "ref $(wc -l < "$WORK/ref_list.txt") / query $(wc -l < "$WORK/query_list.txt")"

  skani dist --ql "$WORK/query_list.txt" --rl "$WORK/ref_list.txt" \
    -o "$OUTDIR/uhgg_skani_hits.tsv" -t 16 --min-af 50 -s 90

  echo
  echo "hit 행: $(( $(wc -l < "$OUTDIR/uhgg_skani_hits.tsv") - 1 ))"
  echo "집계는 별도 스크립트로 한다:"
  echo "  conda activate R44_env && Rscript 32_catalog_overlap.R"
fi
