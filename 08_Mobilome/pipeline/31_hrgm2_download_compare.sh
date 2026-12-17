#!/usr/bin/env bash
# 31_hrgm2_download_compare.sh
#
# HRGM2 (Human Reference Gut Microbiome v2, Ma et al. Nat Microbiol 2026)
#   4,824 종 대표 유전체. 41개국 155,211 near-complete 유전체에서 유래.
#   한국 검체를 포함하므로 우리 카탈로그의 직접 경쟁자다. UHGG 비교만으로는 부족하다.
#
# 좋은 소식: 대표 유전체 전체가 tar.gz 한 개 3 GB 로 제공된다.
# UHGG 처럼 파일을 하나씩 받을 필요가 없다.
#
# 실행:
#   bash 31_hrgm2_download_compare.sh meta      # 메타데이터만 (2 MB)
#   bash 31_hrgm2_download_compare.sh download  # 대표 유전체 3 GB
#   bash 31_hrgm2_download_compare.sh compare   # skani 매칭 + 품질 대조

set -u
MODE="${1:-meta}"
BASE="$HOME/Analysis/CRISPRome"
HR="$HOME/database/HRGM2"
OUTDIR="$BASE/catalog_rebuild"
REPDIR="$BASE/catalog_rebuild/representative_genomes"
URL="https://www.decodebiome.org/HRGM/data/genome_catalog"
WORK="$HR"
mkdir -p "$HR" "$OUTDIR"

# ---------------------------------------------------------------- meta
if [ "$MODE" = "meta" ]; then
  echo "===== 메타데이터 ====="
  for f in HRGMv2_Cluster_metadata.tsv HRGMv2_gtdbr220_results.tsv README.txt; do
    wget -c -O "$HR/$f" "$URL/$f" || echo "실패: $f"
  done
  echo
  for f in HRGMv2_Cluster_metadata.tsv HRGMv2_gtdbr220_results.tsv; do
    [ -s "$HR/$f" ] || continue
    echo "--- $f  ($(( $(wc -l < "$HR/$f") - 1 )) 행)"
    head -1 "$HR/$f" | tr '\t' '\n' | nl
    echo
  done
  echo "품질 지표(N50, contig 수, rRNA 등)가 메타데이터에 있으면"
  echo "겹치는 종의 완결성 비교는 유전체를 받지 않고도 가능하다."
  echo
  echo "다음: bash $0 download"
  exit 0
fi

# ---------------------------------------------------------------- download
if [ "$MODE" = "download" ]; then
  echo "===== 대표 유전체 4,824개 (tar.gz 3 GB) ====="
  wget -c -O "$HR/HRGMv2_Rep_Genome.tar.gz" \
    "$URL/HRGMv2_Genomes/HRGMv2_Rep_Genome.tar.gz"
  echo "압축 해제"
  tar -xzf "$HR/HRGMv2_Rep_Genome.tar.gz" -C "$HR"
  # 3단 계층이라 fna 를 한곳에 모은다 (심볼릭 링크로 용량 낭비 없이)
  mkdir -p "$HR/reps"
  find "$HR" -name '*.fna' -path '*Rep_Genome*' | while read -r f; do
    ln -sf "$f" "$HR/reps/$(basename "$f")"
  done
  echo "대표 유전체: $(ls -1 "$HR/reps" | wc -l) 개 (4,824 이면 정상)"
  echo "용량: $(du -sh --dereference "$HR/reps" | cut -f1)"
  exit 0
fi

# ---------------------------------------------------------------- compare
if [ "$MODE" = "compare" ]; then
  command -v skani >/dev/null 2>&1 || { echo "skani 없음: conda install -y -c bioconda skani"; exit 1; }
  echo "===== skani 매칭 ====="
  ls -1 "$HR/reps"/*.fna > "$WORK/ref_list.txt"
  ls -1 "$REPDIR"/*.fna > "$WORK/query_list.txt"
  echo "ref $(wc -l < "$WORK/ref_list.txt") / query $(wc -l < "$WORK/query_list.txt")"

  skani dist --ql "$WORK/query_list.txt" --rl "$WORK/ref_list.txt" \
    -o "$OUTDIR/hrgm2_skani_hits.tsv" -t 16 --min-af 50 -s 90

  echo
  echo "hit 행: $(( $(wc -l < "$OUTDIR/hrgm2_skani_hits.tsv") - 1 ))"
  echo "집계는 별도 스크립트로 한다:"
  echo "  conda activate R44_env && Rscript 32_catalog_overlap.R"
fi
