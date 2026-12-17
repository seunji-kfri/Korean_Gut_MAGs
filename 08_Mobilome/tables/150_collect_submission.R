#!/usr/bin/env Rscript
# 150_collect_submission.R
#
# 투고용 산출물을 한 곳에 모은다.
#
#   submission_204/supple_table/   Supplementary Table S1 ~ S8, 각각 xlsx 한 파일
#   submission_204/figure/         본그림 Fig 1 ~ 6 (pdf, png)
#   submission_204/supple_figure/  보충그림 S1 ~ S6 (pdf, png), 원고 번호로 개명
#   submission_204/source_data/    Source_Data.xlsx 사본
#   submission_204/MANIFEST.tsv    어디서 왔고 언제 것인지
#
# **손으로 복사하지 않는다.** 사본은 원본이 바뀌어도 그대로 남고 그것이 조용히
# 일어난다. MANIFEST 에 원본 경로와 수정 시각과 행 수를 적어 두면 낡았는지 보인다.
#
# `figures_204/` 안에 두지 않는다. 그 디렉터리는 그림 스크립트가 덮어쓰고
# `panels/*.rds` 같은 중간물이 섞여 있다. 투고용을 거기 두면 정리하다가 같이 쓸린다.
#
# 번호는 MANUSCRIPT_PLAN.md 의 번호 체계 절이 정한다 (2026-10-20 확정, 아홉 개).
# 여기의 TABLES 가 그 표를 그대로 옮긴 것이며, 둘이 어긋나면 계획서가 맞다.
#
# Source_Data.xlsx 는 옮기지 않고 복사한다. `140_source_data.R` 이 계속 원래
# 자리에 쓰기 때문이다.
#
# usage: Rscript 150_collect_submission.R
#   environment: R44_env
#   output: submission_204/

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
PH2  <- file.path(ROOT, "analysis/rework/phase2")
SRC  <- file.path(ROOT, "source_data")
SUB  <- file.path(ROOT, "submission_204")
TB   <- file.path(SUB, "supple_table")
SD   <- file.path(SUB, "source_data")
for (p in c(SUB, TB, SD)) dir.create(p, showWarnings = FALSE, recursive = TRUE)

say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

# 원본이 여러 디렉터리에 흩어져 있어 이름으로 찾는다. 이름에 "/" 가 있으면 ROOT
# 기준의 경로로 보고 찾지 않는다.
#
# 찾지 않는 쪽이 필요한 이유가 있다. `catalog_rebuild/` 에는 `assembly_table_204.csv`
# 옆에 `assembly_table_224.csv` 가 있다. 224 는 옛 코호트다 (PATHS.md: 접두어가
# 코호트를 정한다). 그 디렉터리를 탐색 경로에 통째로 넣으면 한 글자 차이의 파일을
# 집을 위험이 생긴다.
find_src <- function(f) {
  if (grepl("/", f, fixed = TRUE)) {
    p <- file.path(ROOT, f)
    return(if (file.exists(p)) p else NA_character_)
  }
  for (d in c(FUN, PH2, ROOT)) {
    p <- file.path(d, f)
    if (file.exists(p)) return(p)
  }
  NA_character_
}

## ------------------------------------------------------------ 번호표 ----
# 시트 이름은 그 시트가 무엇인지 말해야 한다. Excel 의 시트 이름은 31 자까지다.
TABLES <- list(
  S1 = list(title = "Strain catalogue",
            sheets = c("strains" = "tableS_catalog_9999.csv")),
  S2 = list(title = "Assembly strategy comparison",
            sheets = c("strategies" = "catalog_rebuild/assembly_table_204.csv")),
  S3 = list(title = "Defense system counts and the variance split by order",
            # 2026-11-24. variance_by_order 를 더한다. Fig 2a 는 목마다 값이 다르다고
            # 보이고 Fig 2b 는 모든 목을 합쳐 측정값당 종간 몫 하나씩만 준다. 둘이
            # 이어지지 않는다. 목 **안에서** 같은 두 층 모형을 돌리면 이어진다.
            # 종이 5 개 이상인 목 넷이 138 종 중 102 종(74%)과 1,909 균주 중
            # 1,450(76%)을 담는다. 나머지 목은 사유와 함께 행으로 남긴다.
            # **세 층 분해(목/종/균주)는 싣지 않는다.** 목 20 개 중 종이 둘 이하인
            # 목이 대부분이라 목 효과와 종 효과가 갈리지 않는다. 자세한 것은
            # check_variance_by_taxon.R 의 4 절에 적었다
            sheets = c("by_type" = "tableS_defence_types.csv",
                       "by_subtype" = "tableS_defence_subtypes.csv",
                       "variance_by_order" = "variance_by_order.csv")),
  # 2026-11-07. 방어 유전자 쪽 판정을 함께 싣는다. Fig 3a 와 3b 가 방어 쪽 수치도
  # 보고하는데(판정 불가 61%, 요소 안 10.1%, 우연의 1.4 배) 그 원자료가 어디에도
  # 없었다. anti-defense 만 내면 독자가 한쪽만 다시 셀 수 있다.
  S4 = list(title = "Gene location calls relative to elements",
            # 2026-11-24. by_species 를 더한다. Fig 3 이 45.0% 와 10.0% 를 통합값으로만
            # 주는데, 독자가 떠올리는 질문은 "그 45% 가 일반적 성질인가 균주 많은 몇
            # 종이 끌어올린 것인가" 다. 종별 관찰값과 **그 종 자신의 우연 기댓값**을
            # 둘 다 담는다. 비율만 담으면 요소를 많이 가진 종이 걸러지지 않는다.
            # 읽을 수 없는 종의 행도 남긴다. 지우면 "몇 종은 볼 수 없었다" 를 말할 수 없다
            sheets = c("anti_defense" = "bakta_adf_location.csv",
                       "defense" = "bakta_defence_location.csv",
                       "by_species" = "bakta_location_by_species.csv",
                       # 2026-11-24. Fig 3d 의 대비(Anti-RM 67.9% 대 Anti-CRISPR
                       # 13.8%)가 종 수준에서 유지되는지 보고 넣기로 했다. 읽을 수
                       # 있는 종이 Anti-RM 19, Anti-CRISPR 21 이고 중앙값이 58.3%
                       # 대 8.3% 다. 다른 유형은 둘 이하라 읽을 수 없는데, 그 사실도
                       # 행으로 남는다
                       "by_species_type" = "bakta_location_by_species_type.csv")),
  # 2026-11-22. 제목에서 "Cargo" 를 뺐다. 아래 RENAME 절에 사유가 있다
  S5 = list(title = "Functional classes and anti-defense types inside mobile elements",
            # 2026-11-24 추가 둘. Fig 4b 는 요소 안의 구성만 보이고 바깥과 비교하지
            # 않으므로 "이 유형이 요소 안에 몰린다" 를 말하지 못한다. Fig 4c 가 그
            # 빈 자리를 메우고 adf_type_enrichment 가 그 원자료다.
            # adf_type_head_to_head 는 두 요소를 다 가진 유전체만 층으로 써서
            # 프로파지 안과 접합 안을 직접 맞댄 것이다. 기준("요소 밖")을 거치지
            # 않으므로 "접합이 프로파지보다 Anti-RM 을 더 싣는다" 를 직접 말한다.
            # 둘은 both 처리가 달라 숫자가 다르다. 각 시트의 README 에 적힌다
            sheets = c("adf_type_enrichment" = "cargo_step4_adf_type_enrichment.tsv",
                       "adf_type_head_to_head" = "cargo_step4_adf_type_head_to_head.tsv",
                       "functional_classes" = "cargo_step2_enrichment_by_class.tsv",
                       # 2026-11-16 추가. 기능 범주 가운데 셋만 도구가 부르고 나머지는
                       # product 이름의 키워드다. 그 범주 안에 실제로 어떤 이름이
                       # 들어 있는지 전수로 싣는다. Supp Fig S5b 는 상위 12 개만 그린다
                       "products_by_class" = "cargo_step2_products_all.tsv",
                       # 2026-11-17 추가. Fig 4a 의 오즈비는 Mantel-Haenszel 이고
                       # 유전체 하나가 층 하나다. 이 표가 그 층별 2x2 의 원자료여서
                       # 심사자가 오즈비를 직접 다시 계산할 수 있다. Source Data 의
                       # Fig4a 시트는 그려진 점 34 개뿐이라 그것이 안 된다.
                       # genome_id 가 있으므로 Table S1 의 분류와도 이어 붙는다.
                       #
                       # cargo_step2_products_by_genome.tsv 는 **넣지 않는다**.
                       # 10 만 행인데 이 논문은 유전체별 product 수준의 주장을 하지
                       # 않는다. 보고한 모형의 입력도 아니다. 유전체 단위 주석은
                       # 카탈로그의 자원 가치에 속하므로 공개 저장소로 보낸다
                       "class_by_genome" = "cargo_cds_counts.tsv",
                       "amrfinderplus_genes" = "cargo_step3_amr_genes.tsv")),
  # 2026-11-25 재번호. mock 검증이 S6 이 되고 그 뒤가 한 칸씩 밀렸다. R3 끝의
  # 하한 문장이 이 표를 인용하는데 그 자리가 내용상 맞다. 검출이 완전하지 않다는
  # 근거 없이 하한이라고 쓸 수 없으므로, 문장을 뒤로 옮기는 대신 번호를 앞으로
  # 옮겼다. 첫 인용 순서가 S1~S5 는 R1~R4, S6 은 R3 끝, S7 은 R5, S8 은 R6,
  # S9 는 Methods 가 된다.
  # 2026-11-22 에 mock 두 시트를 뺐다가 2026-11-23 에 되돌렸다. 빼려던 근거는
  # "참조 13개로 회수율을 말할 수 없다" 였는데, Methods 의 benchmark 절은 회수율을
  # 수치로 주장하지 않고 **검출 오차의 방향**만 말한다. 방향은 13개로도 선다.
  # 그리고 그 방향 논증이 일을 한다. "검출 오차가 당신들의 연관을 만든 것 아니냐"
  # 에 답하는 유일한 근거다. 대신 본문이 비율을 쓸 때는 분모를 같이 적는다
  # 2026-12-02. prokka_vs_bakta 시트를 뺐다. 두 가지 때문이다.
  # 1. **재현되지 않는다.** 그 비교는 분석표의 `internal_IS` 를 Prokka 쪽 값으로
  #    놓는데, `check_is_source.R` 로 확인하니 그 열은 Bakta 산물이다(1,878 유전체,
  #    최대 절대차 5.7e-14). 지금 다시 돌리면 모든 비가 1.00 이 된다. 저장된 CSV 는
  #    Prokka 시절에 얼어붙은 것이고 현재 파이프라인이 만들어 내지 못한다.
  # 2. **기대는 주장이 없다.** 우리가 쓰지 않기로 한 도구의 성능이고, 정직하게 읽으면
  #    "주석기를 바꾸면 값이 1.69 배 달라진다" 라 방어가 아니라 자백이다.
  # 이 시트가 하려던 조립 편향 논증은 Prokka 없이 한 수로 끝난다. Bakta 의 IS
  # 밀도와 N50 의 Spearman 이 -0.003 이다 (분석 집합 1,909). 그 수는 Methods 와
  # 등록부로 옮겼다.
  # 2026-12-06. mock 벤치마크(옛 S6)를 투고분에서 뺐다. 은지님 결정이다. 뒤 번호가
  # 한 칸씩 당겨져 species-level models 가 S6, per-species results 가 S7 이 된다.
  # tableS_mock_summary.csv 와 tableS_mock_by_reference.csv 는 EXCLUDE 에 있다.
  S6 = list(title = "Species-level models",
            # 2026-11-23 결정. analysis_set 을 첫 자료 시트로 넣는다. 이 표가 S7 의
            # 모든 Mundlak 모형이 읽는 입력이고, S5 에 class_by_genome 을 유전체
            # 단위로 넣은 선례가 있다. 새 번호를 내면 그 뒤가 전부 밀린다. 단위가
            # 섞이는 것(다른 시트는 칸·종 단위, 이것은 균주 단위)은 README 와 인용
            # 규칙이 다룬다. 입력이 먼저 오고 결과가 뒤따르는 순서다
            sheets = c("analysis_set" = "phase5_analysis_table_bakta.csv",
                       "coefficients" = "tableS_mundlak_full.csv",
                       # 2026-11-22. 시트 순서를 바꿨다. 여기 적은 순서가 그대로
                       # 엑셀의 시트 순서가 되는데, 주 결과(coefficients)와 그
                       # 민감도 사이에 성격이 다른 cognate 두 시트가 끼어 있었다.
                       # cognate 는 Mundlak 모형이 아니라 유전자 쌍의 공존 분석이다.
                       # coefficients 를 본 독자가 "그래서 버티나" 를 물으면 바로
                       # sensitivity 가 나와야 한다. 모형 쪽을 먼저 다 보이고
                       # cognate 를 뒤로 뺀다. 마지막에 있는 것 자체가 "이건 다른
                       # 질문" 이라는 신호도 된다
                       "sensitivity" = "tableS_mundlak_sensitivity.csv",
                       # 2026-12-06. interaction 과 sensitivity_interaction 두 시트를
                       # 뺐다. 안에서 움직이는 요소(IS)와 밖에서 오는 요소(프로파지 +
                       # 접합)를 두 범주로 묶어 종 안 기울기의 차이를 검정하던
                       # 문단을 Results 에서 뺐기 때문이다. 논문의 어떤 주장도 그
                       # 대비에 기대지 않고, 그 묶음이 Fig 5b 와 어긋나며(5b 는
                       # 프로파지와 접합을 가른다), defense 쪽 결과는 쓰지도
                       # 해석하지도 않았다. 인용되지 않는 시트를 실으면 심사자가
                       # 본문에 없는 분석을 찾게 된다. 두 파일은 EXCLUDE 에 사유와
                       # 함께 적어 두었고 스크립트와 원본은 그대로 둔다.
                       # 2026-10-26 신설. Methods 의 접합 시스템 절이 이 시트를
                       # 가리킨다. tableS_r5.R 이 만든다
                       "t4ss_sensitivity" = "tableS_t4ss_sensitivity.csv",
                       "cognate_within" = "tableS_cognate_within.csv",
                       "cognate_pooled" = "tableS_cognate_pooled.csv")),
  # 2026-11-22. 제목을 "Between-species heterogeneity" 에서 바꿨다. 이질성 탐색
  # (메타회귀 27칸, 문별 부분군) 을 투고분에서 빼기로 했기 때문이다. 남는 두 시트는
  # 둘 다 "species 하나하나의 기울기" 라는 같은 성격이다
  S7 = list(title = "Per-species results",
            # 2026-11-24. species_index 를 첫 시트로 넣는다. 특정 균을 연구하는
            # 독자가 자기 종 한 줄만 보면 되게 한다. 지금은 위치(S4)와 기울기(S8)가
            # 따로 있어 통합문서 둘을 열어 species_cluster 로 손으로 맞춰야 한다.
            # **분석이 아니라 결합이다.** 값은 두 원본에서 그대로 옮기고
            # tableS_species_index.R 이 한 자리라도 다르면 멈춘다. 상세(신뢰구간,
            # 표준오차, 문, 목)는 원래 시트에 그대로 둔다.
            # 분석 집합 138 종 전부가 행이다. 볼 수 없는 종도 남겨야 "이 종은
            # 균주가 모자라 볼 수 없다" 가 독자에게 보인다.
            # 제목을 "Per-species slopes" 에서 바꿨다. 이제 기울기만 담지 않는다
            sheets = c("species_index" = "tableS_species_index.csv",
                       # 2026-12-06. island_meta 시트를 뺐다. 섬 문단이 R6 에서 R5 로
                       # 옮겨가면서 species 별 메타분석 대신 Mundlak 종 안 기울기
                       # (+0.0512)를 쓰기로 했다. 본문이 더는 이 시트를 가리키지 않는다.
                       # meta_islands.R 과 meta_island_summary.csv 는 그대로 둔다.
                       # 2026-11-21 신설. Fig 6 a-c 는 y 축이 이름이 아니라 기울기
                       # 순위여서 어느 species 인지 그림에서 읽을 수 없다. 그림의
                       # 주장은 "species 들이 전반적으로 어느 쪽이냐" 이므로 그게
                       # 맞지만, 독자가 정체를 물을 자리가 필요하다. Fig 6 이 묻는
                       # 것이 species 간 일치 여부여서 S8 의 주제와 같다.
                       # tableS_species_slopes.R 이 만든다
                       "species_slopes" = "tableS_species_slopes.csv")))

# 2026-12-02. 런 x 질병군 교차표를 뺐다. 2026-11-25 에는 인용되지 않는 것이
# 문제라고 보고 Methods 에 인용을 넣는 쪽으로 갔는데, 표 자체가 필요 없다.
# 질병군 비교는 이 논문의 주제가 아니고, 그 교차표가 받치는 주장이 본문에 없다.
# 런과 군의 엮임은 Methods 가 한 문장으로 말하면 되고 표가 필요하지 않다.
# 이로써 보조 표가 여덟 개다.

## ------------------------------------------------------------ 수집 ----
hr("Supplementary Tables")
hs <- createStyle(textDecoration = "bold")
man <- list(); missing <- character()

# 2026-11-16. 보조 표에 값으로 남아 있던 "ICE" 를 포장 단계에서 바꾼다.
#
# 자료 열 이름(`ice_sys` 등)과 중간 산출물의 값은 그대로 둔다는 결정이 있다. 여덟
# 스크립트가 그 값으로 연쇄하므로 거슬러 올라가 고치면 깨진다. 그런데 보조 표는
# **심사자가 읽는 문서**다. 본문과 그림이 전부 "conjugation system" 인데 표만 "ICE"
# 라고 적혀 있으면, 읽는 사람은 둘을 다른 것으로 여기거나 우리가 용어를 못 지켰다고
# 본다. 그래서 파일을 읽은 직후, 엑셀로 쓰기 직전에만 바꾼다. 분석은 건드리지 않는다.
#
# 바꾸는 것은 문자 열의 값이 정확히 "ICE" 인 칸뿐이다. "dCONJ_type" 같은 모델 이름이나
# 유전자 id 안의 글자는 건드리지 않는다. 바꾼 칸 수를 세어 출력한다.
# 2026-11-22. "ICE" 하나만 바꾸던 것을 값 사전으로 넓혔다. `relabel_ice` 는 값이
# 정확히 "ICE" 인 칸만 보았는데, 모형 표의 `outcome` 과 `exposure` 열에는
# `external_ICE` 처럼 내부 변수 이름이 들어 있어 걸리지 않았다. 본문과 그림이
# 전부 "conjugation system" 인데 표에만 external_ICE 가 남는다.
#
# 내부 변수 이름을 읽을 수 있는 이름으로 바꾼다. 코드 쪽 이름은 그대로 둔다.
# 재현하려는 사람을 위해 **README 의 outcome·exposure 정의에 이 대응을 적어 둔다.**
# 그러지 않으면 표의 이름으로 코드를 뒤질 수 없다.
VALUES <- c(
  "ICE"               = "conjugation system",
  "internal_IS"       = "IS elements per Mb",
  "external_prophage" = "Prophages per Mb",
  "external_ICE"      = "Conjugation systems per Mb",
  "defence"           = "Defense genes per Mb",
  # 2026-12-06. "Anti-defense genes per Mb" 에서 고쳤다. adf 열은 adf_sys / mb 이고
  # adf_sys 는 AntiDefenseFinder 가 부른 **시스템** 수다(132_fig2_inputs.R 과
  # 27_fig1bcd_species.R 이 같은 열을 "Anti-defense systems per genome" 으로 그린다).
  # 분석 집합에서 시스템 2,414 개에 유전자 2,441 개로 대부분이 단일 유전자 시스템이라
  # 수가 가까워 눈에 띄지 않았다. 짝이 되는 defence 열은 defense_genes / mb 라 실제로
  # 유전자 밀도다. 한 문장 안에서 한쪽은 시스템, 한쪽은 유전자이므로 이름이 달라야 한다.
  "adf"               = "Anti-defense systems per Mb",
  # adff 는 adf_free_g / mb 이고 이쪽은 실제로 유전자 수다. 그대로 둔다.
  "adff"              = "Anti-defense genes outside elements per Mb",
  "isl"               = "Defense islands per Mb")
relabel_ice <- function(x, where) {
  n <- integer(0)
  for (j in names(x)) {
    if (!is.character(x[[j]])) next
    for (k in names(VALUES)) {
      hit <- !is.na(x[[j]]) & x[[j]] == k
      if (any(hit)) {
        n[k] <- (if (is.na(n[k])) 0L else n[k]) + sum(hit)
        set(x, which(hit), j, VALUES[[k]])
      }
    }
  }
  if (length(n))
    say("  %s: 값 바꿈 %s", where,
        paste(sprintf("%s %d", names(n), n), collapse = ", "))
  x
}

## ------------------------------------------------------- 빼는 열 ----
# 2026-11-22. 뜻을 설명할 수 없는 열은 싣지 않는다. 심사자가 읽는 표에 정의 없는
# 열이 있으면 물어볼 수밖에 없고, 그때도 답할 수 없다.
#
# bakta_counts_compared.csv 의 `ratio` 가 그렇다. `check_tool_shape.R` 이 2026-09-17 에
# "4. ratio 열이 무엇인지" 를 확인 과제로 적어 두었는데 답이 적히지 않았고, 그 파일을
# 만드는 스크립트가 저장소에 없다. 자료로도 역산되지 않는다. 1,909 행 중 1,091 행만
# tp_b/tp_p 와 일치하고(57%) 나머지는 다른 값이다. 다른 후보(ig_b/ig_p, 합의 비)는
# 더 멀다. 논문은 이 열을 쓰지 않는다.
# 2026-12-06. "S6|prokka_vs_bakta" 항목을 비웠다. 그 시트는 12-02 에 빠졌고,
# 오늘 mock 표가 빠지면서 S6 가 species-level models 를 가리키게 되었다. 죽은
# 키를 그 이름으로 두면 다음 사람이 지금의 S6 에 그런 시트가 있는 줄 안다.
DROP <- list()
drop_cols <- function(x, nm, sh) {
  k <- paste(nm, sh, sep = "|")
  if (!k %in% names(DROP)) return(x)
  d <- intersect(DROP[[k]], names(x))
  if (length(d)) {
    x <- x[, setdiff(names(x), d), with = FALSE]
    say("  %s: 열 제외 %s", k, paste(d, collapse = ", "))
  }
  x
}

## ----------------------------------------------------- 바꾸는 열 이름 ----
# 2026-11-22. 본문에서 "cargo" 를 쓰지 않기로 했다. 표준 용어이기는 하나 "운반
# 수단이 싣고 있는 것" 이라는 뜻을 담고 있고, 우리가 관찰한 것은 한 유전체 안에서
# 요소 경계 안에 같이 있다는 것뿐이다. 받았다·획득했다·유입량을 쓰지 않기로 한
# 것과 같은 이유다. 접합 시스템은 그래도 변호되지만 프로파지는 어렵다. 프로파지
# 보유량은 그 안에 든 유전자 너머를 말해주지 않는다 (MANUSCRIPT_PLAN R6 절).
#
# 그래서 심사자가 읽는 것에서도 뺀다. 시트 이름이 이미 functional_classes 인데 열만
# cargo_class 여서 어긋나 있기도 했다. 파일 이름과 스크립트 안의 cargo_* 는 내부용
# 이므로 그대로 둔다. 여덟 스크립트가 그 이름으로 연쇄한다.
RENAME <- list(
  "S5|functional_classes" = c(cargo_class = "functional_class"),
  "S5|products_by_class"  = c(cargo_class = "functional_class"),
  "S5|class_by_genome"    = c(cargo_class = "functional_class"),
  # 2026-11-22. 영국식 defence 를 미국식 defense 로 맞춘다. 그림과 본문이 전부
  # defense 이고 S4 의 시트 이름도 defense 인데 이 열만 defence 였다.
  # S1 쪽은 원본 csv 가 공개 저장소에도 올라가므로 포장이 아니라 소스
  # (92_catalog_table_and_ena.R) 에서 고친다. 여기 S9 만 포장에서 고치는 것은
  # bakta_counts_compared.csv 를 만드는 스크립트가 저장소에 없기 때문이다
  # 2026-11-23. analysis_set 도 같은 이유로 포장에서 고친다 (그때 S7, 지금 S6). 원본
  # phase5_analysis_table_bakta.csv 는 모든 모형 스크립트가 열 이름으로 읽으므로
  # 소스에서 바꾸면 그 전부를 같이 고쳐야 한다. 공개 저장소에 올라가는 것은
  # 포장된 표이고, 원본은 분석 중간 파일이라 여기서 고치는 쪽이 안전하다
  # 2026-12-06. internal_IS / external_prophage / external_ICE 의 접두사를 뗐다.
  # 안에서 움직이는 요소와 밖에서 오는 요소를 두 범주로 묶던 분석을 Results 에서
  # 뺐으므로, 본문이 더는 쓰지 않는 구분이 열 이름에만 남아 있었다. 세 열은 모두
  # per-Mb 밀도이고 형제 열 integrase_per_Mb 가 이미 그 형식이다.
  # 이 이름이 보이는 곳은 analysis_set 머리글 하나뿐이다. coefficients,
  # sensitivity 의 outcome 열은 relabel_ice 가 사람이 읽는 라벨로
  # 바꿔 내보내므로 거기까지 번질 일이 없다.
  "S6|analysis_set"       = c(defence = "defense",
                              defence_genes = "defense_genes",
                              internal_IS = "IS_per_Mb",
                              external_prophage = "prophage_per_Mb",
                              external_ICE = "conjugation_per_Mb"))
rename_cols <- function(x, nm, sh) {
  k <- paste(nm, sh, sep = "|")
  if (!k %in% names(RENAME)) return(x)
  r <- RENAME[[k]]
  r <- r[names(r) %in% names(x)]
  if (length(r)) {
    setnames(x, names(r), unname(r))
    say("  %s: 열 이름 %s", k,
        paste(sprintf("%s -> %s", names(r), unname(r)), collapse = ", "))
  }
  x
}

## ------------------------------------------------- 열 정의와 README ----
# 2026-11-22 신설. 보조 표 아홉 개에 시트가 스물 몇 개인데 어느 열이 무슨 뜻인지
# 적힌 데가 없었다. `k_strata`, `in_pct`, `membership`, `method` 를 독자가 추측해야
# 했다. 각 워크북의 **첫 시트로 README** 를 넣는다.
#
# 정의는 코드에 박지 않고 `tableS_columns.tsv` 한 파일에 모은다. 그래야 실제 열
# 이름과 대조해서 **어긋나면 멈출 수** 있다. 열이 바뀌었는데 설명이 안 바뀐 상태가
# 조용히 지나가지 않는다. 이 논문에서 문서와 코드가 어긋난 사고를 여러 번 겪었고,
# 전부 "조용히" 가 문제였다.
#
# 파일 형식: table, sheet, column, definition, note 다섯 열의 TSV.
#   column 이 "*" 인 줄은 그 시트의 **한 줄이 무엇인가**를 적는 자리다. 시트마다
#   하나씩 있어야 한다.
# 파일이 없으면 실제 헤더에서 뼈대를 만들어 쓰고 멈춘다. 채워 넣고 다시 돌린다.
DEFS_F <- file.path(ROOT, "tableS_columns.tsv")

read_all <- function() {
  out <- list()
  for (nm in names(TABLES)) {
    tb <- TABLES[[nm]]
    for (sh in names(tb$sheets)) {
      f <- tb$sheets[[sh]]
      p <- find_src(f)
      if (is.na(p)) { missing <<- c(missing, sprintf("%s / %s : %s", nm, sh, f)); next }
      x <- fread(p)
      x <- relabel_ice(x, sprintf("%s / %s", nm, sh))
      x <- drop_cols(x, nm, sh)
      x <- rename_cols(x, nm, sh)
      out[[length(out) + 1]] <- list(table = nm, sheet = sh, path = p, data = x)
    }
  }
  out
}

hr("원본 읽기")
ALL <- read_all()
if (!length(ALL)) stop("원본을 하나도 찾지 못했다")

obs <- rbindlist(lapply(ALL, function(e)
  data.table(table = e$table, sheet = e$sheet, column = names(e$data))))
obs <- rbind(obs, unique(obs[, .(table, sheet)])[, column := "*"])
setorder(obs, table, sheet, column)

if (!file.exists(DEFS_F)) {
  sk <- copy(obs)[, `:=`(definition = "", note = "")]
  fwrite(sk, DEFS_F, sep = "\t")
  say("열 정의 파일이 없어 뼈대를 만들었다: %s (%d 줄)", DEFS_F, nrow(sk))
  say("definition 을 채우고 다시 돌린다. column 이 \"*\" 인 줄은 그 시트의")
  say("한 줄이 무엇인가를 적는 자리다.")
  stop("tableS_columns.tsv 를 채운 뒤 다시 실행할 것")
}

# 2026-11-24. 줄마다 칸이 다섯인지 먼저 센다. 손으로 고치다 탭을 하나 더 붙이면
# fread 가 그 줄에서 조용히 멈추고, 그 뒤 정의가 통째로 없는 것으로 나온다. 그날
# S8 과 S9 의 열 39 개가(그날의 번호다. 2026-11-25 재번호 뒤로는 S9 와 S6 이다)
# "정의 없음" 으로 떠서 원인을 찾는 데 시간이 걸렸다.
# 여기서 먼저 멈추면 어느 줄인지 바로 보인다.
.raw <- readLines(DEFS_F, warn = FALSE)
.raw <- .raw[nzchar(.raw)]
.nf  <- lengths(strsplit(.raw, "\t", fixed = TRUE))
# 끝 칸이 비면 strsplit 가 떨어뜨리므로 4 도 정상이다
if (any(.nf < 4 | .nf > 5)) {
  bad <- which(.nf < 4 | .nf > 5)
  cat("tableS_columns.tsv 의 줄마다 칸이 넷 또는 다섯이어야 한다\n")
  for (i in head(bad, 10))
    cat(sprintf("  %d 행: 칸 %d :: %s\n", i, .nf[i], substr(.raw[i], 1, 90)))
  stop("tableS_columns.tsv 가 깨졌다. 위 줄의 탭을 맞출 것")
}
defs <- fread(DEFS_F, colClasses = "character", na.strings = NULL)
if (nrow(defs) != length(.raw) - 1L)
  stop(sprintf("tableS_columns.tsv 를 끝까지 못 읽었다: 줄 %d 인데 행 %d 만 읽혔다",
               length(.raw) - 1L, nrow(defs)))
stopifnot(all(c("table", "sheet", "column", "definition", "note") %in% names(defs)))
defs[, definition := trimws(definition)]
key_of <- function(d) paste(d$table, d$sheet, d$column, sep = "\u001f")

hr("열 정의 대조")
have <- defs[definition != "", key_of(.SD), .SDcols = c("table", "sheet", "column")]
need <- obs[, key_of(.SD), .SDcols = c("table", "sheet", "column")]
gap   <- obs[!need %in% have]
stale <- defs[!key_of(.SD) %in% need, .SDcols = c("table", "sheet", "column")]
if (nrow(gap)) {
  say("설명이 없는 항목 %d 개:", nrow(gap))
  print(gap)
}
if (nrow(stale)) {
  say("실제 파일에 없는 정의 %d 개 (열 이름이 바뀌었거나 시트가 빠졌다):", nrow(stale))
  print(stale)
}
if (nrow(gap) || nrow(stale))
  stop("tableS_columns.tsv 와 실제 열이 어긋난다. 위 목록을 맞춘 뒤 다시 실행할 것")
say("시트 %d 개, 열 %d 개 모두 정의되어 있다",
    uniqueN(obs[, .(table, sheet)]), obs[column != "*", .N])

## ------------------------------------------------------------ 쓰기 ----
for (nm in names(TABLES)) {
  tb <- TABLES[[nm]]
  es <- Filter(function(e) e$table == nm, ALL)
  if (!length(es)) { say("%-3s %-32s 원본이 하나도 없다. 건너뜀", nm, tb$title); next }
  wb <- createWorkbook()

  # README 를 첫 시트로. 시트 순서는 TABLES 가 정한 순서를 따른다
  rd <- rbindlist(lapply(es, function(e) {
    d <- defs[table == nm & sheet == e$sheet]
    row1 <- d[column == "*", definition]
    rbind(
      data.table(sheet = e$sheet, column = "(one row is)",
                 definition = if (length(row1)) row1 else "", note = "",
                 rows = nrow(e$data)),
      data.table(sheet = e$sheet, column = names(e$data),
                 definition = d[match(names(e$data), column), definition],
                 note = d[match(names(e$data), column), note],
                 rows = NA_integer_))
  }))
  addWorksheet(wb, "README")
  # 2026-12-06. 생성 스크립트 이름과 생성 날짜를 적던 줄을 뺐다. 심사자에게
  # 보이는 면에 내부 스크립트 이름이 들어갈 이유가 없고, 날짜는 파일을 다시
  # 만들 때마다 바뀌어 내용이 같은 판끼리도 달라 보인다. 출처 추적은 그대로
  # manifest 가 맡는다. 시트 수는 README 의 시트 열에 이미 보인다.
  writeData(wb, "README", c(
    sprintf("Supplementary Table %s. %s", nm, tb$title),
    "Column definitions below. \"(one row is)\" states the unit of a row."),
    startRow = 1, colNames = FALSE)
  writeData(wb, "README", rd, startRow = 4, headerStyle = hs)
  setColWidths(wb, "README", cols = 1:5, widths = c(24, 28, 90, 60, 10))

  for (e in es) {
    if (nchar(e$sheet) > 31) stop("시트 이름이 31 자를 넘는다: ", e$sheet)
    addWorksheet(wb, e$sheet)
    writeData(wb, e$sheet, e$data, headerStyle = hs)
    man[[length(man) + 1]] <- data.table(
      item = sprintf("Supplementary Table %s", nm), sheet = e$sheet,
      source = sub(paste0("^", ROOT, "/"), "", e$path),
      modified = format(file.mtime(e$path), "%Y-%m-%d %H:%M"),
      rows = nrow(e$data), columns = ncol(e$data))
  }
  out <- file.path(TB, sprintf("Supplementary_Table_%s.xlsx", nm))
  saveWorkbook(wb, out, overwrite = TRUE)
  say("%-3s %-32s README + 시트 %d", nm, tb$title, length(es))
}

## ------------------------------------------------------- Source Data ----
hr("Source Data")
sd_src <- file.path(SRC, "Source_Data.xlsx")
if (file.exists(sd_src)) {
  file.copy(sd_src, file.path(SD, "Source_Data.xlsx"), overwrite = TRUE)
  man[[length(man) + 1]] <- data.table(
    item = "Source Data", sheet = "(all panels)",
    source = sub(paste0("^", ROOT, "/"), "", sd_src),
    modified = format(file.mtime(sd_src), "%Y-%m-%d %H:%M"),
    rows = NA_integer_, columns = NA_integer_)
  say("Source_Data.xlsx 복사 (%s)", format(file.mtime(sd_src), "%Y-%m-%d %H:%M"))
  say("옮기지 않고 복사한다. 140_source_data.R 이 계속 원래 자리에 쓴다")
} else {
  missing <- c(missing, "Source Data : source_data/Source_Data.xlsx")
  say("Source_Data.xlsx 가 없다. 140_source_data.R 을 먼저 돌린다")
}

## ----------------------------------------------------------- 그림 ----
# 2026-12-06 신설. 본그림과 보충그림을 제출물 자리로 복사한다.
#
# 원본은 figures_204 에 그대로 두고 여기서 이름만 원고 번호로 바꾼다. 분석 쪽
# 출력 이름을 바꾸면 그 그림을 만드는 스크립트와 140_source_data.R 의 패널 목록을
# 같이 고쳐야 하고, 돌릴 때마다 원본이 다시 옛 이름으로 생긴다. 제출물만 원고
# 버전으로 가는 쪽이 맞다.
#
# 보충그림은 번호가 어긋나 있다. 섬 그림이 S4 자리에 들어가면서 뒤가 한 칸씩
# 밀렸는데 출력 이름은 따라가지 않았다. 아래 표의 왼쪽이 디스크, 오른쪽이 원고다.
# 140_source_data.R 의 패널 매핑과 같은 표이며, 둘이 어긋나면 Source Data 의 시트와
# 그림 파일이 다른 그림을 가리키게 된다. 한쪽을 고치면 다른 쪽도 고칠 것.
#
# 싣지 않는 것. FigS6_heterogeneity(종별 이질성, EXCLUDE 참조), Fig2_retired_*,
# check_prophage_spans, 그리고 패널 단위 파일(Fig1a_workflow 등)이다. 패널 파일은
# 합본을 만드는 재료이지 제출물이 아니다.
hr("그림")
FIGDIR <- file.path(ROOT, "figures_204")
FG     <- file.path(SUB, "figure")
SFG    <- file.path(SUB, "supple_figure")
for (p in c(FG, SFG)) dir.create(p, showWarnings = FALSE, recursive = TRUE)

FIGMAP <- data.table(
  kind = c(rep("main", 6), rep("supp", 6)),
  src  = c("Fig1_mobilome", "Fig2_landscape", "Fig3_localisation",
           "Fig4_cargo", "Fig5_relations", "Fig6_species",
           "FigS1_catalog_quality", "FigS2_n50_thresholds", "FigS3_is_families",
           "FigS_islands", "FigS4_element_spans", "FigS5_cargo_composition"),
  dst  = c("Fig1_mobilome", "Fig2_landscape", "Fig3_localisation",
           "Fig4_cargo", "Fig5_relations", "Fig6_species",
           "FigS1_catalog_quality", "FigS2_n50_thresholds", "FigS3_is_families",
           "FigS4_islands", "FigS5_element_spans", "FigS6_cargo_composition"))
if (anyDuplicated(FIGMAP$dst)) stop("제출용 그림 이름이 겹친다: ",
  paste(unique(FIGMAP$dst[duplicated(FIGMAP$dst)]), collapse = ", "))

for (i in seq_len(nrow(FIGMAP))) {
  r   <- FIGMAP[i]
  out <- if (r$kind == "main") FG else SFG
  got <- FALSE
  for (ext in c("pdf", "png")) {
    s <- file.path(FIGDIR, paste0(r$src, ".", ext))
    if (!file.exists(s)) next
    file.copy(s, file.path(out, paste0(r$dst, ".", ext)), overwrite = TRUE)
    got <- TRUE
    man[[length(man) + 1]] <- data.table(
      item = if (r$kind == "main") "Figure" else "Supplementary Figure",
      sheet = paste0(r$dst, ".", ext),
      source = sub(paste0("^", ROOT, "/"), "", s),
      modified = format(file.mtime(s), "%Y-%m-%d %H:%M"),
      rows = NA_integer_, columns = NA_integer_)
  }
  if (!got) {
    missing <- c(missing, sprintf("%s : %s.pdf/.png",
                                  if (r$kind == "main") "Figure" else "Supp Figure", r$src))
    say("  없다: %s (%s 로 나갈 것)", r$src, r$dst)
  } else if (r$src != r$dst) {
    say("  %-24s -> %s", r$src, r$dst)
  } else {
    say("  %s", r$dst)
  }
}
say("")
say("본그림 %s/, 보충그림 %s/", sub(paste0("^", SUB, "/"), "", FG),
    sub(paste0("^", SUB, "/"), "", SFG))
say("FigS6_heterogeneity 는 투고분에서 뺐다. EXCLUDE 를 볼 것")

## -------------------------------------------------------- MANIFEST ----
M <- rbindlist(man)
fwrite(M, file.path(SUB, "MANIFEST.tsv"), sep = "\t")

hr("MANIFEST")
print(M[, .(item, sheet, rows, modified)])

if (length(missing)) {
  hr("원본을 찾지 못한 것")
  for (m in missing) say("  %s", m)
  say("")
  say("이름이 바뀌었거나 아직 만들지 않은 것이다. 찾아서 TABLES 를 고친다.")
}

## --------------------------------------- 일부러 뺀 것과 아직 안 정한 것 ----
# 아래 검사가 처음 돌았을 때 여덟 개가 걸렸고, 2026-10-27 에 하나씩 가렸다. 이유를
# 여기 적어 두어야 검사가 쓸모를 유지한다. 매번 같은 여덟 줄이 뜨면 읽지 않게 되고,
# 그러면 다음에 진짜로 빠진 것도 그 줄들 사이에 묻힌다.
#
# EXCLUDE 는 싣지 않기로 정한 것이고, PENDING 은 아직 정하지 않은 것이다. 둘을
# 나누는 이유는, 미정인 것이 조용히 제외된 것으로 굳어 버리는 일을 막기 위해서다.
EXCLUDE <- c(
  "tableS_representatives.csv" =
    "재구축 전 파일. 1,410 종이고 이 논문은 1,383 종이며 군집 이름 체계도 다르다",
  "tableS_representatives.tsv" =
    "위 파일의 다른 형식 사본",
  "tableS_catalog_9999.tsv" =
    "S1 에 싣는 .csv 와 행·열·내용이 같은 사본",
  "tableS_cohort.csv" =
    "Healthy 대 MASLD 비교표. 계획서 규칙 11 로 이 논문은 군 비교를 보고하지 않는다",
  "tableS_cohort_persample.csv" =
    "204 명의 개인 단위 임상 자료. 규칙 11 에 더해 동의 범위와 재식별 문제가 있다",
  "tableS_window_test.csv" =
    "열 이름이 n_h / n_m 인 군 비교의 잔재. 규칙 11",
  # 2026-11-22. 종별 이질성 탐색을 투고분에서 뺐다. Supp Fig S6 도 함께 뺐다.
  # 이유는 세 가지다. (1) 세 관계 x 설명 변수 9개 = 27칸의 post-hoc 이고, 유의한
  # 셋이 모두 한 관계에 몰려 있으며 서로 독립도 아니다. 본문에 먼저 올리면 "왜
  # 하필 그 아홉 개냐" 를 자초하는데, 심사자가 물어서 내면 "요청하신 대로
  # 확인했다" 가 된다. 같은 분석인데 읽히는 방식이 다르다. (2) 주 주장 어느
  # 것도 이 분석에 기대지 않는다. (3) 조립 인공물 쪽 방어는 N50 문턱 민감도와
  # mock 벤치마크가 이미 맡고 있고, 유전체 크기는 애초에 species별 회귀의
  # 공변량이라 그것이 이질성을 설명하지 못하는 것은 거의 당연하다.
  # **버린 분석이 아니라 보류한 분석이다.** 스크립트(S06_heterogeneity.R,
  # tableS_heterogeneity.R, check_het_*.R)와 수치는 그대로 둔다. 심사 답변에서
  # 쓰게 되면 그때 돌린다. MANUSCRIPT_PLAN 의 R6 절에 수치가 적혀 있다
  "tableS_heterogeneity_metareg.csv" =
    "종별 이질성 메타회귀 27칸. 2026-11-22 에 투고분에서 보류. 심사 답변용",
  "tableS_heterogeneity_phylum.csv" =
    "같은 탐색의 문별 부분군. 위와 함께 보류",
  # 2026-12-06. S7 에서 뺀 두 시트. 내부 요소와 외부 요소를 묶어 종 안 기울기의
  # 차이를 검정한 것인데, 그 문단을 Results 에서 뺐다. 주장이 기대지 않고, 묶음이
  # Fig 5b 의 구분과 어긋나며, defense 쪽 결과는 해석하지 않았다. 보류가 아니라
  # 싣지 않기로 한 것이다. 123_mundlak.R 과 원본 csv 는 그대로 둔다
  "mundlak_interaction_bakta.csv" =
    "내부/외부 요소 묶음의 기울기 차이 검정. 2026-12-06 에 해당 문단과 함께 제외",
  "tableS_mundlak_sensitivity_interaction.csv" =
    "같은 검정의 민감도. 위와 함께 제외",
  # 2026-12-06. mock 벤치마크를 투고분에서 뺐다. 은지님 결정이다. 표(옛 S6)와
  # Results 의 mock 문단, Methods 의 절차가 함께 빠진다. 스크립트(tableS_mock.R,
  # mock_bench*.sh, mock_truth.sh, check_mock_*.R)와 자료는 그대로 둔다.
  # 심사에서 검출 성능을 물으면 그때 돌린다.
  "tableS_mock_summary.csv" =
    "mock 벤치마크 요약. 2026-12-06 에 투고분에서 제외",
  "tableS_mock_by_reference.csv" =
    "참조 유전체별 회수율. 위와 함께 제외",
  # 2026-12-06. 섬 문단이 R5 로 옮겨가며 Mundlak 값을 쓰게 되어 이 시트를 가리키는
  # 자리가 없어졌다. 분석은 그대로 돌고 등록부에도 남는다. 표로만 싣지 않는다.
  "meta_island_summary.csv" =
    "섬 밀도의 species 별 메타분석. 2026-12-06 에 본문이 Mundlak 값을 쓰게 되어 제외")
PENDING <- c(
  "tableS_prevalence.csv" =
    "종 단위 표. 대표 1,383 개가 지금 카탈로그와 일치하는 것은 확인했다. S1 의 두 번째 시트로 넣을지 미정이며, 넣기 전에 completeness 열이 CheckM2 재계산 뒤 값인지 확인한다",
  "tableS_contiguity_adjustment.csv" =
    "Mundlak 이전의 연속성 보정 비교. 지금은 모든 모형이 log10 N50 을 공변량으로 넣고 N50 문턱 민감도를 따로 돌리므로 대체된 것으로 보이나, 계획서에 기록이 없어 확인이 남았다")

## ------------------------------------------------- 반대 방향의 검사 ----
# 여기까지는 "목록에 있는데 파일이 없는" 경우만 본다. 반대쪽, 곧 "파일은 있는데
# 목록에 없는" 경우는 아무 말 없이 지나간다. 2026-10-26 에 tableS_t4ss_sensitivity.csv
# 가 그렇게 빠졌고, Methods 는 그 표를 가리키고 있었다. 본문이 없는 표를 가리키는
# 것은 심사자가 먼저 발견한다.
#
# 모든 파일을 보지는 않는다. tableS_ 접두어는 "보조 표로 실으려고 만든 것" 이라는
# 뜻으로 쓰고 있으므로, 그 접두어만 본다.
hr("목록에 없는 tableS_ 파일")
listed <- unlist(lapply(TABLES, function(tb) unname(tb$sheets)))
onfile <- basename(list.files(FUN, pattern = "^tableS_.*\\.(csv|tsv)$"))
orphan <- setdiff(onfile, basename(listed))

# 2026-12-06. onfile 은 tableS_ 로 시작하는 파일만 훑는다. 그래서 EXCLUDE 에 적은
# 이름 중 그 틀 밖의 것(mundlak_interaction_bakta.csv 등)이 매번 "사라졌다" 로
# 걸렸다. 디스크에 멀쩡히 있는 파일이다. 존재 여부로 직접 본다.
gone <- names(EXCLUDE)[!file.exists(file.path(FUN, names(EXCLUDE)))]
if (length(gone)) {
  say("  제외 목록에 적어 둔 파일이 사라졌다: %s", paste(gone, collapse = ", "))
  say("  지웠다면 제외 목록에서도 빼는 것이 낫다")
  say("")
}

pend <- intersect(orphan, names(PENDING))
if (length(pend)) {
  say("  아직 정하지 않은 것")
  for (f in pend) say("    %-36s %s", f, PENDING[[f]])
  say("")
}

news <- setdiff(orphan, c(names(EXCLUDE), names(PENDING)))
if (length(news)) {
  say("  처음 보는 것")
  for (f in news) say("    %s", f)
  say("")
  say("  보조 표로 만들어 두고 어느 번호에도 넣지 않은 것이다. 싣는다면 TABLES 에,")
  say("  빼기로 했다면 이유와 함께 EXCLUDE 에, 아직 모르겠으면 PENDING 에 적는다.")
  say("  본문이 그 표를 가리키는지 먼저 확인한다.")
} else {
  say("  처음 보는 것은 없다 (일부러 뺀 것 %d, 미정 %d)",
      length(intersect(orphan, names(EXCLUDE))), length(pend))
}

hr("쓴 곳")
say("  %s", sub(paste0("^", ROOT, "/"), "", TB))
say("  %s", sub(paste0("^", ROOT, "/"), "", SD))
say("  %s", sub(paste0("^", ROOT, "/"), "", FG))
say("  %s", sub(paste0("^", ROOT, "/"), "", SFG))
say("  %s/MANIFEST.tsv", sub(paste0("^", ROOT, "/"), "", SUB))
say("")
say("MANIFEST 의 modified 가 원본보다 오래되면 사본이 낡은 것이다.")
say("다시 돌리면 맞춰진다. 손으로 복사하지 않는다.")
