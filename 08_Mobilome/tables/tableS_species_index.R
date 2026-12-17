#!/usr/bin/env Rscript
# tableS_species_index.R
#
# 종 하나로 찾는 시트를 만든다.
#
# 독자가 "내가 관심 있는 종에서 이 연관이 실제로 보이나" 를 물으면, 지금은 두
# 통합문서를 열어 손으로 맞춰야 한다. 위치는 S4 의 `by_species`, 기울기는 S7 의
# `species_slopes` 에 있고 둘 다 `species_cluster` 로 이어지지만 독자가 그걸 알
# 길이 없다. 한 행에 모아 둔다.
#
# **분석이 아니라 결합이다.** 새 수치를 만들지 않는다. 두 원본의 값을 그대로
# 옮기고, 상세(신뢰구간, 표준오차, 문, 목)는 원래 시트에 그대로 둔다. 찾아보기
# 시트는 "보이나 안 보이나" 에 답하는 데 필요한 것만 담는다.
#
# **추정되지 않은 종도 행을 남긴다.** 지우면 "이 종은 균주가 모자라 볼 수 없다" 를
# 독자가 알 수 없다. 그것이 이 표의 절반이다.
#
# 자기 검산을 붙인다. 옮긴 값이 원본과 한 자리라도 다르면 멈춘다.
#
# usage: Rscript tableS_species_index.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ------------------------------------------------------- 1. 읽기 ----
hr("1. 원본")
d  <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
loc <- fread(file.path(FUN, "bakta_location_by_species.csv"))
slp <- fread(file.path(FUN, "tableS_species_slopes.csv"))
say("분석 표 %d 균주 %d 종", nrow(d), uniqueN(d$species_cluster))
say("위치 종별 %d 행 (유전자 집합 %d 가지)", nrow(loc), uniqueN(loc$gene_set))
say("종별 기울기 %d 행", nrow(slp))

## ------------------------------------------------------ 2. 뼈대 ----
hr("2. 뼈대는 분석 집합의 모든 종")
# 분석 집합 138 종 전부가 행이 된다. 둘 중 어디에도 없는 종은 빈 칸으로 남고,
# 그 자체가 "볼 수 없었다" 는 보고다
nm <- d[nzchar(species) & !is.na(species), .(species = species[1]), by = species_cluster]
ix <- d[, .(n_strains = .N), by = species_cluster]
ix <- merge(ix, nm, by = "species_cluster", all.x = TRUE)
ix[is.na(species), species := ""]
setcolorder(ix, c("species_cluster", "species", "n_strains"))
say("뼈대 %d 종", nrow(ix))
stopifnot(nrow(ix) == uniqueN(d$species_cluster))

## ------------------------------------------------- 3. 위치 붙이기 ----
hr("3. 위치")
la <- loc[gene_set == "anti-defense",
          .(species_cluster, adf_genes_judgeable = genes_judgeable,
            adf_inside_pct = observed_pct, adf_expected_pct = expected_pct,
            adf_ratio = ratio, adf_readable = readable)]
ld <- loc[gene_set == "defense",
          .(species_cluster, def_genes_judgeable = genes_judgeable,
            def_inside_pct = observed_pct, def_expected_pct = expected_pct,
            def_ratio = ratio, def_readable = readable)]
if (!nrow(la)) stop("gene_set 값이 'anti-defense' 가 아니다: ",
                    paste(unique(loc$gene_set), collapse = ", "))
ix <- merge(ix, la, by = "species_cluster", all.x = TRUE)
ix <- merge(ix, ld, by = "species_cluster", all.x = TRUE)
say("위치가 있는 종: anti-defense %d, defense %d",
    ix[!is.na(adf_inside_pct), .N], ix[!is.na(def_inside_pct), .N])

## ---------------------------------------------- 4. 기울기 붙이기 ----
hr("4. 기울기")
# species_slopes 는 관계마다 열이 따로 있다. 찾아보기에는 기울기와 q 만 옮긴다.
# 신뢰구간과 표준오차는 species_slopes 에 그대로 있다
pairs <- grep("_slope$", names(slp), value = TRUE)
if (!length(pairs)) stop("species_slopes 에 _slope 로 끝나는 열이 없다: ",
                         paste(names(slp), collapse = ", "))
keep <- c("species_cluster", pairs, sub("_slope$", "_q_BH", pairs))
miss <- setdiff(keep, names(slp))
if (length(miss)) stop("species_slopes 에 없는 열: ", paste(miss, collapse = ", "))
# 2026-11-24. all.x 병합은 왼쪽에 없는 오른쪽 행을 조용히 버린다. species_slopes 의
# 종이 분석 표에 없으면 그대로 사라지고 아무도 모른다. 먼저 막는다.
lost <- setdiff(slp$species_cluster, ix$species_cluster)
if (length(lost))
  stop(sprintf("species_slopes 의 종 %d 개가 분석 표에 없다: %s",
               length(lost), paste(head(lost, 5), collapse = ", ")))
ix <- merge(ix, slp[, keep, with = FALSE], by = "species_cluster", all.x = TRUE)
say("관계 %d 개: %s", length(pairs), paste(sub("_slope$", "", pairs), collapse = ", "))
say("")
say("관계마다 기울기가 추정된 종 (species_slopes 의 %d 종 가운데)", nrow(slp))
for (v in pairs) say("  %-24s %d", sub("_slope$", "", v), ix[!is.na(get(v)), .N])
say("어느 관계든 하나라도 있는 종 %d / %d",
    ix[rowSums(!is.na(ix[, pairs, with = FALSE])) > 0, .N], nrow(ix))

## ------------------------------------------------------ 5. 검산 ----
hr("5. 옮긴 값이 원본과 같은가")
chk <- function(a, b, lab) {
  m <- merge(a, b, by = "species_cluster")
  bad <- 0L
  for (j in setdiff(names(a), "species_cluster")) {
    x <- m[[paste0(j, ".x")]]; y <- m[[paste0(j, ".y")]]
    if (is.null(x)) { x <- m[[j]]; next }
    d2 <- if (is.numeric(x)) max(abs(x - y), na.rm = TRUE) else sum(x != y, na.rm = TRUE)
    if (!is.finite(d2) || d2 > 1e-9) { bad <- bad + 1L; say("  어긋남 %s: %s", lab, j) }
  }
  bad
}
bad <- chk(la, ix[, names(la), with = FALSE], "위치 anti-defense") +
       chk(ld, ix[, names(ld), with = FALSE], "위치 defense") +
       chk(slp[, keep, with = FALSE], ix[, keep, with = FALSE], "기울기")
if (bad) stop("옮기는 과정에서 값이 바뀌었다")
say("모두 일치한다")

## ------------------------------------------------------ 6. 쓰기 ----
hr("6. 쓰기")
setorder(ix, -n_strains, species)
print(head(ix[, .(species, n_strains, adf_genes_judgeable, adf_inside_pct,
                  adf_expected_pct, adf_ratio)], 10))
say("")
say("볼 수 있는 범위")
say("  위치를 읽을 수 있는 종 (anti-defense, 유전자 10 개 이상): %d / %d",
    ix[adf_readable == TRUE, .N], nrow(ix))
any_slope <- rowSums(!is.na(ix[, pairs, with = FALSE])) > 0
say("  기울기가 하나라도 추정된 종: %d / %d", sum(any_slope), nrow(ix))
say("  둘 다 있는 종: %d", ix[adf_readable == TRUE][any_slope[ix$adf_readable %in% TRUE], .N])
fwrite(ix, file.path(FUN, "tableS_species_index.csv"))
say("")
say("written: tableS_species_index.csv (%d 행 %d 열)", nrow(ix), ncol(ix))
