#!/usr/bin/env Rscript
# tableS_species_slopes.R   (v1, 2026-11-21)
#
# Fig 6a-c 의 species 별 기울기를 표로 낸다.
#
# 왜 필요한가. Fig 6 a-c 는 y 축이 이름이 아니라 기울기 순위다. 그림이 말하는 것은
# "species 들이 전반적으로 어느 쪽으로 기울었나" 이고 개별 species 의 정체가 아니다.
# 그래서 그림에는 이름을 넣지 않았다. 이름을 유의한 것만 적는 안도 검토했으나
# 접었다. 여기서 개별 유의성은 거의 그 species 의 strain 수를 따라가므로(strain 10
# 개인 species 는 어떤 기울기로도 p<0.05 에 닿기 어렵다) 유의한 것만 적으면
# "관계가 일어나는 species" 가 아니라 "잘 샘플링된 species" 에 이름을 붙이게 된다.
# 세 패널의 유의 species 수도 20 / 9 / 소수로 크게 달라, 나란히 두면 그 차이가
# relation 의 세기 차이로 잘못 읽힌다.
#
# 그래서 정체는 이 표로 낸다. 독자는 기울기와 strain 수를 같이 보게 되고,
# Results 는 "20 species 에서 개별적으로 유의했으며 모두 양의 방향이었다" 를 쓰고
# 이 표를 가리킬 수 있다.
#
# 자리: Supplementary Table S7 (Between-species heterogeneity) 의 species_slopes 시트.
#       Fig 6 이 묻는 것이 species 간 일치 여부이므로 S7 의 주제와 같다.
#
# 단위: 기울기는 Fig 6 과 같은 표준화 척도다. 즉 species 안에서 구한 원 기울기에
#       분석집합 전체의 sd(x)/sd(y) 를 곱한 값이고, "x 가 1 SD 늘 때 y 가 몇 SD
#       느는가" 로 읽는다. species 마다 자기 SD 로 나눈 것이 아니다(그렇게 하면
#       species 간 비교가 안 된다). 원 기울기와 표준오차는 Fig 6 의 Source Data 에
#       있다.
#
# P 는 그 species 의 회귀에서 나온 보정 전 값이고, Fig 6 a-c 의 색이 쓰는 값이다.
# q 는 relation 별로 따로 BH 보정한 값이다. 그림의 색과 q 는 기준이 다르므로
# 표 범례에 그 점을 적는다.
#
# 빈 칸은 그 species 에서 모형이 적합되지 않았다는 뜻이다. 125_fig5_inputs.R 의
# per_species() 가 strain 10 개 미만인 species 와 노출 변수의 서로 다른 값이 3 개
# 미만인 species 를 버린다. 그래서 relation 마다 species 집합이 다르다.
#
# 2026-12-06. 접합 칸은 여기에 규칙이 하나 더 걸린다. per_species() 가 접합 보유량을
# 쓰는 칸에서 Actinomycetota 를 적합 전에 뺀다. 그 門에서 제4형 분비 기구가 한 건도
# 검출되지 않았고, 남는 신호는 relaxase 몇 건뿐이어서 species 수준에서 접합 보유량으로
# 해석할 수 없다. 세 칸의 species 수는 이 스크립트가 끝에서 출력하며,
# fig5_meta_bakta.csv 의 species 열과 같아야 한다. 표 범례에는 그 출력값을 적는다.
#
# inputs (analysis/rework/function_204/)
#   fig5_species_bakta.csv          125_fig5_inputs.R
#   tableS_catalog_9999.csv         분류(phylum, order) 를 붙이려고 읽는다
#
# output: analysis/rework/function_204/tableS_species_slopes.csv
# usage:  Rscript tableS_species_slopes.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ---------------------------------------------------------------- data ----
hr("1. data")
sp <- fread(file.path(FUN, "fig5_species_bakta.csv"))
KEYS <- c("adf_ICE", "def_prophage", "def_IS")
sp <- sp[cell %in% KEYS]
say("rows %d, species %d, relations %d", nrow(sp), uniqueN(sp$species_cluster),
    uniqueN(sp$cell))
print(sp[, .(species = .N, n_min = min(n), n_max = max(n)), by = cell])

## 분류. 어느 열이 있는지 파일을 보고 정한다. 열 이름을 추측하지 않는다.
cat_file <- file.path(FUN, "tableS_catalog_9999.csv")
cn  <- names(fread(cat_file, nrows = 0))
WANT <- c("phylum", "order")
have <- WANT[WANT %in% cn]
if (length(have) < length(WANT))
  say("*** 카탈로그에 없는 분류 열: %s (있는 열: %s) ***",
      paste(setdiff(WANT, have), collapse = ", "), paste(cn, collapse = ", "))
if (length(have) > 0) {
  tax <- unique(fread(cat_file, select = c("species_cluster", have)),
                by = "species_cluster")
  sp  <- merge(sp, tax, by = "species_cluster", all.x = TRUE)
  for (v in have)
    if (sp[is.na(get(v)) | get(v) == "", .N] > 0)
      say("*** %s 가 빈 species 행 %d 개 ***", v, sp[is.na(get(v)) | get(v) == "", .N])
}

## ------------------------------------------------------- 2. BH per cell ----
hr("2. relation 별 BH 보정")
sp[, q := p.adjust(p, "BH"), by = cell]
print(sp[, .(sig_p = sum(p < 0.05), sig_q = sum(q < 0.05),
             sig_p_up = sum(p < 0.05 & beta_std > 0),
             sig_q_up = sum(q < 0.05 & beta_std > 0)), by = cell])

## ------------------------------------------------------------- 3. wide ----
hr("3. relation 을 열로 펼친다")
# 열 이름에 ICE 를 쓰지 않는다. 검출한 것은 CONJScan 의 접합 시스템이다
PRE <- c(adf_ICE = "adf_conjugation", def_prophage = "defense_prophage",
         def_IS = "defense_IS")
sp[, pre := PRE[cell]]

w <- dcast(sp, species_cluster ~ pre,
           value.var = c("beta_std", "lo_std", "hi_std", "p", "q"))
# dcast 가 붙이는 "값_접두어" 를 "접두어_뜻" 으로 바꾼다
NM <- c(beta_std = "slope", lo_std = "CI_low", hi_std = "CI_high",
        p = "P", q = "q_BH")
for (v in names(NM)) for (pr in PRE) {
  old <- paste0(v, "_", pr)
  if (old %in% names(w)) setnames(w, old, paste0(pr, "_", NM[[v]]))
}

## species 단위 정보. n 은 relation 과 무관하게 같은 값이므로 하나만 집는다
meta_cols <- c("species_name", have, "n")
info <- unique(sp[, c("species_cluster", meta_cols), with = FALSE],
               by = "species_cluster")
if (sp[, uniqueN(n), by = species_cluster][V1 > 1, .N] > 0)
  stop("한 species 안에서 n 이 다르다. 입력을 확인해야 한다")
setnames(info, "n", "n_strains")

tab <- merge(info, w, by = "species_cluster")
ORD <- c("species_name", "species_cluster", have, "n_strains",
         unlist(lapply(PRE, function(pr) paste0(pr, "_", NM))))
setcolorder(tab, intersect(ORD, names(tab)))
tab <- tab[order(species_name)]

for (v in names(tab)) if (is.numeric(tab[[v]]) && !v %in% c("n_strains"))
  tab[, (v) := signif(get(v), 4)]

## ------------------------------------------------------------- 4. check ----
hr("4. 검산")
# 표의 값이 그림의 값과 같아야 한다. Fig 6 의 부제가 쓰는 수를 다시 센다
for (k in KEYS) {
  pr <- PRE[[k]]
  s  <- tab[[paste0(pr, "_slope")]]; pv <- tab[[paste0(pr, "_P")]]
  ok <- !is.na(s)
  say("%-16s species %2d, positive %2d, P<0.05 up %2d down %2d",
      k, sum(ok), sum(s[ok] > 0), sum(ok & pv < 0.05 & s > 0),
      sum(ok & pv < 0.05 & s < 0))
}
say("위 네 수는 fig5_meta_bakta.csv 의 species, positive, sig_pos, sig_neg 와 같아야 한다")

out <- file.path(FUN, "tableS_species_slopes.csv")
fwrite(tab, out)
say("written: %s  (%d rows, %d cols)", basename(out), nrow(tab), ncol(tab))
print(names(tab))

hr("done")
