#!/usr/bin/env Rscript
# tableS_r5.R
#
# R5 의 Supplementary Table 을 만든다. 네 개의 파일에서 네 개의 표가 나온다.
#
#   민감도          mundlak_sensitivity_bakta.csv            44 행 (11쌍 × 네 집합)
#   민감도, 상호작용 mundlak_interaction_sensitivity_bakta.csv  4 행
#   모든 칸의 계수   mundlak_effects_bakta.csv + fe_check_bakta.csv  11 행
#   cognate pair    phase4_adf_pairing_within_bakta.csv       9 행
#                   phase4_adf_pairing_bakta.csv              3 행
#   T4SS 민감도     check_t4ss_sensitivity.csv                5 행
#
# 2026-10-24. T4SS 민감도 표를 더했다. CONJScan 이 찾은 접합 시스템에는 접합 기구를
# 갖춘 T4SS 뿐 아니라 relaxase 만 있는 MOB 와 손상된 dCONJ 가 함께 들어 있다. 주
# 결과(anti-defense -> 접합 시스템)가 스스로 옮겨가는 T4SS 만으로도 남는지 보인다.
# 값은 손으로 적지 않고 check_t4ss_sensitivity.R 의 출력에서 읽는다.
#
# 번호는 붙이지 않는다. Supplementary 번호는 S8 이후의 심사가 끝난 뒤 한 번에 매긴다
# (MANUSCRIPT_PLAN.md). 파일 이름은 내용으로 짓고 `tableS_` 접두어만 맞춘다.
#
# 세 가지를 검사하고 어긋나면 멈춘다.
#
#   1. 두 Mundlak 파일의 within 과 between 이 같은 값인지. 계산 경로가 달라 12번째
#      자리에서 갈리므로 허용 오차를 둔다. 같으면 한 번만 싣는다. 같은 수를 두 열로
#      내보내면 독자가 다른 추정이라고 읽는다.
#   2. 행 수와 쌍의 수. 11, 44, 4, 9, 3.
#   3. 민감도의 primary 집합이 주 결과와 같은 값인지. 다르면 둘 중 하나가 낡은 것이다.
#
# cognate 의 두 파일은 합치지 않는다. within 쪽은 종을 통제한 OR 이고 pooled 쪽은
# 통제 없는 공존이며, 열 구성도 다르다. 한 표에 넣으면 같은 분석의 변형으로 읽힌다.
#
# usage: Rscript tableS_r5.R
#   environment: R44_env
#   output: analysis/rework/function_204/tableS_*.csv

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")

rd <- function(f) {
  p <- file.path(FUN, f)
  if (!file.exists(p)) stop("없는 파일: ", p)
  fread(p)
}

sens <- rd("mundlak_sensitivity_bakta.csv")
intr <- rd("mundlak_interaction_sensitivity_bakta.csv")
eff  <- rd("mundlak_effects_bakta.csv")
fec  <- rd("fe_check_bakta.csv")
cgw  <- rd("phase4_adf_pairing_within_bakta.csv")
cgp  <- rd("phase4_adf_pairing_bakta.csv")

t4f <- file.path(FUN, "check_t4ss_sensitivity.csv")
if (!file.exists(t4f)) stop("먼저 check_t4ss_sensitivity.R 을 돌릴 것: ", t4f)
t4 <- fread(t4f)

## ------------------------------------------------------------- 검사 ----
chk <- function(ok, msg) if (!ok) stop(msg) else cat("  ok  ", msg, "\n")

cat("행 수\n")
chk(nrow(eff)  == 11L, sprintf("mundlak_effects 11 행 (지금 %d)", nrow(eff)))
chk(nrow(fec)  == 11L, sprintf("fe_check 11 행 (지금 %d)", nrow(fec)))
chk(nrow(sens) == 44L, sprintf("민감도 44 행 (지금 %d)", nrow(sens)))
chk(nrow(intr) ==  4L, sprintf("상호작용 4 행 (지금 %d)", nrow(intr)))
chk(nrow(cgw)  ==  9L, sprintf("cognate within 9 행 (지금 %d)", nrow(cgw)))
chk(nrow(cgp)  ==  3L, sprintf("cognate pooled 3 행 (지금 %d)", nrow(cgp)))
chk(nrow(t4)   ==  5L, sprintf("T4SS 민감도 5 행 (지금 %d)", nrow(t4)))

cat("\n쌍의 수\n")
chk(uniqueN(sens[, .(outcome, exposure)]) == 11L, "민감도의 쌍 11")
chk(uniqueN(sens$set) == 4L, "민감도의 집합 4")

# 2026-11-22 신설. 민감도 표가 보정 p 를 들고 오는지 본다. 없으면
# 124_mundlak_sensitivity.R 이 옛 버전이다
cat("\n민감도의 보정 p\n")
chk(all(c("family", "within_padj") %in% names(sens)),
    "family 와 within_padj 가 있다 (124_mundlak_sensitivity.R 2026-11-22 이후)")

## 두 Mundlak 파일의 중복 열
m <- merge(eff[, .(outcome, exposure, within, between)],
           fec[, .(outcome, exposure, within_beta, between_beta)],
           by = c("outcome", "exposure"))
cat("\n두 파일의 중복 열\n")
chk(nrow(m) == 11L, sprintf("outcome × exposure 로 11 행이 붙음 (지금 %d)", nrow(m)))
TOL <- 1e-6
dw <- max(abs(m$within  - m$within_beta))
db <- max(abs(m$between - m$between_beta))
cat(sprintf("     within 최대 차 %.3g, between 최대 차 %.3g (허용 %.0e)\n", dw, db, TOL))
chk(dw < TOL, "within 이 두 파일에서 같다")
chk(db < TOL, "between 이 두 파일에서 같다")

## 민감도의 primary 가 주 결과와 같은가
pr <- sens[grepl("primary", set), .(outcome, exposure, within)]
cmp <- merge(pr, eff[, .(outcome, exposure, eff_within = within)],
             by = c("outcome", "exposure"))
cat("\n민감도의 primary 대 주 결과\n")
chk(nrow(cmp) == 11L, "11 쌍이 모두 대응됨")
dp <- max(abs(cmp$within - cmp$eff_within))
cat(sprintf("     최대 차 %.3g\n", dp))
chk(dp < TOL, "민감도의 primary 가 주 결과와 같다")

## T4SS 민감도가 주 결과를 재현하는가
# check_t4ss_sensitivity.R 은 논문이 쓰는 external_ICE 열로도 한 번 돌린다. 그 값이
# mundlak_effects 의 within_std 와 어긋나면 두 계산이 다른 변수를 쓴 것이므로, 표에
# 실린 비교가 뜻을 잃는다.
main <- eff[outcome == "external_ICE" & exposure == "adf", within_std]
pap  <- t4[grepl("paper column", set), within]
cat("\nT4SS 민감도의 자기 검증\n")
chk(length(pap) == 1L, "논문 열로 돌린 행이 하나 있다")
cat(sprintf("     주 결과 %+.3f, 논문 열로 다시 돌린 값 %+.3f, 차 %.3g\n",
            main, pap, abs(main - pap)))
chk(abs(main - pap) < 0.01, "T4SS 민감도가 주 결과를 재현한다")

## ------------------------------------------------------------- 표 1 ----
# 민감도. 11쌍 × 네 집합. base 와 ratio 는 뺀다. base 는 primary 행의 되풀이이고,
# ratio 는 기준값이 0 에 가까운 칸에서 16.9, 29.7 같은 값이 되어 표에서 오해를 부른다.
# 비가 필요하면 within 을 primary 행으로 나누면 된다.
#
# 2026-11-22. family 와 within_padj 를 더했다. 주 분석의 판정(cond1)은 **보정된**
# p 를 쓰는데 이 표는 보정 전 p 만 주고 있었다. 그러면 독자가 "750 kb 에서도 판정이
# 유지되나" 를 같은 잣대로 물을 수 없다. 보정은 124_mundlak_sensitivity.R 이
# 집합마다 주 분석과 같은 묶음 구조로 건다.
t1 <- sens[, .(outcome, exposure, family, set, n, species,
               within, within_se, within_p, within_padj,
               between, between_p, sign_kept)]
setorder(t1, exposure, outcome, set)

## ------------------------------------------------------------- 표 2 ----
t2 <- intr[, .(set, within_internal, within_external, p_within, p_between)]

## ------------------------------------------------------------- 표 3 ----
# 모든 칸의 계수. 중복 열은 Mundlak 쪽 하나만 싣는다.
t3 <- merge(
  eff[, .(outcome, exposure, family,
          within, within_se, within_p, within_padj,
          between, between_se, between_p,
          within_std, within_std_se, between_std, between_std_se,
          meta, meta_lo, meta_hi, meta_p, meta_k, meta_pos,
          cond1, cond2, verdict)],
  fec[, .(outcome, exposure,
          re_beta, re_se, re_p, re_padj,
          fe_beta, fe_se, fe_p, fe_padj)],
  by = c("outcome", "exposure"))
setorder(t3, exposure, outcome)

## -------------------------------------------------------- 표 4 와 5 ----
t4c <- copy(cgw); setorder(t4c, anti, model)
t5c <- copy(cgp); setorder(t5c, anti)

## ------------------------------------------------------------- 표 6 ----
# T4SS 민감도. 행 이름은 check_t4ss_sensitivity.R 이 붙인 그대로 둔다.
t6 <- t4[, .(set, within = round(within, 4), lo = round(lo, 4), hi = round(hi, 4),
             between = round(between, 4), t = round(t, 2))]

## ------------------------------------------------------------- 출력 ----
out <- list(
  tableS_mundlak_sensitivity          = t1,
  tableS_mundlak_sensitivity_interaction = t2,
  tableS_mundlak_full                 = t3,
  tableS_cognate_within               = t4c,
  tableS_cognate_pooled               = t5c,
  tableS_t4ss_sensitivity             = t6)

cat("\n쓴 파일\n")
for (nm in names(out)) {
  p <- file.path(FUN, paste0(nm, ".csv"))
  fwrite(out[[nm]], p)
  cat(sprintf("  %-42s %3d 행 %2d 열\n", basename(p), nrow(out[[nm]]), ncol(out[[nm]])))
}

## -------------------------------------------------- 표에 넣을 각주거리 ----
cat("\n표의 각주에 쓸 것\n")
v <- t3[, .N, by = verdict][order(-N)]
cat("  11절 판정의 분포\n")
print(v)

nsig <- sens[within_p < 0.05, .N, by = set][order(set)]
cat("\n  집합별 유의한 칸의 수 (11 중, 보정 전)\n")
print(nsig)

# 2026-11-22 신설. 보정 후로도 센다. 본문이 쓰는 잣대가 이쪽이다
cat("\n  집합별 유의한 칸의 수 (11 중, BH 보정 후)\n")
print(sens[within_padj < 0.05, .N, by = set][order(set)])

cat("\n  주 결과 두 칸이 집합마다 cond1 을 통과하는가\n")
print(sens[(outcome == "external_ICE" & exposure == "adf") |
           (outcome == "external_prophage" & exposure == "defence"),
           .(outcome, set, within = round(within, 5),
             p = signif(within_p, 2), padj = signif(within_padj, 2),
             cond1 = within_padj < 0.05)][order(outcome, set)])

cat("\n  집합별 n 과 종 수\n")
print(unique(sens[, .(set, n, species)]))

cat("\n  cognate within 의 모형\n")
print(unique(cgw$model))

cat("\n민감도 표는 primary 열을 따로 두지 않았다. 집합 이름으로 구분한다\n")

cat("\n  T4SS 민감도, 본문과 Methods 에 적을 것\n")
a_ <- t4[set == "systems per Mb, all"]; b_ <- t4[set == "systems per Mb, T4SS only"]
cat(sprintf("    전체 %+.3f [%+.3f, %+.3f]\n", a_$within, a_$lo, a_$hi))
cat(sprintf("    T4SS %+.3f [%+.3f, %+.3f]\n", b_$within, b_$lo, b_$hi))
cat(sprintf("    T4SS 만으로 %s\n",
            if (b_$lo > 0) "신뢰구간이 0 을 넘지 않는다" else "신뢰구간이 0 을 포함한다"))
