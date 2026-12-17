#!/usr/bin/env Rscript
# check_t4ss_sensitivity.R
#
# 주 결과가 T4SS 만으로도 버티는가.
#
# 논문의 접합성 요소 구간 850 개 중 530 개(62%)가 T4SS, 229 개(27%)가 MOB,
# 91 개(11%)가 dCONJ 다. MOB 는 relaxase 만 있어 스스로 옮겨가지 못한다. 주
# 결과인 anti-defense ~ 접합성 요소의 종 안 기울기(+0.380 SD per SD)가 스스로
# 옮겨가는 T4SS 만으로도 남는지 본다.
#
# 자기 검증이 핵심이다. 같은 방식으로 850 개 전부를 쓴 값이 논문의 +0.380 에
# 가깝게 나와야, T4SS 만 쓴 값과의 비교가 의미를 갖는다. 멀면 노출 변수를 논문과
# 다르게 만든 것이므로 그 사실을 먼저 보고한다.
#
# 입력: check_span_models.csv (check_span_models.R 이 만든다)
# 아무것도 덮어쓰지 않는다.
#
# usage: conda activate R44_env ; Rscript check_t4ss_sensitivity.R

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
})
ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

hr("1. 입력")
d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
say("분석 집합 %d 균주, %d 종", nrow(d), uniqueN(d$species_cluster))

f <- file.path(FUN, "check_span_models.csv")
if (!file.exists(f)) stop("먼저 check_span_models.R 을 돌릴 것: ", f)
sp <- fread(f)
say("구간 %d 개 (T4SS %d, MOB %d, dCONJ %d)", nrow(sp),
    sp[grp == "T4SS", .N], sp[grp == "MOB", .N], sp[grp == "dCONJ", .N])

## external_ICE 는 구간이 아니라 wholeness 를 통과한 시스템 수를 Mb 로 나눈 값이다.
## 0 이 아닌 유전체가 489 개로 시스템 기준과 맞고, 구간 기준(453)과는 다르다.
## 논문 값과 같은 자로 비교하려면 T4SS 도 시스템으로 세어야 한다.
P2 <- file.path(ROOT, "phase2")
sys0 <- fread(file.path(P2, "conjscan_bakta_systems.tsv"))[wholeness >= 0.7]
sys0 <- sys0[genome_id %in% d$genome_id]
sys0[, grp := fifelse(grepl("/MOB$", model), "MOB",
            fifelse(grepl("/T4SS_", model), "T4SS",
            fifelse(grepl("/dCONJ_", model), "dCONJ", "other")))]
say("wholeness 통과 시스템 %d 건, 유전체 %d 개 (T4SS %d, MOB %d, dCONJ %d)",
    nrow(sys0), uniqueN(sys0$genome_id),
    sys0[grp == "T4SS", .N], sys0[grp == "MOB", .N], sys0[grp == "dCONJ", .N])
s_all <- sys0[, .(s_all = .N), by = genome_id]
s_t4  <- sys0[grp == "T4SS", .(s_t4 = .N), by = genome_id]
d <- merge(d, s_all, by = "genome_id", all.x = TRUE)
d <- merge(d, s_t4,  by = "genome_id", all.x = TRUE)
d[is.na(s_all), s_all := 0L]
d[is.na(s_t4),  s_t4  := 0L]

n_all <- sp[, .(n_all = .N), by = genome_id]
n_t4  <- sp[grp == "T4SS", .(n_t4 = .N), by = genome_id]
d <- merge(d, n_all, by = "genome_id", all.x = TRUE)
d <- merge(d, n_t4,  by = "genome_id", all.x = TRUE)
d[is.na(n_all), n_all := 0L]
d[is.na(n_t4),  n_t4  := 0L]
say("구간 보유 %d 유전체, T4SS 보유 %d 유전체",
    d[n_all > 0, .N], d[n_t4 > 0, .N])

## 방향에 주의. FINAL_NUMBERS 의 표기 external_ICE ~ adf 는 R 식 표기이므로
## 접합성 요소가 결과변수이고 anti-defense 가 설명변수다. 처음에 반대로 놓았더니
## +0.203 이 나왔고 자기 검증에 걸렸다.
d[, x := adf_sys / mb]
d[, `:=`(e_all = n_all / mb, e_t4 = n_t4 / mb,
         s_all_mb = s_all / mb, s_t4_mb = s_t4 / mb, lN50 = log10(N50))]

hr("2. 모형")
# Mundlak: 표준화한 노출을 종 평균과 편차로 나누고, 둘의 기울기를 따로 추정한다.
# 결과변수도 표준화하므로 기울기의 단위는 SD per SD 가 된다.
fit1 <- function(ycol, label) {
  yv <- d[[ycol]]
  yz <- (yv - mean(yv)) / sd(yv)
  z  <- (d$x - mean(d$x)) / sd(d$x)
  t <- data.table(yz, z, sp = d$species_cluster, mb = d$mb,
                  comp = d$completeness, lN50 = d$lN50)
  t[, zbar := mean(z), by = sp]
  t[, zdev := z - zbar]
  m <- suppressMessages(suppressWarnings(
    lmer(yz ~ zdev + zbar + mb + comp + lN50 + (1 | sp), data = t)))
  s <- summary(m)$coefficients
  ci_w <- s["zdev", "Estimate"] + c(-1.96, 1.96) * s["zdev", "Std. Error"]
  say("%-28s within %+.3f [%+.3f, %+.3f]   between %+.3f   t %.1f",
      label, s["zdev", "Estimate"], ci_w[1], ci_w[2], s["zbar", "Estimate"],
      s["zdev", "t value"])
  data.table(set = label, within = s["zdev", "Estimate"],
             lo = ci_w[1], hi = ci_w[2], between = s["zbar", "Estimate"],
             t = s["zdev", "t value"])
}

## 논문이 쓰는 열을 그대로 넣어 본다. 이것이 +0.380 을 재현하면, 위 두 줄과의
## 차이는 요소 측정을 어떻게 정의했느냐에서 온 것이다.
has_ext <- "external_ICE" %in% names(d)
r <- rbindlist(c(
  if (has_ext) list(fit1("external_ICE", "paper column external_ICE")) else NULL,
  list(fit1("s_all_mb", "systems per Mb, all"),
       fit1("s_t4_mb",  "systems per Mb, T4SS only"),
       fit1("e_all", "spans per Mb, all (850)"),
       fit1("e_t4",  "spans per Mb, T4SS only (530)"))))

if (has_ext) {
  say("")
  say("external_ICE 와 내 노출의 관계")
  say("  상관 (Pearson)        %.3f", cor(d$external_ICE, d$e_all))
  say("  external_ICE 범위     %.3f ~ %.3f", min(d$external_ICE), max(d$external_ICE))
  say("  구간/Mb 범위          %.3f ~ %.3f", min(d$e_all), max(d$e_all))
  say("  external_ICE 가 0 인 유전체 %d, 시스템이 0 인 유전체 %d, 구간이 0 인 유전체 %d",
      d[external_ICE == 0, .N], d[s_all == 0, .N], d[e_all == 0, .N])
  say("  external_ICE 와 시스템/Mb 상관  %.4f", cor(d$external_ICE, d$s_all_mb))
}

hr("3. 자기 검증")
say("논문의 값: within +0.380")
if (has_ext) say("논문 열로 다시 돌린 값: within %+.3f", r[set == "paper column external_ICE", within])
say("구간/Mb 로 돌린 값:   within %+.3f", r[set == "all spans (850)", within])
gap <- if (has_ext) abs(r[set == "paper column external_ICE", within] - 0.380) else
  abs(r[set == "all spans (850)", within] - 0.380)
if (gap > 0.05) {
  say("")
  say("*** 차이가 %.3f 이다. 변수를 논문과 다르게 만들었다는 뜻이다. ***", gap)
  say("*** 아래 비교는 두 집합 사이의 상대적 차이로만 읽을 것. ***")
}
if (gap <= 0.05) say("가깝다. 아래 비교를 그대로 읽어도 된다.")

hr("4. 판정")
a <- r[set == "systems per Mb, all"]; b <- r[set == "systems per Mb, T4SS only"]
say("시스템 기준으로 비교한다. 논문의 external_ICE 와 같은 세는 방식이다.")
say("all  %+.3f [%+.3f, %+.3f]", a$within, a$lo, a$hi)
say("T4SS %+.3f [%+.3f, %+.3f]", b$within, b$lo, b$hi)
say("")
if (b$lo > 0) {
  say("T4SS 만으로도 신뢰구간이 0 을 넘지 않는다. 결과가 버틴다.")
} else {
  say("T4SS 만으로는 신뢰구간이 0 을 포함한다. 결과가 MOB 에 기대고 있다.")
}
say("크기 변화: %+.1f%%", 100 * (b$within - a$within) / a$within)

fwrite(r, file.path(FUN, "check_t4ss_sensitivity.csv"))
say("")
say("written: check_t4ss_sensitivity.csv")
