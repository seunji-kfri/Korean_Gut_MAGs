#!/usr/bin/env Rscript
# 124_mundlak_sensitivity.R
#
# Checks that DECISION_RULES.md requires, redone under the section 11 estimator
# (Mundlak within-species slope).
#
# 1. Cargo check (Fig 4b). Anti-defense genes counted in all positions, and only
#    those outside any element (outside on an element-carrying contig, or on a
#    contig with no element), as in bakta_location_analysis.R section 6. Both
#    exposures are gene counts per Mb from bakta_adf_location.csv, so the two
#    bars of Fig 4b share a unit (before, "all" used systems per Mb).
#    The random-intercept fit must reproduce the logged +0.0787 (ICE) and
#    +0.0246 (prophage).
# 2. N50 threshold, sections 7 and 8-4. Element annotation exists only for the
#    N50 >= 500 kb set, so the thresholds are 500 kb, 750 kb and 1 Mb (upward).
#    The 200 and 300 kb thresholds promised in section 7 cannot be run without
#    annotating more genomes. A change of sign disqualifies a relation (8-4);
#    shrinking does not.
# 3. Actinomycetota excluded (manuscript plan S6; CONJScan has no AICE model).
#
# output (function_204/)
#   mundlak_cargo_bakta.csv
#   mundlak_sensitivity_bakta.csv
#   mundlak_interaction_sensitivity_bakta.csv
#
# usage: Rscript 124_mundlak_sensitivity.R

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")
q   <- function(e) suppressMessages(suppressWarnings(e))

## ---------------------------------------------------------------- data ----
hr("data")
d   <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
ic  <- fread(file.path(FUN, "phase3_island_counts_bakta.csv"))[, .(genome_id, n_islands)]
tax <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[, .(genome_id, phylum)]
adl <- fread(file.path(FUN, "bakta_adf_location.csv"))
d <- Reduce(function(a, b) merge(a, b, by = "genome_id", all.x = TRUE), list(d, ic, tax))
if (anyNA(d$n_islands) || anyNA(d$phylum)) stop("missing island counts or phylum")

g <- adl[, .(adf_all_g = .N,
             adf_free_g = sum(where %in% c("outside, same contig", "contig has no element"))),
         by = genome_id]
d <- merge(d, g, by = "genome_id", all.x = TRUE)
d[is.na(adf_all_g), `:=`(adf_all_g = 0L, adf_free_g = 0L)]
d[, `:=`(logn50 = log10(N50), sp = factor(species_cluster), isl = n_islands / mb,
         adfg = adf_all_g / mb, adff = adf_free_g / mb,
         # 2026-11-18. 요소 안에 있는 것만. 전체에서 요소 밖을 빼면 된다.
         # Fig 5b 가 막대 셋이 되면서 필요해졌다. 아래 주석 참고
         adfi = (adf_all_g - adf_free_g) / mb)]
say("strains %d, species %d; anti-defense genes %d, outside any element %d",
    nrow(d), uniqueN(d$sp), sum(d$adf_all_g), sum(d$adf_free_g))
COV  <- "mb + completeness + logn50"
MEAS <- c("internal_IS", "external_prophage", "external_ICE")

fitW <- function(dat, y, x) {
  dd <- copy(dat)
  dd[, xr := get(x)]
  dd[, xm := mean(xr), by = sp]
  dd[, xw := xr - xm]
  f <- q(lmer(as.formula(sprintf("%s ~ xw + xm + %s + (1 | sp)", y, COV)), data = dd))
  cf <- summary(f)$coefficients
  # 2026-11-18. 표준화 기울기도 같이 낸다. 123_mundlak.R 의 fitM 과 같은 방식이다.
  #
  # Fig 5b 가 원단위를 쓰는 바람에 두 가지가 어긋났다. 하나, 같은 관계인데 a 는
  # +0.380, b 는 +0.177 로 다른 숫자가 되어 한 그림 안에서 단위가 갈렸다. 둘,
  # 설명변수마다 분산이 달라 막대 높이를 서로 견줄 수 없었다. 요소 안 유전자만
  # 쓴 기울기가 전체보다 커 보이는 것이 그 탓이다. 표준화하면 셋이 같은 화폐가
  # 되어 "설명변수가 1 SD 움직일 때 요소 밀도가 몇 SD 움직이나" 로 읽힌다.
  dd[, `:=`(ys = as.numeric(scale(get(y))), xs = as.numeric(scale(xr)))]
  dd[, xsm := mean(xs), by = sp]
  dd[, xsw := xs - xsm]
  g <- q(lmer(as.formula(sprintf("ys ~ xsw + xsm + %s + (1 | sp)", COV)), data = dd))
  cg <- summary(g)$coefficients
  data.table(outcome = y, exposure = x, n = nrow(dd), species = uniqueN(dd$sp),
             within = cf["xw", 1], within_se = cf["xw", 2], within_p = cf["xw", 5],
             between = cf["xm", 1], between_p = cf["xm", 5],
             within_std = cg["xsw", 1], within_std_se = cg["xsw", 2],
             within_std_p = cg["xsw", 5])
}
fitRE <- function(dat, y, x) {
  f <- q(lmer(as.formula(sprintf("%s ~ %s + %s + (1 | sp)", y, x, COV)), data = dat))
  summary(f)$coefficients[x, 1]
}

## ------------------------------------------------------ 1. cargo check ----
hr("1. cargo check, Mundlak, gene counts for both bars")
# 2026-12-06. 기대값을 +0.0787 / +0.0246 에서 올렸다. 그 둘은 bakta_location_analysis.R
# 이 **2026-11-23 규약 정렬 이전**에 남긴 로그다. 그날 그 스크립트가 cargo 규약에
# 맞춰졌고 바뀐 것이 둘이다. 겹침 규칙이 중점 규칙으로 바뀌었고(1,071 bp 중 4 bp 만
# 걸친 J0071C1 CNFJDP_00840 이 요소 밖으로 간다), 양쪽에 걸친 유전자 6 개가 both 로
# 따로 나갔다. 두 번째는 안쪽에 남으므로 바깥 수를 바꾸지 않는다.
#
# 그래서 노출 adff 의 분자가 하나 늘었다. 2441 - (370 + 247 + 6) = 1,818 이고,
# 정렬 이전에는 2441 - (375 + 249) = 1,817 이었다. 위 data 줄이 1,818 을 찍으므로
# 지금 입력은 원고 규약과 정확히 맞는다. 기대값 쪽이 묵은 것이다.
#
# 프로파지 계수가 비율로 크게 움직인 것은 그 계수가 0.025 로 작아서다. 절대 변화는
# 0.0027 이다. ICE 쪽은 0.0008 이다.
#
# 가드는 없애지 않는다. 규약이 또 바뀌면 여기서 걸려야 한다.
ADFF_OUTSIDE <- 1818L   # 2441 - (370 prophage + 247 ICE + 6 both)
n_adff <- d[, sum(adf_free_g)]
if (n_adff != ADFF_OUTSIDE)
  stop(sprintf("요소 밖 anti-defense 유전자가 %d 다. 규약이 바뀌었으면 아래 기대값도 함께 고칠 것 (기대 %d)",
               n_adff, ADFF_OUTSIDE))
re_ice <- fitRE(d, "external_ICE", "adff"); re_ph <- fitRE(d, "external_prophage", "adff")
say("check, random intercept with outside genes: ICE %+.4f (expected +0.0795), prophage %+.4f (expected +0.0273)",
    re_ice, re_ph)
ok <- abs(re_ice - 0.0795) < 5e-4 && abs(re_ph - 0.0273) < 5e-4
say("-> %s", if (ok) "reproduced" else "DOES NOT REPRODUCE")
if (!ok) stop("outside-gene exposure differs from the 2026-11-23 localisation convention")

# 2026-11-18. 막대가 둘에서 셋이 되었다.
#
# 이 검사가 막으려는 것은 설명변수가 결과변수의 대리 지표가 되는 일이다. 설명변수가
# anti-defense 유전자 수인데 그중 26% 가 요소 안에 있다. 요소를 많이 가진 균주는 그
# 안에 실린 유전자 때문에 설명변수 값이 올라가므로, 요소 수로 요소 수를 예측하는
# 꼴이 된다. `adff`(요소 밖)는 그 고리를 끊은 설명변수다.
#
# `adfi`(요소 안)는 고리가 그대로 살아 있는 쪽이고, 거의 기계적으로 양수가 나온다.
# 그것을 그리는 이유는 **눈금**이다. 순수한 순환이 얼마나 큰 값을 만드는지 보여야
# 독자가 All genes 의 크기를 가늠할 수 있다. 전에는 그 기준이 없어서 +0.157 이 큰지
# 작은지 판단할 길이 없었다.
#
# 주의. 쪼개는 것은 **설명변수**이지 결과변수가 아니다. 그러므로 세 기울기는 서로
# 더해지지 않는다. 이 패널은 분해가 아니라 **대조**다.
cg <- rbindlist(list(
  fitW(d, "external_prophage", "adfg"), fitW(d, "external_prophage", "adfi"),
  fitW(d, "external_prophage", "adff"),
  fitW(d, "external_ICE", "adfg"), fitW(d, "external_ICE", "adfi"),
  fitW(d, "external_ICE", "adff")))
cg[, set := rep(c("All genes", "Inside elements", "Outside elements"), 2)]
print(cg[, .(outcome, set, within = round(within, 4),
             within_std = round(within_std, 4), se_std = round(within_std_se, 4),
             p = signif(within_std_p, 2), between = round(between, 4))])
# 2026-11-18. 표준화가 제대로 되었는지 직접 본다. 접합에서 All genes 와 Inside
# elements 의 표준화 값이 소수 넷째 자리까지 같게 나와서(0.3768 대 0.3767) 버그를
# 의심할 만했다. 표준화 기울기는 원단위 기울기에 sd(x)/sd(y) 를 곱한 값이고,
# **sd(x) 는 결과변수와 무관**하다. 그러므로 설명변수끼리의 sd 비는 두 결과변수에서
# 같아야 한다. 같으면 계산은 맞고 값이 겹친 것은 우연이다
sds <- d[, .(adfg = sd(adfg), adfi = sd(adfi), adff = sd(adff),
             ph = sd(external_prophage), ice = sd(external_ICE))]
say("sd: adfg %.4f, adfi %.4f, adff %.4f  (adfg/adfi %.3f, adff/adfi %.3f)",
    sds$adfg, sds$adfi, sds$adff, sds$adfg / sds$adfi, sds$adff / sds$adfi)
say("    outcome sd: prophage %.4f, ICE %.4f", sds$ph, sds$ice)
for (o in c("external_prophage", "external_ICE")) {
  r <- cg[outcome == o]
  say("  %-18s implied sd(x)/sd(y): %s", o,
      paste(sprintf("%s %.3f", r$set, r$within_std / r$within), collapse = "; "))
}

# a 와의 대조. 같은 관계이므로 All genes 의 표준화 값이 Fig 5a 의 값 근처여야 한다
say("check: All genes std, prophage %+.3f (Fig 5a %+.3f), ICE %+.3f (Fig 5a %+.3f)",
    cg[outcome == "external_prophage" & set == "All genes", within_std], 0.137,
    cg[outcome == "external_ICE" & set == "All genes", within_std], 0.380)
fwrite(cg, file.path(FUN, "mundlak_cargo_bakta.csv"))

## ---------------------------------------------- 2 and 3. sensitivity ----
# 2026-11-22. `family` 를 더했다. 123_mundlak.R 의 묶음과 같아야 한다.
# BH 보정을 집합마다 같은 묶음 구조로 걸기 위해서다 (아래).
CELLS <- rbind(
  data.table(outcome = MEAS, exposure = "defence", family = "A"),
  data.table(outcome = MEAS, exposure = "adf",     family = "A"),
  data.table(outcome = c(MEAS, "adf"), exposure = "isl", family = "B"),
  data.table(outcome = "adf", exposure = "defence", family = "single"))

SETS <- list(
  "N50 >= 500 kb (primary)" = d,
  "N50 >= 750 kb"           = d[N50 >= 7.5e5],
  "N50 >= 1 Mb"             = d[N50 >= 1e6],
  "Actinomycetota excluded" = d[phylum != "Actinomycetota"])

hr("2. N50 thresholds and 3. Actinomycetota excluded: within slopes")
for (nm in names(SETS)) say("  %-26s strains %4d, species %3d", nm,
                            nrow(SETS[[nm]]), uniqueN(SETS[[nm]]$sp))
se <- rbindlist(lapply(names(SETS), function(nm)
  cbind(set = nm, rbindlist(lapply(seq_len(nrow(CELLS)), function(i)
    fitW(SETS[[nm]], CELLS$outcome[i], CELLS$exposure[i]))))))

# 2026-11-22. 집합마다 BH 보정을 건다. 묶음 구조는 주 분석과 같다.
#
# 왜 필요한가. 주 분석의 판정(cond1)은 **보정된** p 를 쓰는데 이 표는 보정 전 p 만
# 주고 있었다. 그러면 독자가 "750 kb 에서도 판정이 유지되나" 를 **같은 기준으로**
# 물을 수 없다. 보정 전 p 끼리 비교하는 것은 주 분석과 다른 잣대다.
#
# 2026-11-22 에 묶음을 11칸 하나로 바꾸면 `방어 -> 프로파지` 의 판정이 내려가는 것을
# 확인했다 (check_bh_family.R). 그 칸은 주 집합에서 보정 p 가 0.048 로 경계에 있다.
# 다른 집합에서 어떻게 되는지는 추측하지 말고 계산해서 보인다.
se <- merge(se, CELLS, by = c("outcome", "exposure"), sort = FALSE)
se[, within_padj := p.adjust(within_p, "BH"), by = .(set, family)]

# 주 집합의 보정 p 가 123_mundlak.R 의 값과 같아야 한다. 다르면 묶음이 어긋난 것이다
eff_f <- file.path(FUN, "mundlak_effects_bakta.csv")
if (file.exists(eff_f)) {
  ef <- fread(eff_f)[, .(outcome, exposure, ref = within_padj)]
  cmp <- merge(se[set == names(SETS)[1], .(outcome, exposure, within_padj)], ef,
               by = c("outcome", "exposure"))
  dmax <- cmp[, max(abs(within_padj - ref))]
  say("주 집합 보정 p 가 123_mundlak.R 과 일치하는가: 최대 차 %.3g", dmax)
  if (dmax > 1e-9) stop("보정 묶음이 123_mundlak.R 과 어긋난다")
} else {
  say("*** mundlak_effects_bakta.csv 가 없어 보정 p 대조를 건너뛴다 ***")
}

hr("집합별 cond1 통과 칸 (보정 p < 0.05)")
print(se[, .(cells = .N, raw_sig = sum(within_p < 0.05),
             adj_sig = sum(within_padj < 0.05)), keyby = set])
say("")
say("주 결과 두 칸이 집합마다 cond1 을 통과하는가")
print(se[(outcome == "external_ICE" & exposure == "adf") |
         (outcome == "external_prophage" & exposure == "defence"),
         .(outcome, exposure, set, within = round(within, 5),
           p = signif(within_p, 2), padj = signif(within_padj, 2),
           cond1 = within_padj < 0.05)][order(outcome, set)])

base <- se[set == names(SETS)[1], .(outcome, exposure, base = within)]
se <- merge(se, base, by = c("outcome", "exposure"), sort = FALSE)
se[, `:=`(sign_kept = sign(within) == sign(base), ratio = within / base)]
wide <- dcast(se, outcome + exposure ~ set,
              value.var = "within", fun.aggregate = function(v) round(v, 4))
setcolorder(wide, c("outcome", "exposure", names(SETS)))
print(wide)
say("")
say("cells whose sign changes against the primary set (8-4 disqualifies these):")
flip <- se[sign_kept == FALSE, .(set, outcome, exposure, base = round(base, 4),
                                 within = round(within, 4), p = signif(within_p, 2))]
if (nrow(flip)) print(flip) else say("  none")
say("")
say("the two within-species relations, in every set:")
print(se[(outcome == "external_ICE" & exposure == "adf") |
         (outcome == "external_prophage" & exposure == "defence"),
         .(set, outcome, exposure, within = round(within, 4),
           se = round(within_se, 4), p = signif(within_p, 2))])
fwrite(se, file.path(FUN, "mundlak_sensitivity_bakta.csv"))

## ------------------------------------------ interaction, same four sets ----
hr("interaction test (within component) in the same sets")
ia_fit <- function(dat) {
  long <- melt(dat[, c("genome_id", "sp", "defence", "mb", "completeness", "logn50",
                       MEAS), with = FALSE],
               id.vars = c("genome_id", "sp", "defence", "mb", "completeness", "logn50"),
               variable.name = "measure", value.name = "density")
  long[, class := factor(fifelse(grepl("^internal", measure), "internal", "external"),
                         levels = c("internal", "external"))]
  long[, y := scale(density)[, 1], by = measure]
  long[, dm := mean(defence), by = sp]
  long[, dw := defence - dm]
  fi <- q(lmer(y ~ dw * class + dm * class + mb + completeness + logn50 +
                 (1 | sp) + (1 | genome_id), data = long))
  co <- summary(fi)$coefficients
  iw <- grep("^dw:class|^class.*:dw$", rownames(co), value = TRUE)[1]
  ib <- grep("^dm:class|^class.*:dm$", rownames(co), value = TRUE)[1]
  data.table(within_internal = co["dw", 1], within_external = co["dw", 1] + co[iw, 1],
             p_within = co[iw, 5], p_between = co[ib, 5])
}
ia <- rbindlist(lapply(names(SETS), function(nm) cbind(set = nm, ia_fit(SETS[[nm]]))))
print(ia[, .(set, within_internal = round(within_internal, 4),
             within_external = round(within_external, 4),
             p_within = signif(p_within, 2), p_between = signif(p_between, 2))])
fwrite(ia, file.path(FUN, "mundlak_interaction_sensitivity_bakta.csv"))

hr("saving")
say("written: mundlak_cargo_bakta.csv, mundlak_sensitivity_bakta.csv,")
say("         mundlak_interaction_sensitivity_bakta.csv")
