#!/usr/bin/env Rscript
# 123_mundlak.R
#
# Recomputes the relations under DECISION_RULES.md section 11 (2026-09-23).
#
# 1. Mundlak decomposition for every cell: the exposure is split into its species
#    mean and the deviation from it, so one model returns the within-species and
#    the between-species slope. Raw and standardized (outcome and exposure scaled
#    over the analysis set). Within slopes are BH-adjusted in the paper's families.
# 2. Species-level DerSimonian-Laird meta-analysis for every cell, with the same
#    functions as weekend_analyses.R. Every cell gets condition 2, not only the
#    one that prompted the change.
# 3. Verdict per cell, by the section 11 rule:
#      both conditions  -> within-species relation
#      one condition    -> detected, not consistent at species level
#      neither          -> not detected
# 4. The section 3 interaction test with defence split into within and between.
#    The original random-intercept result is printed beside it (section 10).
#
# checks: within slope of defence ~ IS must match fe_check.R (+0.1344); meta for
# defence ~ IS (+0.065, 31/61) and anti-defense ~ ICE (+0.199, 40/49) must match
# weekend_analyses.R.
#
# output (function_204/)
#   mundlak_effects_bakta.csv
#   mundlak_interaction_bakta.csv
#
# usage: Rscript 123_mundlak.R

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
d  <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
ic <- fread(file.path(FUN, "phase3_island_counts_bakta.csv"))[, .(genome_id, n_islands)]
d  <- merge(d, ic, by = "genome_id", all.x = TRUE)
if (anyNA(d$n_islands)) stop("island counts missing for some genomes")
# 2026-11-19. 요소 밖 anti-defense 밀도를 더한다. 4 절의 상호작용 검정이 쓴다.
# 124_mundlak_sensitivity.R 의 adff 와 같은 정의이고, 두 스크립트가 같은 값을
# 내야 한다
adl <- fread(file.path(FUN, "bakta_adf_location.csv"))
OUTSIDE <- c("outside, same contig", "contig has no element")
gfree <- adl[, .(adf_free_g = sum(where %in% OUTSIDE)), by = genome_id]
d <- merge(d, gfree, by = "genome_id", all.x = TRUE)
d[is.na(adf_free_g), adf_free_g := 0L]
d[, `:=`(logn50 = log10(N50), sp = factor(species_cluster), isl = n_islands / mb,
         adff = adf_free_g / mb)]
say("strains %d, species %d", nrow(d), uniqueN(d$sp))
COV  <- "mb + completeness + logn50"
MEAS <- c("internal_IS", "external_prophage", "external_ICE")

CELLS <- rbind(
  data.table(outcome = MEAS, exposure = "defence", family = "A"),
  data.table(outcome = MEAS, exposure = "adf",     family = "A"),
  data.table(outcome = c(MEAS, "adf"), exposure = "isl", family = "B"),
  data.table(outcome = "adf", exposure = "defence", family = "single"))

## ------------------------------------------------------- 1. Mundlak fits ----
hr("1. Mundlak within and between slopes")
fitM <- function(y, x) {
  dd <- copy(d)
  dd[, `:=`(xr = get(x), ys = as.numeric(scale(get(y))), xs = as.numeric(scale(get(x))))]
  dd[, `:=`(xm = mean(xr), xsm = mean(xs)), by = sp]
  dd[, `:=`(xw = xr - xm, xsw = xs - xsm)]
  f <- q(lmer(as.formula(sprintf("%s ~ xw + xm + %s + (1 | sp)", y, COV)), data = dd))
  g <- q(lmer(as.formula(sprintf("ys ~ xsw + xsm + %s + (1 | sp)", COV)), data = dd))
  cf <- summary(f)$coefficients; cg <- summary(g)$coefficients
  data.table(outcome = y, exposure = x,
    within = cf["xw", 1], within_se = cf["xw", 2], within_p = cf["xw", 5],
    between = cf["xm", 1], between_se = cf["xm", 2], between_p = cf["xm", 5],
    within_std = cg["xsw", 1], within_std_se = cg["xsw", 2],
    between_std = cg["xsm", 1], between_std_se = cg["xsm", 2])
}
mu <- rbindlist(lapply(seq_len(nrow(CELLS)), function(i)
  fitM(CELLS$outcome[i], CELLS$exposure[i])))
mu <- merge(CELLS, mu, by = c("outcome", "exposure"), sort = FALSE)
mu[, within_padj := p.adjust(within_p, "BH"), by = family]

c1 <- mu[outcome == "internal_IS" & exposure == "defence", within]
say("check: defence ~ IS within %+.4f (fe_check.R +0.1344) -> %s",
    c1, if (abs(c1 - 0.1344) < 5e-4) "matches" else "DOES NOT MATCH")
if (abs(c1 - 0.1344) >= 5e-4) stop("Mundlak fit differs from fe_check.R")

## ------------------------------------------------- 2. species meta-analysis ----
hr("2. species-level meta-analysis, every cell")
meta_dl <- function(b, se) {
  w <- 1 / se^2; fixed <- sum(w * b) / sum(w)
  Q <- sum(w * (b - fixed)^2); k <- length(b)
  C <- sum(w) - sum(w^2) / sum(w); tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (se^2 + tau2); est <- sum(wr * b) / sum(wr); sem <- sqrt(1 / sum(wr))
  list(est = est, lo = est - 1.96 * sem, hi = est + 1.96 * sem,
       p = 2 * pnorm(-abs(est / sem)), k = k)
}
# 2026-12-06. species 별 적합에서 Actinomycetota 를 뺀다. 그 門에서 제4형 분비
# 기구가 한 건도 검출되지 않아, 남는 신호는 relaxase 몇 건뿐이고 그것을 접합
# 보유량이라고 부를 수 없다. 125_fig5_inputs.R, tautology_check.R, meta_islands.R
# 과 같은 규칙이다.
#
# **1절의 Mundlak 적합에는 걸지 않는다.** 규칙은 한 줄이다. pooled 는 주 집합
# 1,909 strains, species 별은 제외. within 과 between 열은 그대로 두고 meta 열만
# 바뀐다. 같은 자료 같은 모형이므로 1절 출력은 한 자리도 움직이지 않아야 한다.
# 걸리는 곳은 결과변수가 접합 보유량인 칸 전부다. 노출이 defence 든 adf 든 isl 든
# 결과가 external_ICE 이면 같은 해석을 하는 자리다.
phy <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[
  is_species_representative == TRUE, .(species_cluster, phylum)]
DROP_PHYLUM_FOR_ICE <- "Actinomycetota"

per_species <- function(outcome, exposure, min_n = 10, drop_phylum = NULL) {
  keep <- d[, .N, by = sp][N >= min_n, sp]
  if (!is.null(drop_phylum)) {
    out <- phy[phylum %in% drop_phylum, species_cluster]
    n0 <- length(keep)
    keep <- keep[!as.character(keep) %in% out]
    say("  %s ~ %s: %s 제외, %d 종에서 %d 종으로", outcome, exposure,
        paste(drop_phylum, collapse = ", "), n0, length(keep))
  }
  rbindlist(lapply(keep, function(s) {
    x <- d[sp == s]
    if (uniqueN(x[[exposure]]) < 3) return(NULL)
    f <- tryCatch(lm(as.formula(sprintf("%s ~ %s + %s", outcome, exposure, COV)),
                     data = x), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    co <- summary(f)$coefficients
    if (!exposure %in% rownames(co)) return(NULL)
    data.table(beta = co[exposure, 1], se = co[exposure, 2], p = co[exposure, 4])
  }))
}
me <- rbindlist(lapply(seq_len(nrow(CELLS)), function(i) {
  v <- per_species(CELLS$outcome[i], CELLS$exposure[i],
                   drop_phylum = if (CELLS$outcome[i] == "external_ICE")
                                   DROP_PHYLUM_FOR_ICE)
  v <- v[is.finite(beta) & is.finite(se) & se > 0]
  m <- meta_dl(v$beta, v$se)
  data.table(outcome = CELLS$outcome[i], exposure = CELLS$exposure[i],
             meta = m$est, meta_lo = m$lo, meta_hi = m$hi, meta_p = m$p,
             meta_k = m$k, meta_pos = v[beta > 0, .N])
}))
mu <- merge(mu, me, by = c("outcome", "exposure"), sort = FALSE)

k1 <- mu[outcome == "internal_IS" & exposure == "defence"]
k2 <- mu[outcome == "external_ICE" & exposure == "adf"]
ok <- abs(k1$meta - 0.065) < 0.001 && k1$meta_pos == 31 && k1$meta_k == 61 &&
      # 2026-12-06. 0.206 / 41 / 50 에서 바뀌었다. 결과가 접합 보유량인 species 별
      # 칸에서 Actinomycetota 를 빼면서 50 종이 49 종이 되었다. defence ~ IS 쪽
      # 기대값은 접합 모형이 아니므로 그대로 둔다. 1절의 within/between 도 그대로다
      abs(k2$meta - 0.199) < 0.001 && k2$meta_pos == 40 && k2$meta_k == 49
say("check: defence ~ IS %+.3f %d/%d, anti-defense ~ ICE %+.3f %d/%d -> %s",
    k1$meta, k1$meta_pos, k1$meta_k, k2$meta, k2$meta_pos, k2$meta_k,
    if (ok) "reproduced" else "DOES NOT REPRODUCE")
if (!ok) stop("meta-analysis differs from weekend_analyses.R")

## -------------------------------------------------------------- 3. verdict ----
hr("3. verdict by the section 11 rule")
mu[, cond1 := within_padj < 0.05]
mu[, cond2 := (meta_lo > 0 | meta_hi < 0) & sign(meta) == sign(within)]
mu[, verdict := fifelse(cond1 & cond2, "within-species relation",
                fifelse(cond1 | cond2, "detected, not consistent at species level",
                        "not detected"))]
print(mu[, .(family, outcome, exposure,
             within = sprintf("%+.4f (p_adj %.2g)", within, within_padj),
             between = sprintf("%+.4f (p %.2g)", between, between_p),
             meta = sprintf("%+.3f [%.3f, %.3f] %d/%d", meta, meta_lo, meta_hi,
                            meta_pos, meta_k),
             cond1, cond2, verdict)])

say("")
say("standardized (SD per SD)")
print(mu[, .(outcome, exposure,
             within_std = sprintf("%+.3f (se %.3f)", within_std, within_std_se),
             between_std = sprintf("%+.3f (se %.3f)", between_std, between_std_se))])

## --------------------------------------------------- 4. interaction test ----
# 2026-11-19. 설명변수 하나(defence)에서 넷으로 늘렸다.
#
# 내부(IS)와 외부(프로파지, 접합)가 실제로 갈리는 쪽은 방어가 아니라 anti-defense
# 인데, 그 차이를 검정하지 않고 거의 차이가 없는 방어만 검정하고 있었다. Fig 5a 의
# 종 안 기울기로 보면 방어는 +0.040 대 +0.044 이고 anti-defense 는 -0.016 대
# +0.380 이다.
#
# adff(요소 밖 anti-defense)를 함께 넣는 이유는 Fig 5b 와 잇기 위해서다. b 가
# "화물을 빼도 남나" 를 묻고, 여기가 "그 남은 것이 외부 요소에 특이적인가" 를 묻는다.
#
# 모형과 검정 방식은 그대로다. 유전체 하나가 요소 세 종류로 세 줄이 되므로
# (1 | genome_id) 가 그 반복을 받는다.
hr("4. section 3 interaction test, internal against external")
IA_X <- c("defence", "adf", "adff", "isl")
for (x in IA_X) if (!x %in% names(d)) stop("상호작용 설명변수가 없다: ", x)

inter_one <- function(x) {
  long <- melt(d[, c("genome_id", "sp", x, "mb", "completeness", "logn50", MEAS),
                 with = FALSE],
               id.vars = c("genome_id", "sp", x, "mb", "completeness", "logn50"),
               variable.name = "measure", value.name = "density")
  long[, class := factor(fifelse(grepl("^internal", measure), "internal", "external"),
                         levels = c("internal", "external"))]
  long[, y := scale(density)[, 1], by = measure]
  long[, xr := get(x)]
  long[, xm := mean(xr), by = sp]
  long[, xw := xr - xm]
  fi <- q(lmer(as.formula(sprintf(
          "y ~ xw * class + xm * class + %s + (1 | sp) + (1 | genome_id)", COV)),
          data = long))
  co <- summary(fi)$coefficients; V <- as.matrix(vcov(fi))
  iw <- grep("^xw:class|^class.*:xw$", rownames(co), value = TRUE)[1]
  ib <- grep("^xm:class|^class.*:xm$", rownames(co), value = TRUE)[1]
  slope <- function(main, intr) {
    b_in <- co[main, 1]; se_in <- co[main, 2]
    b_ex <- b_in + co[intr, 1]
    se_ex <- sqrt(V[main, main] + V[intr, intr] + 2 * V[main, intr])
    data.table(class = c("internal", "external"), slope = c(b_in, b_ex),
               se = c(se_in, se_ex))
  }
  out <- rbind(cbind(component = "within",  slope("xw", iw), p_interaction = co[iw, 5]),
               cbind(component = "between", slope("xm", ib), p_interaction = co[ib, 5]))
  out[, exposure := x][]
}

ia <- rbindlist(lapply(IA_X, inter_one))
ia[, `:=`(lo = slope - 1.96 * se, hi = slope + 1.96 * se)]
# 2026-11-19. 여덟 검정(설명변수 넷 x 성분 둘)이므로 보정을 같이 낸다. 그림은
# 보정 전 p 를 별표로 쓰고 있었는데, 보정 후에도 판정이 같은지 확인할 수 있어야 한다
pi_tab <- unique(ia[, .(exposure, component, p_interaction)])
pi_tab[, p_interaction_adj := p.adjust(p_interaction, "BH")]
ia <- merge(ia, pi_tab, by = c("exposure", "component", "p_interaction"), sort = FALSE)
print(ia[, .(exposure, component, class, slope = round(slope, 4),
             lo = round(lo, 4), hi = round(hi, 4),
             p = signif(p_interaction, 2), p_adj = signif(p_interaction_adj, 2))])
say("")
say("보정 전후로 0.05 판정이 바뀌는 칸:")
chg <- pi_tab[(p_interaction < 0.05) != (p_interaction_adj < 0.05)]
if (nrow(chg)) print(chg) else say("  없음")

# 2026-12-06. mu 의 쓰기가 빠져 있었다. 아래 say() 는 두 파일을 썼다고 찍는데
# fwrite 는 ia 하나뿐이었다. 그래서 mundlak_effects_bakta.csv 는 옛 판 123 이 남긴
# 파일 그대로였고, 그 뒤로 이 스크립트를 몇 번 돌려도 갱신되지 않았다.
#
# 그 파일을 읽는 곳이 셋이다. 121_fig5_relations.R(Fig 5 전체),
# 124_mundlak_sensitivity.R(보정 p 대조), collect_final_numbers.R(§4c 와 §6).
# within 과 between 은 그동안 바뀌지 않아 값이 우연히 맞았고, 2026-12-06 에 메타
# 열이 바뀌면서 비로소 드러났다. 등록부가 같은 관계의 메타를 두 자리에서 다르게
# 싣고 있었던 원인이다.
#
# 이 파일을 다시 쓰면 121 을 다시 돌려야 Fig 5 가 현재 모형과 맞는다.
fwrite(mu, file.path(FUN, "mundlak_effects_bakta.csv"))
fwrite(ia, file.path(FUN, "mundlak_interaction_bakta.csv"))
say("written: mundlak_effects_bakta.csv (%d rows), mundlak_interaction_bakta.csv (%d rows)",
    nrow(mu), nrow(ia))
