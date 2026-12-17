#!/usr/bin/env Rscript
# 125_fig5_inputs.R
#
# Species-level estimates for Fig 5.
#
# a-c  per-species lm (genome size, completeness, log10 N50; species with >= 10
#      strains), as in weekend_analyses.R and 123_mundlak.R, for the three
#      relations that the section 11 rule separates:
#        anti-defense -> ICE       within-species relation
#        defense -> prophage       within-species relation
#        defense -> IS             detected, not consistent at species level
#      Coefficients are put on the Fig 4a scale by the ratio SD(x) / SD(y) over
#      the analysis set. This is linear, so each species' sign and p are kept and
#      the pooled estimate is the raw pooled estimate on the same scale.
# e    the ICE-internal removal from tautology_check.R, read from its species
#      files. There each species is standardized by its own SD, so this panel has
#      a different scale from a-c.
#
# checks: the raw pooled estimates must reproduce 123_mundlak.R / weekend_analyses.R
# and tautology_check.R. The conjugation cells changed on 2026-12-06 when
# Actinomycetota was excluded from the species-level fits; the other cells did not.
#   adf_ICE        +0.199 40/49   (was +0.206 41/50, the full main set)
#   def_prophage   -0.019 20/61   unchanged
#   def_IS         +0.065 31/61   unchanged
#   taut_all       +0.388 40/49   (was +0.395, 50 species)
#   taut_free      +0.143 30/49   unchanged in value, 49 species
# The pooled lmer estimates in 123_mundlak.R and in section 4 of
# tautology_check.R keep all 1,909 strains, so they do not match these.
#
# output (function_204/)
#   fig5_species_bakta.csv   one row per species and relation, with species name
#   fig5_meta_bakta.csv      pooled estimates for a-c and e
#
# usage: Rscript 125_fig5_inputs.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ---------------------------------------------------------------- data ----
hr("data")
d   <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
# 2026-12-06. 분류를 두 갈래로 읽는다. tax 는 저장 직전 merge 가 쓰는 것이고 전에
# 쓰던 두 열 그대로다. phy 는 門 제외 필터만 쓰고 저장에는 닿지 않는다.
# 한 객체에 phylum 을 더했다가 fig5_species_bakta.csv 에 열이 하나 늘어, 이 파일을
# 읽는 tableS_species_slopes.R 이 phylum.x / phylum.y 충돌로 멈췄다. 이 파일을 읽는
# 스크립트가 여섯 개이므로 출력 스키마는 건드리지 않는다.
tax <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[
  is_species_representative == TRUE, .(species_cluster, species_name = species)]
phy <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[
  is_species_representative == TRUE, .(species_cluster, phylum)]
d[, `:=`(logn50 = log10(N50), sp = factor(species_cluster))]
say("strains %d, species %d", nrow(d), uniqueN(d$sp))
COV <- "mb + completeness + logn50"

meta_dl <- function(b, se) {
  w <- 1 / se^2; fixed <- sum(w * b) / sum(w)
  Q <- sum(w * (b - fixed)^2); k <- length(b)
  C <- sum(w) - sum(w^2) / sum(w); tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (se^2 + tau2); est <- sum(wr * b) / sum(wr); sem <- sqrt(1 / sum(wr))
  list(est = est, lo = est - 1.96 * sem, hi = est + 1.96 * sem,
       p = 2 * pnorm(-abs(est / sem)), I2 = max(0, 100 * (Q - (k - 1)) / Q), k = k)
}
# 2026-12-06. 접합이 결과변수인 칸에서 Actinomycetota 를 뺀다. 그 문에서 T4SS 가
# 하나도 검출되지 않으므로(2026-12-02 확인) 접합 보유량이 해석되지 않는다.
# Methods 가 이미 그렇게 적고 있다. "excluded wherever it is interpreted rather
# than marked". 종마다 기울기를 적합하는 이 칸이 바로 해석하는 자리다.
#
# **새 문턱이 아니라 이미 있는 규칙이다.** 보유 균주 최소 수 같은 조건을 지금
# 만들면 결과를 보고 만드는 사후 규칙이 된다. 걸리는 종은 Collinsella
# sp959596505 하나이고, 14 균주 중 2 균주가 각각 MOB 하나를 가진 것이 그 종의
# 접합 보유량 전부다. MOB 은 relaxase 만 있고 분비 기구가 없다.
#
# **접합 칸에만 건다.** 프로파지와 IS 는 geNomad 와 Bakta 산물이라 그 문에서도
# 멀쩡하고, 거기까지 빼면 멀쩡한 종을 잃는다.
#
# 빼는 자리가 적합 **전**이어야 한다. BH 보정이 적합된 종 집합 위에서 돌므로,
# 뒤에서 행을 지우면 보정이 지워진 종까지 센 채로 남는다.
DROP_PHYLUM_FOR_ICE <- "Actinomycetota"

per_species <- function(outcome, exposure, min_n = 10, drop_phylum = NULL) {
  keep <- d[, .N, by = sp][N >= min_n, sp]
  if (!is.null(drop_phylum)) {
    out <- phy[phylum %in% drop_phylum, species_cluster]
    n0 <- length(keep)
    keep <- keep[!as.character(keep) %in% out]
    say("  %s 제외: %d 종에서 %d 종으로", paste(drop_phylum, collapse = ", "),
        n0, length(keep))
  }
  rbindlist(lapply(keep, function(s) {
    x <- d[sp == s]
    if (uniqueN(x[[exposure]]) < 3) return(NULL)
    f <- tryCatch(lm(as.formula(sprintf("%s ~ %s + %s", outcome, exposure, COV)),
                     data = x), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    co <- summary(f)$coefficients
    if (!exposure %in% rownames(co)) return(NULL)
    # df 를 적합 결과에서 직접 꺼낸다. "n - 5" 로 적어두면 공변량이 바뀔 때
    # 조용히 어긋난다. p 가 이 자유도의 t 검정에서 나오므로 구간도 같은 것을 써야
    # 한다 (아래 lo_std/hi_std)
    data.table(species_cluster = as.character(s), n = nrow(x), df = f$df.residual,
               beta = co[exposure, 1], se = co[exposure, 2], p = co[exposure, 4])
  }))
}

## ------------------------------------------------------ a-c. relations ----
hr("a-c. three relations, species by species")
CELLS <- data.table(
  cell      = c("adf_ICE", "def_prophage", "def_IS"),
  outcome  = c("external_ICE", "external_prophage", "internal_IS"),
  exposure = c("adf", "defence", "defence"),
  label    = c("Anti-defense \u2192 ICE", "Defense \u2192 prophage", "Defense \u2192 IS"),
  verdict  = c("within-species relation", "within-species relation",
               "detected, not consistent at species level"))

sp_all <- list(); me_all <- list()
for (i in seq_len(nrow(CELLS))) {
  cl <- CELLS[i]
  v <- per_species(cl$outcome, cl$exposure,
                   drop_phylum = if (cl$cell == "adf_ICE") DROP_PHYLUM_FOR_ICE)
  v <- v[is.finite(beta) & is.finite(se) & se > 0]
  ratio <- sd(d[[cl$exposure]]) / sd(d[[cl$outcome]])
  m <- meta_dl(v$beta, v$se)
  # 2026-11-21. 구간을 1.96 에서 t 임계값으로 바꿨다. 색은 t 검정 p 로 칠하는데
  # 막대는 정규분포로 그리고 있어 둘이 어긋났다. 자유도가 작을수록 벌어진다
  # (strain 10 개면 자유도 5, t 임계값 2.571 대 1.96). 그 사이 구간의 species 는
  # 막대가 눈으로 0 을 안 넘는데 점은 회색으로 칠해졌다. 심사자가 그림에서
  # 집어낼 수 있는 불일치다.
  # 바뀌는 것은 막대 길이와 Table S7 의 CI 열뿐이다. beta, p, q 는 그대로고,
  # 메타분석도 beta 와 se 만 쓰므로 영향이 없다
  # se_std 를 직접 쓴다. 아래쪽 스크립트 여섯 군데가 (hi_std - lo_std)/(2*1.96) 로
  # se 를 역산하고 있었는데, 그러면 여기서 쓰는 CI 규약을 저쪽이 알아야 한다.
  # t 로 바꾸는 순간 그 역산이 최대 31% 부풀린 값을 준다 (자유도 5). 역산을
  # 고치는 대신 역산할 일을 없앤다
  v[, tcrit := qt(0.975, df)]
  v[, `:=`(cell = cl$cell, beta_std = beta * ratio, se_std = se * ratio,
           lo_std = (beta - tcrit * se) * ratio, hi_std = (beta + tcrit * se) * ratio)]
  say("  %-13s df %d-%d, t critical %.3f-%.3f (normal would be 1.960)",
      cl$cell, min(v$df), max(v$df), min(v$tcrit), max(v$tcrit))
  sp_all[[i]] <- v
  me_all[[i]] <- data.table(cell = cl$cell, label = cl$label, verdict = cl$verdict,
    scale = "SD(x)/SD(y) over the analysis set",
    meta_raw = m$est, meta = m$est * ratio, lo = m$lo * ratio, hi = m$hi * ratio,
    p = m$p, I2 = m$I2, species = m$k, positive = v[beta > 0, .N],
    sig_pos = v[p < 0.05 & beta > 0, .N], sig_neg = v[p < 0.05 & beta < 0, .N])
}
me <- rbindlist(me_all)
print(me[, .(cell, meta_raw = round(meta_raw, 3), meta_std = round(meta, 3),
             CI = sprintf("%.3f to %.3f", lo, hi), positive, species,
             sig_pos, sig_neg, I2 = round(I2))])

# 2026-12-06. adf_ICE 의 기대값을 갱신했다. 옛 값은 est 0.206, pos 41, k 50 으로
# **Actinomycetota 를 포함한 판**이다. 그 문에서 T4SS 가 하나도 검출되지 않아
# 접합 보유량이 해석되지 않으므로 위에서 뺐고, 적격 61 종에서 57 종, 적합 50 종에서
# 49 종이 되었다. 빠진 하나는 Collinsella sp959596505 이고 14 균주 중 2 균주가
# 각각 MOB 하나를 가진 것이 그 종의 접합 전부였다.
# **def_prophage 와 def_IS 는 건드리지 않았으므로 기대값도 그대로다.** 그 둘이
# 움직이면 그것은 의도하지 않은 변화이고 이 가드가 잡아야 한다.
ref <- data.table(cell = c("adf_ICE", "def_prophage", "def_IS"),
                  est = c(0.199, -0.019, 0.065), pos = c(40, 20, 31), k = c(49, 61, 61))
chk <- merge(me, ref, by = "cell")
ok <- all(abs(chk$meta_raw - chk$est) < 0.001 & chk$positive == chk$pos & chk$species == chk$k)
say("check against 123_mundlak.R -> %s", if (ok) "reproduced" else "DOES NOT REPRODUCE")
if (!ok) stop("species-level estimates differ")

## -------------------------------------------------- e. ICE-internal removal ----
hr("e. ICE-internal removal, from tautology_check.R")
ta <- fread(file.path(FUN, "tautology_species_all.csv"))[, cell := "taut_all"]
tf <- fread(file.path(FUN, "tautology_species_free.csv"))[, cell := "taut_free"]
te <- rbindlist(lapply(list(ta, tf), function(v) {
  v <- v[is.finite(beta) & is.finite(se) & se > 0]
  m <- meta_dl(v$beta, v$se)
  data.table(cell = v$cell[1],
    label = if (v$cell[1] == "taut_all") "All anti-defense genes" else "ICE-external only",
    verdict = NA_character_, scale = "each species standardized by its own SD",
    meta_raw = m$est, meta = m$est, lo = m$lo, hi = m$hi, p = m$p, I2 = m$I2,
    species = m$k, positive = v[beta > 0, .N],
    sig_pos = v[p < 0.05 & beta > 0, .N], sig_neg = v[p < 0.05 & beta < 0, .N])
}))
print(te[, .(cell, meta = round(meta, 3), CI = sprintf("%.3f to %.3f", lo, hi),
             positive, species, sig_pos)])
# 2026-12-06. taut_all 이 0.395 에서 0.388 로 내려왔다. tautology_check.R 의 5절이
# 이제 Actinomycetota 를 빼고 적합하므로 species 집합이 50 에서 49 로 줄었다.
# taut_free 는 0.143 에서 움직이지 않았다. 집합에서 빠진 species 들이 ICE-external
# 쪽에는 기여가 없었다는 뜻이고, 그 門에 접합 요소가 없으니 그래야 맞다.
# 4절의 pooled lmer 는 주 집합을 유지하므로 여기 두 값과 집합이 다르다.
ok2 <- abs(te[cell == "taut_all", meta] - 0.388) < 0.001 &&
       abs(te[cell == "taut_free", meta] - 0.143) < 0.001
say("check against tautology_check.R -> %s", if (ok2) "reproduced" else "DOES NOT REPRODUCE")
if (!ok2) stop("tautology estimates differ")

# 2026-11-21. 여기는 1.96 을 그대로 둔다. a-c 와 달리 이 구간은 어디에도 그려지지
# 않는다. 130 의 패널 e 는 species 별로 점만 찍고 오차막대는 pooled 에만 붙이며,
# Table S7 의 species_slopes 시트는 세 relation 만 싣는다. 130 의 공용 x 범위도
# KEYS 세 칸에서만 계산한다. 쓰게 될 일이 생기면 tautology_check.R 에서 자유도를
# 받아 와 a-c 처럼 qt() 로 바꿔야 한다
ta[, `:=`(beta_std = beta, se_std = se, lo_std = beta - 1.96 * se, hi_std = beta + 1.96 * se)]
tf[, `:=`(beta_std = beta, se_std = se, lo_std = beta - 1.96 * se, hi_std = beta + 1.96 * se)]

## ---------------------------------------------------------------- save ----
hr("saving")
sp <- rbindlist(c(sp_all, list(ta, tf)), use.names = TRUE, fill = TRUE)
sp <- merge(sp, tax, by = "species_cluster", all.x = TRUE)
setcolorder(sp, c("cell", "species_cluster", "species_name", "n"))
fwrite(sp, file.path(FUN, "fig5_species_bakta.csv"))
fwrite(rbind(me, te), file.path(FUN, "fig5_meta_bakta.csv"))
say("written: fig5_species_bakta.csv (%d rows), fig5_meta_bakta.csv", nrow(sp))
