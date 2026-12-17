#!/usr/bin/env Rscript
# check_het_collinear.R
#
# tableS_heterogeneity.R 이 anti-defense -> ICE 의 이질성을 설명하는 변수 셋을
# 찾았다. IS, IS_sd, ICE. 셋이 서로 다른 것을 말하는지 같은 것을 말하는지 본다.
#
# 셋 다 "이동성 요소가 많은 종" 의 지표일 수 있다. 그렇다면 설명 변수는 하나이고,
# 표와 본문에 셋을 나란히 적으면 독립된 세 발견처럼 읽힌다.
#
# ICE 는 이 관계의 결과 변수의 종별 수준이므로 척도 문제의 위험이 있다. IS 는 이
# 관계에 들어가지 않는 변수이므로 그 위험이 없다. IS 를 넣고도 ICE 가 남는지가
# 판단의 기준이다.
#
# 아무것도 쓰지 않는다. 출력만 본다.
#
# usage: Rscript check_het_collinear.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

meta_dl <- function(b, se) {
  w <- 1 / se^2; fixed <- sum(w * b) / sum(w)
  Q <- sum(w * (b - fixed)^2); k <- length(b)
  C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - (k - 1)) / C)
  list(tau2 = tau2, I2 = max(0, 100 * (Q - (k - 1)) / Q), k = k)
}

# 설명 변수를 여러 개 받는다. X 는 표준화된 열의 행렬.
mreg_dl <- function(y, se, X) {
  k <- length(y); X <- cbind(1, X); pp <- ncol(X)
  w0 <- 1 / se^2; W0 <- diag(w0, k, k)
  P  <- solve(t(X) %*% W0 %*% X)
  e  <- as.vector(y - X %*% (P %*% t(X) %*% W0 %*% y))
  Qr <- sum(w0 * e^2); df <- k - pp
  Cc <- sum(w0) - sum(diag(P %*% (t(X) %*% diag(w0^2, k, k) %*% X)))
  tau2 <- max(0, (Qr - df) / Cc)
  w <- 1 / (se^2 + tau2); W <- diag(w, k, k)
  P2 <- solve(t(X) %*% W %*% X)
  b  <- as.vector(P2 %*% t(X) %*% W %*% y); sb <- sqrt(diag(P2))
  data.table(term = colnames(X), beta = b, se = sb,
             p = 2 * pnorm(-abs(b / sb)), tau2 = tau2, k = k)
}

s <- fread(file.path(FUN, "fig5_species_bakta.csv"))
d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
t <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[
     , .(genome_id, phylum, order, species_name = species)]
d <- merge(d, t, by = "genome_id")
s[, species_cluster := as.character(species_cluster)]
d[, species_cluster := as.character(species_cluster)]

sp <- d[, .(n_strains = .N,
            phylum = names(sort(table(phylum), decreasing = TRUE))[1],
            mb = as.double(median(mb)), N50 = as.double(median(N50)),
            defence = as.double(median(defence)),
            IS = as.double(median(internal_IS)),
            def_sd = as.double(sd(defence)), IS_sd = as.double(sd(internal_IS)),
            prophage = as.double(median(external_prophage)),
            ICE = as.double(median(external_ICE))),
        by = species_cluster]

z <- merge(s[cell == "adf_ICE"], sp, by = "species_cluster")
y  <- z$beta_std
# 2026-11-22. CI 에서 역산하지 않고 125_fig5_inputs.R 이 쓴 se_std 를 쓴다.
# CI 가 1.96 이라는 가정이 2026-11-21 의 t 임계값 변경으로 깨졌다
stopifnot("se_std" %in% names(z))
se <- z$se_std
say("종 %d", nrow(z))

## ------------------------------------------------------- 1. 상관 ----
hr("1. 설명 변수끼리의 Spearman 상관")
V <- c("IS", "IS_sd", "ICE", "prophage", "mb", "N50", "defence")
M <- as.matrix(z[, ..V])
cm <- round(cor(M, method = "spearman", use = "complete.obs"), 2)
print(cm)
say("")
say("IS 와 IS_sd 의 상관이 높으면 평균과 분산이 같이 움직이는 것이고,")
say("설명 변수는 둘이 아니라 하나다.")

## --------------------------------------------- 2. 하나씩과 함께 ----
hr("2. IS 를 넣은 뒤에도 남는가")
zs <- function(v) (v - mean(v)) / sd(v)
base <- meta_dl(y, se)
say("설명 변수 없음: tau2 %.4f, I2 %.0f%%", base$tau2, base$I2)
say("")

one <- function(vars) {
  X <- do.call(cbind, lapply(vars, function(v) zs(z[[v]])))
  colnames(X) <- vars
  r <- mreg_dl(y, se, X)
  r[, drop := round(100 * (base$tau2 - tau2) / base$tau2, 1)]
  r
}

for (vv in list("IS", "IS_sd", "ICE", c("IS", "ICE"), c("IS", "IS_sd"),
                c("IS", "ICE", "IS_sd"))) {
  say("-- %s --", paste(vv, collapse = " + "))
  r <- one(vv)
  print(r[, .(term, beta = round(beta, 3), p = signif(p, 2),
              tau2 = round(tau2, 4), tau2_drop_pct = drop)])
  say("")
}

## ------------------------------------------- 3. 척도 문제인가 ----
hr("3. 척도 문제인지")
say("ICE 는 이 관계의 결과 변수다. 종별 ICE 수준이 높으면 기울기가 커 보이는")
say("일이 생길 수 있다. IS 는 이 관계에 들어가지 않으므로 그 위험이 없다.")
say("")
say("IS 와 ICE 의 Spearman: %+.2f", cor(z$IS, z$ICE, method = "spearman"))
say("IS 와 종 안 ICE 분산의 관계도 본다")
isd <- d[, .(ICE_sd = as.double(sd(external_ICE))), by = species_cluster]
z2 <- merge(z, isd, by = "species_cluster")
say("IS 와 ICE_sd 의 Spearman: %+.2f",
    cor(z2$IS, z2$ICE_sd, method = "spearman", use = "complete.obs"))
say("기울기와 ICE_sd 의 Spearman: %+.2f",
    cor(z2$beta_std, z2$ICE_sd, method = "spearman", use = "complete.obs"))
say("")
say("기울기가 ICE_sd 와 강하게 붙으면, 설명된 것은 생물학이 아니라")
say("종 안에서 ICE 가 얼마나 변하는가, 즉 기울기를 잴 여지다.")

## ------------------------------------------------- 4. 그림이 되는가 ----
hr("4. 그림이 되는가")
say("기울기 대 IS 의 산점도 50 점, 가중 적합선 하나.")
say("기울기 범위 %+.2f ~ %+.2f, IS 범위 %.1f ~ %.1f",
    min(y), max(y), min(z$IS), max(z$IS))
say("IS 사분위: %s", paste(round(quantile(z$IS), 1), collapse = ", "))
say("한쪽에 몰려 있으면 로그 축이 필요하다.")
