#!/usr/bin/env Rscript
# check_het_loo.R
#
# IS 가 anti-defense -> ICE 의 이질성을 설명한다는 결과가 한 종에 걸려 있지 않은지.
#
# 종 50 개에 p = 2e-07 이 나왔고 기울기의 범위가 -4.64 에서 +1.71 이다. 한쪽 끝의
# 한 종이 결과를 끌고 있을 수 있다. R6 은 다른 결과에 이미 leave-one-out 을
# 적용했으므로 같은 기준을 여기에도 쓴다.
#
# 세 가지를 본다. 한 종씩 빼면서 계수와 p 가 어떻게 움직이는가, 가장 영향이 큰 종이
# 무엇인가, 그리고 극단값을 빼도 남는가.
#
# 아무것도 쓰지 않는다.
#
# usage: Rscript check_het_loo.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

mreg1 <- function(y, se, x) {
  k <- length(y); X <- cbind(1, x)
  w0 <- 1 / se^2; W0 <- diag(w0, k, k)
  P  <- solve(t(X) %*% W0 %*% X)
  e  <- as.vector(y - X %*% (P %*% t(X) %*% W0 %*% y))
  Qr <- sum(w0 * e^2)
  Cc <- sum(w0) - sum(diag(P %*% (t(X) %*% diag(w0^2, k, k) %*% X)))
  tau2 <- max(0, (Qr - (k - 2)) / Cc)
  w <- 1 / (se^2 + tau2); W <- diag(w, k, k)
  P2 <- solve(t(X) %*% W %*% X)
  b  <- as.vector(P2 %*% t(X) %*% W %*% y); sb <- sqrt(diag(P2))
  list(beta = b[2], se = sb[2], p = 2 * pnorm(-abs(b[2] / sb[2])), tau2 = tau2)
}

s <- fread(file.path(FUN, "fig5_species_bakta.csv"))
d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
s[, species_cluster := as.character(species_cluster)]
d[, species_cluster := as.character(species_cluster)]
sp <- d[, .(IS = as.double(median(internal_IS))), by = species_cluster]

z  <- merge(s[cell == "adf_ICE"], sp, by = "species_cluster")
y  <- z$beta_std
# 2026-11-22. CI 에서 역산하지 않고 125_fig5_inputs.R 이 쓴 se_std 를 쓴다.
# CI 가 1.96 이라는 가정이 2026-11-21 의 t 임계값 변경으로 깨졌다
stopifnot("se_std" %in% names(z))
se <- z$se_std
x  <- as.double(z$IS); x <- (x - mean(x)) / sd(x)
nm <- ifelse(z$species_name == "", z$species_cluster, z$species_name)

full <- mreg1(y, se, x)
hr("전체")
say("beta %+.3f, p %.2g, tau2 %.4f, 종 %d", full$beta, full$p, full$tau2, nrow(z))

## ----------------------------------------------------- leave one out ----
hr("한 종씩 빼기")
loo <- rbindlist(lapply(seq_along(y), function(i) {
  r <- mreg1(y[-i], se[-i], x[-i])
  data.table(species = substr(nm[i], 1, 34),
             beta_std = round(y[i], 2), IS = round(z$IS[i], 1),
             beta_loo = r$beta, p_loo = r$p)
}))
say("계수 범위 %+.3f ~ %+.3f (전체 %+.3f)",
    min(loo$beta_loo), max(loo$beta_loo), full$beta)
say("p 최대 %.2g", max(loo$p_loo))
say("p 가 0.05 를 넘는 경우: %d", loo[p_loo >= 0.05, .N])
say("")
say("-- 계수를 가장 많이 낮추는 종 5 --")
setorder(loo, beta_loo)
print(head(loo[, .(species, beta_std, IS, beta_loo = round(beta_loo, 3),
                   p_loo = signif(p_loo, 2))], 5))
say("")
say("-- 계수를 가장 많이 올리는 종 5 --")
setorder(loo, -beta_loo)
print(head(loo[, .(species, beta_std, IS, beta_loo = round(beta_loo, 3),
                   p_loo = signif(p_loo, 2))], 5))

## ------------------------------------------------------- 극단값 제거 ----
hr("극단값을 빼면")
ord <- order(y)
for (lab in c("가장 낮은 기울기 1 종", "가장 낮은 2 종", "기울기 양끝 각 1 종",
              "IS 가 가장 큰 1 종")) {
  drop <- switch(lab,
    "가장 낮은 기울기 1 종" = ord[1],
    "가장 낮은 2 종"        = ord[1:2],
    "기울기 양끝 각 1 종"   = c(ord[1], ord[length(ord)]),
    "IS 가 가장 큰 1 종"    = which.max(z$IS))
  r <- mreg1(y[-drop], se[-drop], x[-drop])
  say("%-22s 종 %d  beta %+.3f  p %.2g  tau2 %.4f",
      lab, nrow(z) - length(drop), r$beta, r$p, r$tau2)
}

hr("판정")
say("한 종을 빼도 p 가 0.05 를 넘지 않으면 결과는 한 종에 걸려 있지 않다.")
say("그러면 S8 은 그림으로 올린다. 축은 IS 가 오른쪽으로 치우쳐 있으므로")
say("제곱근이나 로그를 쓴다 (사분위 0.5, 7.3, 14.1, 19.3, 57.3).")
