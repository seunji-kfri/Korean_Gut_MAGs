#!/usr/bin/env Rscript
# check_het_room.R
#
# IS 가 anti-defense -> ICE 의 이질성을 설명하는 것이 생물학인가, 기울기를 잴
# 여지인가.
#
# 종 안에서 ICE 가 거의 변하지 않는 종은 기울기가 0 근처로 나올 수밖에 없다.
# IS 가 많은 종은 ICE 의 종 안 분산도 크므로(Spearman +0.37), IS 의 설명력이
# 그 경로로 들어왔을 수 있다. 기울기와 ICE_sd 의 상관이 +0.40 이라 가능성이 있다.
#
# 검정은 간단하다. ICE_sd 를 함께 넣고 IS 가 살아남는지 본다. 살아남으면 IS 는
# 측정 여지와 별개로 설명하는 것이고, 사라지면 설명된 것은 여지였다.
#
# anti-defense 쪽 분산도 같이 본다. 기울기는 두 변수의 공변이므로 한쪽만 보면
# 반쪽이다.
#
# 아무것도 쓰지 않는다.
#
# usage: Rscript check_het_room.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

meta_dl <- function(b, se) {
  w <- 1 / se^2; fixed <- sum(w * b) / sum(w)
  Q <- sum(w * (b - fixed)^2); k <- length(b)
  C <- sum(w) - sum(w^2) / sum(w)
  list(tau2 = max(0, (Q - (k - 1)) / C),
       I2 = max(0, 100 * (Q - (k - 1)) / Q))
}
mreg_dl <- function(y, se, X) {
  k <- length(y); X <- cbind(1, X); pp <- ncol(X)
  w0 <- 1 / se^2; W0 <- diag(w0, k, k)
  P  <- solve(t(X) %*% W0 %*% X)
  e  <- as.vector(y - X %*% (P %*% t(X) %*% W0 %*% y))
  Qr <- sum(w0 * e^2)
  Cc <- sum(w0) - sum(diag(P %*% (t(X) %*% diag(w0^2, k, k) %*% X)))
  tau2 <- max(0, (Qr - (k - pp)) / Cc)
  w <- 1 / (se^2 + tau2); W <- diag(w, k, k)
  P2 <- solve(t(X) %*% W %*% X)
  b  <- as.vector(P2 %*% t(X) %*% W %*% y); sb <- sqrt(diag(P2))
  data.table(term = colnames(X), beta = b, se = sb,
             p = 2 * pnorm(-abs(b / sb)), tau2 = tau2)
}

s <- fread(file.path(FUN, "fig5_species_bakta.csv"))
d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
s[, species_cluster := as.character(species_cluster)]
d[, species_cluster := as.character(species_cluster)]

sp <- d[, .(IS = as.double(median(internal_IS)),
            ICE_sd = as.double(sd(external_ICE)),
            adf_sd = as.double(sd(adf)),
            ICE_cv = as.double(sd(external_ICE) / mean(external_ICE)),
            ICE_mean = as.double(mean(external_ICE))),
        by = species_cluster]

z <- merge(s[cell == "adf_ICE"], sp, by = "species_cluster")
y  <- z$beta_std
# 2026-11-22. CI 에서 역산하지 않고 125_fig5_inputs.R 이 쓴 se_std 를 쓴다.
# CI 가 1.96 이라는 가정이 2026-11-21 의 t 임계값 변경으로 깨졌다
stopifnot("se_std" %in% names(z))
se <- z$se_std
base <- meta_dl(y, se)
say("종 %d, 설명 변수 없음 tau2 %.4f, I2 %.0f%%", nrow(z), base$tau2, base$I2)

zs <- function(v) {
  v <- as.double(v)
  v[!is.finite(v)] <- NA_real_
  (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
}
run <- function(vars, lab) {
  X <- do.call(cbind, lapply(vars, function(v) zs(z[[v]])))
  colnames(X) <- vars
  ok <- complete.cases(X)
  r <- mreg_dl(y[ok], se[ok], X[ok, , drop = FALSE])
  r[, drop := round(100 * (base$tau2 - tau2) / base$tau2, 1)]
  say("-- %s (종 %d) --", lab, sum(ok))
  print(r[, .(term, beta = round(beta, 3), p = signif(p, 2),
              tau2_drop_pct = drop)])
  say("")
}

hr("1. 측정 여지를 넣고도 IS 가 남는가")
run("IS",                     "IS 혼자")
run("ICE_sd",                 "ICE_sd 혼자")
run(c("IS", "ICE_sd"),        "IS + ICE_sd")
run(c("IS", "ICE_sd", "adf_sd"), "IS + ICE_sd + adf_sd")

hr("2. 변동계수로 바꾸면")
say("ICE_sd 는 평균이 큰 종에서 자동으로 커진다. 평균으로 나눈 변동계수로도 본다.")
say("")
run("ICE_cv",                 "ICE_cv 혼자")
run(c("IS", "ICE_cv"),        "IS + ICE_cv")

hr("3. 상관")
V <- c("IS", "ICE_sd", "ICE_cv", "adf_sd", "ICE_mean")
print(round(cor(as.matrix(z[, ..V]), method = "spearman",
                use = "complete.obs"), 2))
say("")
say("기울기와의 Spearman")
for (v in V) say("  %-9s %+.2f", v,
                 cor(y, z[[v]], method = "spearman", use = "complete.obs"))

hr("4. 판정")
say("IS 가 ICE_sd 와 함께 넣어도 유의하면, 설명된 것은 측정 여지가 아니다.")
say("IS 가 사라지면 S8 은 그림이 아니라 한계로 적을 것이 된다.")
