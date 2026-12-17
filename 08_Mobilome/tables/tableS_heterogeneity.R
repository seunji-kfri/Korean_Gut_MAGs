#!/usr/bin/env Rscript
# tableS_heterogeneity.R
#
# R6 의 종별 이질성을 설명하는 변수가 있는가. 옛 Supp Fig S8 자리다.
#
# Fig 6 은 세 관계의 종별 기울기를 보이고 I² 72%, 48%, 40% 를 보고한다. 이질성을
# 보고한 이상 무엇이 설명하는지 물어야 하고, 그 시도를 기록으로 남겨야 한다.
#
# `heterogeneity_check.R` (2026-09-21) 이 이미 한 번 했다. 그 스크립트는 방어-IS
# 하나만 다루고, 설명 변수와 기울기의 Spearman 상관계수를 찍는다. **검정이 아니다.**
# p 값도 다중검정 보정도 없어서 "설명하지 못했다" 를 주장하는 근거로는 약하다.
#
# 여기서는 세 관계 모두에 **메타회귀**를 한다. 종별 기울기와 그 SE 가 둘 다 있으므로
# 가능하다. 설명 변수를 하나씩 넣어 계수와 p 를 구하고, **τ² 가 얼마나 줄었는지**를
# 함께 보고한다. 계수가 유의하지 않고 τ² 도 줄지 않으면 그것이 "설명하지 못했다" 의
# 수치적 근거다.
#
# 설명 변수의 정의는 `heterogeneity_check.R` 의 것을 그대로 쓴다. 다시 정의하면 같은
# 이름의 다른 변수가 된다.
#
# **자기 검증.** 설명 변수를 넣지 않은 모형이 Fig 6 의 I² 와 합산값을 재현해야 한다.
# 재현하지 못하면 DL 구현이 틀렸거나 입력이 다른 것이므로 멈춘다.
#
# usage: Rscript tableS_heterogeneity.R
#   environment: R44_env
#   output: analysis/rework/function_204/tableS_heterogeneity*.csv

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ------------------------------------ meta_islands.R 의 함수를 그대로 ----
meta_dl <- function(b, se) {
  w <- 1 / se^2
  fixed <- sum(w * b) / sum(w)
  Q <- sum(w * (b - fixed)^2)
  k <- length(b)
  C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (se^2 + tau2)
  est <- sum(wr * b) / sum(wr)
  sem <- sqrt(1 / sum(wr))
  I2 <- max(0, 100 * (Q - (k - 1)) / Q)
  list(est = est, se = sem, lo = est - 1.96 * sem, hi = est + 1.96 * sem,
       p = 2 * pnorm(-abs(est / sem)), I2 = I2, tau2 = tau2, k = k)
}

# 메타회귀. 잔차 Q 에서 모멘트법으로 τ² 를 다시 구하고 그 가중치로 적합한다.
# 절편만 있는 모형의 DL 과 같은 계열이며, 설명 변수가 하나 늘어 자유도가 k-2 가 된다.
mreg_dl <- function(y, se, x) {
  ok <- is.finite(y) & is.finite(se) & is.finite(x)
  y <- y[ok]; se <- se[ok]; x <- x[ok]
  k <- length(y)
  if (k < 10 || sd(x) == 0) return(NULL)
  X   <- cbind(1, x)
  w0  <- 1 / se^2
  W0  <- diag(w0, k, k)
  P   <- solve(t(X) %*% W0 %*% X)
  b0  <- P %*% t(X) %*% W0 %*% y
  e   <- as.vector(y - X %*% b0)
  Qr  <- sum(w0 * e^2)
  df  <- k - 2
  Cc  <- sum(w0) - sum(diag(P %*% (t(X) %*% diag(w0^2, k, k) %*% X)))
  tau2 <- max(0, (Qr - df) / Cc)
  w   <- 1 / (se^2 + tau2)
  W   <- diag(w, k, k)
  P2  <- solve(t(X) %*% W %*% X)
  b   <- P2 %*% t(X) %*% W %*% y
  sb  <- sqrt(diag(P2))
  list(beta = b[2], se = sb[2], p = 2 * pnorm(-abs(b[2] / sb[2])),
       tau2 = tau2, k = k)
}

## ------------------------------------------------------------- 입력 ----
s <- fread(file.path(FUN, "fig5_species_bakta.csv"))
d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
t <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[
     , .(genome_id, phylum, order, species_name = species)]
d <- merge(d, t, by = "genome_id")
s[, species_cluster := as.character(species_cluster)]
d[, species_cluster := as.character(species_cluster)]

CELLS <- c(adf_ICE = "anti-defense -> ICE",
           def_prophage = "defence -> prophage",
           def_IS = "defence -> IS")
stopifnot(all(names(CELLS) %in% unique(s$cell)))

## ------------------------------- 설명 변수, heterogeneity_check.R 과 동일 ----
sp <- d[, .(n_strains = .N,
            phylum = names(sort(table(phylum), decreasing = TRUE))[1],
            order  = names(sort(table(order),  decreasing = TRUE))[1],
            species_name = first(species_name),
            mb = as.double(median(mb)), N50 = as.double(median(N50)),
            defence = as.double(median(defence)),
            IS = as.double(median(internal_IS)),
            def_sd = as.double(sd(defence)), IS_sd = as.double(sd(internal_IS)),
            prophage = as.double(median(external_prophage)),
            ICE = as.double(median(external_ICE))),
        by = species_cluster]

MODS <- c("n", "mb", "N50", "defence", "IS", "def_sd", "IS_sd",
          "prophage", "ICE")

## ---------------------------------------------------------- 자기 검증 ----
# Fig 6 이 보고하는 값. R6 의 핵심 수치에서 가져왔다.
TARGET <- data.table(
  cell = c("adf_ICE", "def_prophage", "def_IS"),
  est  = c(0.431, -0.122, 0.019),
  I2   = c(72, 48, 40))

hr("자기 검증: 설명 변수 없는 모형이 Fig 6 을 재현하는가")
say("beta 와 beta_std 중 어느 열이 Fig 6 의 합산값을 주는지 본다")
say("")
chk <- rbindlist(lapply(names(CELLS), function(cl) {
  z <- s[cell == cl]
  r1 <- meta_dl(z$beta, z$se)
  # 2026-11-22. beta_std 의 SE 가 이제 se_std 로 저장된다. 전에는 CI 에서
  # 역산했는데, CI 가 1.96 으로 그려졌다는 가정이 2026-11-21 의 t 임계값 변경으로
  # 깨졌다 (자유도 5 이면 2.571, se 가 31% 부풀려진다)
  stopifnot("se_std" %in% names(z))
  r2 <- meta_dl(z$beta_std, z$se_std)
  data.table(cell = cl, k = r1$k,
             est_raw = r1$est, I2_raw = r1$I2,
             est_std = r2$est, I2_std = r2$I2)
}))
m <- merge(chk, TARGET, by = "cell")
m[, `:=`(d_raw = abs(est_raw - est), d_std = abs(est_std - est))]
print(m[, .(cell, k, est_raw = round(est_raw, 3), est_std = round(est_std, 3),
            target = est, I2_raw = round(I2_raw), I2_std = round(I2_std),
            I2_target = I2)])

USE <- if (max(m$d_std) < 0.02) "std" else if (max(m$d_raw) < 0.02) "raw" else NA
if (is.na(USE)) {
  say("")
  say("어느 열도 Fig 6 의 합산값을 재현하지 못한다.")
  say("DL 구현이 틀렸거나 Fig 6 이 다른 입력에서 나온 것이다. 멈춘다.")
  stop("자기 검증 실패")
}
say("")
say("Fig 6 을 재현하는 열: %s", USE)

get_bse <- function(z) {
  if (USE == "std") list(b = z$beta_std, se = z$se_std)
  else list(b = z$beta, se = z$se)
}

## ------------------------------------------------------------ 메타회귀 ----
hr("메타회귀: 설명 변수 하나씩")
res <- rbindlist(lapply(names(CELLS), function(cl) {
  z <- merge(s[cell == cl], sp, by = "species_cluster")
  bs <- get_bse(z)
  base <- meta_dl(bs$b, bs$se)
  rbindlist(lapply(MODS, function(mm) {
    x <- if (mm == "n") as.double(z$n) else as.double(z[[mm]])
    # 설명 변수를 표준화한다. 계수가 "설명 변수 1 SD 당" 이 되어 서로 비교된다
    x <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
    r <- mreg_dl(bs$b, bs$se, x)
    if (is.null(r)) return(NULL)
    data.table(cell = cl, relation = CELLS[[cl]], moderator = mm, k = r$k,
               beta_per_sd = r$beta, se = r$se, p = r$p,
               tau2_null = base$tau2, tau2_model = r$tau2,
               tau2_drop_pct = 100 * (base$tau2 - r$tau2) / base$tau2,
               I2_null = base$I2)
  }))
}))
res[, p_adj := p.adjust(p, "BH"), by = cell]
setorder(res, cell, p)

print(res[, .(relation, moderator, k, beta = round(beta_per_sd, 3),
              p = signif(p, 2), p_adj = signif(p_adj, 2),
              tau2_drop = round(tau2_drop_pct, 1))])

## -------------------------------------------------------------- 분류군 ----
# phylum 은 수준이 불균형해서 메타회귀의 설명 변수로 넣지 않는다. 부분군으로 센다.
hr("문별 부분군")
sub <- rbindlist(lapply(names(CELLS), function(cl) {
  z <- merge(s[cell == cl], sp, by = "species_cluster")
  bs <- get_bse(z); z[, `:=`(b = bs$b, sse = bs$se)]
  z[, .(cell = cl, relation = CELLS[[cl]], species = .N,
        positive = sum(b > 0),
        pct_positive = round(100 * mean(b > 0)),
        median_beta = round(median(b), 3)), by = phylum]
}))
setorder(sub, cell, -species)
print(sub)

## ------------------------------------------------------------- 출력 ----
f1 <- file.path(FUN, "tableS_heterogeneity_metareg.csv")
f2 <- file.path(FUN, "tableS_heterogeneity_phylum.csv")
fwrite(res, f1); fwrite(sub, f2)
say("")
say("쓴 파일")
say("  %s  %d 행", basename(f1), nrow(res))
say("  %s  %d 행", basename(f2), nrow(sub))

## ------------------------------------------------------- 결론 한 문장 ----
hr("본문에 쓸 문장의 근거")
n_sig <- res[p_adj < 0.05, .N]
say("보정 후 유의한 설명 변수: %d / %d", n_sig, nrow(res))
if (n_sig) print(res[p_adj < 0.05, .(relation, moderator, beta = round(beta_per_sd, 3),
                                     p_adj = signif(p_adj, 2),
                                     tau2_drop = round(tau2_drop_pct, 1))])
say("")
say("τ² 가 10%% 넘게 준 칸: %d", res[tau2_drop_pct > 10, .N])
if (res[tau2_drop_pct > 10, .N])
  print(res[tau2_drop_pct > 10, .(relation, moderator,
                                  tau2_drop = round(tau2_drop_pct, 1),
                                  p_adj = signif(p_adj, 2))])
say("")
say("계수가 유의하지 않고 τ² 도 줄지 않으면 '설명 변수를 찾지 못했다' 가 성립한다.")
say("둘 중 하나라도 움직이면 그 변수는 본문에 적어야 한다.")
say("")
say("defence 와 IS 를 설명 변수로 쓴 칸은 주의. 그 관계의 노출 또는 결과의 종별")
say("수준이므로, 기울기와 수준의 관계는 생물학이 아니라 척도의 문제일 수 있다.")
