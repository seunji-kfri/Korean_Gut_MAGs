#!/usr/bin/env Rscript
# meta_regression.R
#
# Regresses the per-species slopes on the number of strains in the species.
#
# The question. Species with fewer strains show larger slopes. Is that
#   (A) sampling noise, because an estimate from few strains is unstable, or
#   (B) a real difference, because the association is weaker in the species
#       that contribute many strains?
#
# An inverse-variance weighted meta-regression absorbs the variance due to small
# samples into the weights. If the underlying slope were the same everywhere, the
# estimates from small species would scatter more but would not be biased, so no
# trend on strain count should remain. A trend that survives is evidence for (B).
#
# All fitted species are used, not only the ones that survive correction.
# Restricting to the species that pass BH would condition on significance, and
# regression to the mean alone would then produce an apparent moderation. The
# observation this analysis addresses came from looking at that subset, so the
# point is whether the pattern holds in the unselected whole.
#
# A limit of the design, stated up front. The standard error is roughly
# sigma / (s_x * sqrt(n)), so it is mechanically tied to log2(strain count).
# A model carrying both is badly collinear and unstable at 49 to 61 species.
# The question "does strain count add anything once the standard error is in the
# model" is therefore a weak test: a null result there is not evidence for (A),
# it means the two cannot be separated. The collinearity is printed alongside.
#
# metafor is not used. The environment is pinned so that the Methods version
# paragraph stays accurate, and installing a package through conda could move its
# dependencies. The moment-based meta-regression is implemented here instead, and
# metafor is used only as a cross-check if it happens to be installed.
#
# Estimator of the residual heterogeneity. The primary fit uses the method of
# moments. Thompson and Sharp (1999, Stat Med 18:2693) recommend restricted
# maximum likelihood for meta-regression, so the moment estimator was not chosen
# because it is the better one: it is chosen so that the intercept-only model
# reproduces the DerSimonian-Laird pooled estimates reported elsewhere in the
# paper. The REML section at the end confirms that the conclusion is unchanged
# under REML, and the Methods says so.
#
# input:  analysis/rework/function_204/fig5_species_bakta.csv
# output: analysis/rework/function_204/meta_regression.csv
# usage:  Rscript meta_regression.R
#   environment: R44_env

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

f <- file.path(FUN, "fig5_species_bakta.csv")
if (!file.exists(f)) stop("없다: ", f, "\n125_fig5_inputs.R 을 먼저 돌릴 것")
d <- fread(f)
need <- c("cell", "species_name", "n", "beta_std", "se_std")
miss <- setdiff(need, names(d))
if (length(miss)) stop("열이 없다: ", paste(miss, collapse = ", "),
                       "\n있는 열: ", paste(names(d), collapse = ", "))
d <- d[is.finite(beta_std) & is.finite(se_std) & se_std > 0 & is.finite(n)]
hr("0. 입력")
print(d[, .(species = .N, n_min = min(n), n_max = max(n)), keyby = cell])

## ------------------------------------------------------------ 적률법 ----
# 혼합효과 메타회귀. y_i = X_i b + u_i + e_i, var(e_i)=v_i, var(u_i)=tau2.
#
#   1. w_i = 1/v_i 로 가중최소제곱을 적합하고 잔차 Q_e 를 구한다
#   2. tau2 = max(0, (Q_e - (k - p)) / tr(P)),
#      tr(P) = sum(w) - tr((X'WX)^-1 X'W^2X)
#   3. w*_i = 1/(v_i + tau2) 로 다시 적합한다. vcov = (X'W*X)^-1
#
# 조절변수가 절편뿐이면 이것이 DerSimonian-Laird 와 같아진다. 125_fig5_inputs.R
# 의 통합 추정치와 맞춰 볼 수 있도록 그 경우를 따로 찍는다.
mreg <- function(y, v, X) {
  k <- length(y); p <- ncol(X)
  if (k <= p) return(NULL)
  W  <- diag(1 / v, k, k)
  XtW <- t(X) %*% W
  A   <- solve(XtW %*% X)
  b0  <- A %*% XtW %*% y
  r   <- as.vector(y - X %*% b0)
  Qe  <- sum(r^2 / v)
  trP <- sum(1 / v) - sum(diag(A %*% (t(X) %*% (W %*% W) %*% X)))
  tau2 <- max(0, (Qe - (k - p)) / trP)
  ws <- 1 / (v + tau2)
  Ws <- diag(ws, k, k)
  As <- solve(t(X) %*% Ws %*% X)
  b  <- as.vector(As %*% t(X) %*% Ws %*% y)
  se <- sqrt(diag(As))
  z  <- b / se
  # 잔차 I2. Higgins 의 전형적 표본내 분산을 (k - p) 로 쓴다
  w <- 1 / v
  s2 <- (k - p) * sum(w) / (sum(w)^2 - sum(w^2))
  list(k = k, b = b, se = se, lo = b - 1.96 * se, hi = b + 1.96 * se,
       p = 2 * pnorm(-abs(z)), tau2 = tau2, Qe = Qe,
       I2 = 100 * tau2 / (tau2 + s2))
}

## --------------------------------------------------------------- REML ----
# 같은 모형을 tau2 만 REML 로 바꿔 적합한다. Fisher scoring 으로 푼다.
#
#   w_i = 1/(v_i + tau2),  W = diag(w),  P = W - WX(X'WX)^-1 X'W
#   점수   dl/dtau2 = (y'PPy - tr(P)) / 2
#   정보   I        = tr(PP) / 2
#   갱신   tau2 <- tau2 + (y'PPy - tr(P)) / tr(PP)
#
# tau2 가 0 아래로 내려가면 경계에 붙여 멈춘다. 그것이 REML 의 해다.
# 계수와 표준오차는 적률법과 같은 방식으로, 최종 tau2 를 써서 구한다.
mreg_reml <- function(y, v, X, maxit = 200, tol = 1e-12) {
  k <- length(y); p <- ncol(X)
  if (k <= p) return(NULL)
  tau2 <- max(0, var(y) - mean(v))        # 출발값
  conv <- FALSE
  for (it in seq_len(maxit)) {
    w   <- 1 / (v + tau2)
    W   <- diag(w, k, k)
    XtW <- t(X) %*% W
    A   <- solve(XtW %*% X)
    P   <- W - W %*% X %*% A %*% XtW
    Py  <- as.vector(P %*% y)
    num <- sum(Py^2) - sum(diag(P))
    den <- sum(P * t(P))                  # tr(PP). P 는 대칭이다
    if (!is.finite(den) || den <= 0) break
    nw <- tau2 + num / den
    if (nw <= 0) { tau2 <- 0; conv <- TRUE; break }
    if (abs(nw - tau2) < tol) { tau2 <- nw; conv <- TRUE; break }
    tau2 <- nw
  }
  ws <- 1 / (v + tau2)
  Ws <- diag(ws, k, k)
  As <- solve(t(X) %*% Ws %*% X)
  b  <- as.vector(As %*% t(X) %*% Ws %*% y)
  se <- sqrt(diag(As))
  z  <- b / se
  w  <- 1 / v
  s2 <- (k - p) * sum(w) / (sum(w)^2 - sum(w^2))
  list(k = k, b = b, se = se, lo = b - 1.96 * se, hi = b + 1.96 * se,
       p = 2 * pnorm(-abs(z)), tau2 = tau2, conv = conv,
       I2 = 100 * tau2 / (tau2 + s2))
}

fit_set <- function(dd, label, cell_lab) {
  y <- dd$beta_std; v <- dd$se_std^2
  k <- length(y)
  if (k < 10) { say("  %-28s species %d 로 모자라 건너뛴다", label, k); return(NULL) }
  L2 <- log2(dd$n)
  c2 <- median(L2)              # 절편을 읽을 수 있도록 중심화한다
  SE <- dd$se_std
  cSE <- median(SE)

  m0 <- mreg(y, v, matrix(1, k, 1))                      # 절편만
  m1 <- mreg(y, v, cbind(1, L2 - c2))                    # log2(n)
  m2 <- mreg(y, v, cbind(1, dd$n - median(dd$n)))        # 원 척도
  m3 <- mreg(y, v, cbind(1, SE - cSE))                   # 표준오차
  m4 <- mreg(y, v, cbind(1, L2 - c2, SE - cSE))          # 둘 다

  r2 <- function(m) if (is.null(m) || m0$tau2 <= 0) NA_real_ else
    max(0, 100 * (m0$tau2 - m$tau2) / m0$tau2)

  out <- rbindlist(list(
    data.table(set = label, cell = cell_lab, model = "intercept only",
               moderator = NA_character_, k = m0$k, est = m0$b[1],
               lo = m0$lo[1], hi = m0$hi[1], p = m0$p[1],
               tau2 = m0$tau2, I2 = m0$I2, R2 = NA_real_),
    data.table(set = label, cell = cell_lab, model = "log2(strains)",
               moderator = "log2(n)", k = m1$k, est = m1$b[2],
               lo = m1$lo[2], hi = m1$hi[2], p = m1$p[2],
               tau2 = m1$tau2, I2 = m1$I2, R2 = r2(m1)),
    data.table(set = label, cell = cell_lab, model = "strains, raw scale",
               moderator = "n", k = m2$k, est = m2$b[2],
               lo = m2$lo[2], hi = m2$hi[2], p = m2$p[2],
               tau2 = m2$tau2, I2 = m2$I2, R2 = r2(m2)),
    data.table(set = label, cell = cell_lab, model = "standard error",
               moderator = "SE", k = m3$k, est = m3$b[2],
               lo = m3$lo[2], hi = m3$hi[2], p = m3$p[2],
               tau2 = m3$tau2, I2 = m3$I2, R2 = r2(m3)),
    data.table(set = label, cell = cell_lab, model = "both",
               moderator = "log2(n) | SE in model", k = m4$k, est = m4$b[2],
               lo = m4$lo[2], hi = m4$hi[2], p = m4$p[2],
               tau2 = m4$tau2, I2 = m4$I2, R2 = r2(m4))))
  attr(out, "collin") <- cor(L2, SE)
  attr(out, "intercept_at") <- c2
  out
}

# REML 판. 주 분석에 쓰는 두 모형만 적합한다
reml_rows <- function(dd, cell_lab) {
  y <- dd$beta_std; v <- dd$se_std^2; k <- length(y)
  if (k < 10) return(NULL)
  L2 <- log2(dd$n); c2 <- median(L2)
  m0 <- mreg_reml(y, v, matrix(1, k, 1))
  m1 <- mreg_reml(y, v, cbind(1, L2 - c2))
  if (is.null(m0) || is.null(m1)) return(NULL)
  r2 <- if (m0$tau2 > 0) max(0, 100 * (m0$tau2 - m1$tau2) / m0$tau2) else NA_real_
  LAB <- "all fitted species, REML tau2"
  out <- rbindlist(list(
    data.table(set = LAB, cell = cell_lab, model = "intercept only",
               moderator = NA_character_, k = m0$k, est = m0$b[1],
               lo = m0$lo[1], hi = m0$hi[1], p = m0$p[1],
               tau2 = m0$tau2, I2 = m0$I2, R2 = NA_real_),
    data.table(set = LAB, cell = cell_lab, model = "log2(strains)",
               moderator = "log2(n)", k = m1$k, est = m1$b[2],
               lo = m1$lo[2], hi = m1$hi[2], p = m1$p[2],
               tau2 = m1$tau2, I2 = m1$I2, R2 = r2)))
  attr(out, "conv") <- isTRUE(m0$conv) && isTRUE(m1$conv)
  out
}

CELLS <- c(adf_ICE = "anti-defense x conjugation",
           def_prophage = "defense x prophage",
           def_IS = "defense x insertion sequence")

res <- list()
for (cl in names(CELLS)) {
  dd <- d[cell == cl]
  if (!nrow(dd)) next
  hr(sprintf("%s  (%s)", cl, CELLS[[cl]]))
  r <- fit_set(dd, "all fitted species", cl)
  if (is.null(r)) next
  say("  log2(strains) 와 표준오차의 상관 %.3f  (공선성)", attr(r, "collin"))
  say("  절편은 log2(strains) = %.2f, 즉 strain %.0f 개에서 읽는다",
      attr(r, "intercept_at"), 2^attr(r, "intercept_at"))
  say("")
  print(r[, .(model, k, est = round(est, 4),
              CI = sprintf("%+.3f to %+.3f", lo, hi),
              p = signif(p, 2), tau2 = signif(tau2, 3),
              I2 = round(I2), R2 = round(R2))])
  res[[length(res) + 1]] <- r

  ## ------------------------------------------------------- 민감도 ----
  s1 <- dd[n >= 15]
  r1 <- fit_set(s1, "strains >= 15", cl)
  s2 <- dd[beta_std < max(beta_std)]
  r2s <- fit_set(s2, "largest slope dropped", cl)
  s3 <- dd[beta_std > min(beta_std)]
  r3 <- fit_set(s3, "smallest slope dropped", cl)
  for (rr in list(r1, r2s, r3)) if (!is.null(rr)) {
    res[[length(res) + 1]] <- rr
    x <- rr[model == "log2(strains)"]
    say("  %-24s k %2d  log2(n) %+.4f [%+.3f, %+.3f]  p %.2g",
        x$set, x$k, x$est, x$lo, x$hi, x$p)
  }
}

## ------------------------------- Fig 6e, 요소 밖 유전자만의 기울기 ----
if ("taut_free" %in% d$cell) {
  hr("taut_free  (Fig 6e, 요소 안 유전자를 뺀 기울기)")
  dd <- d[cell == "taut_free"]
  r <- fit_set(dd, "all fitted species", "taut_free")
  if (!is.null(r)) {
    say("  log2(strains) 와 표준오차의 상관 %.3f", attr(r, "collin"))
    print(r[, .(model, k, est = round(est, 4),
                CI = sprintf("%+.3f to %+.3f", lo, hi),
                p = signif(p, 2), tau2 = signif(tau2, 3),
                I2 = round(I2), R2 = round(R2))])
    res[[length(res) + 1]] <- r
  }
}

## ------------------------------------------------- metafor 교차검증 ----
hr("metafor 교차검증")
if (!requireNamespace("metafor", quietly = TRUE)) {
  say("metafor 가 없다. 교차검증을 건너뛴다")
  say("일부러 설치하지 않았다. 환경을 2026-10-06 판으로 고정해 두었다")
} else {
  say("metafor %s 로 adf_ICE 의 log2(strains) 를 다시 적합한다",
      as.character(utils::packageVersion("metafor")))
  dd <- d[cell == "adf_ICE"]
  m <- metafor::rma(yi = dd$beta_std, sei = dd$se_std,
                    mods = ~ I(log2(n) - median(log2(n))),
                    method = "DL", data = dd)
  own <- res[[1]][model == "log2(strains)"]
  say("  직접 구현 %+.5f, metafor %+.5f, 차 %.2g",
      own$est, as.numeric(m$b[2]), abs(own$est - as.numeric(m$b[2])))
  if (abs(own$est - as.numeric(m$b[2])) > 1e-4)
    say("  *** 두 값이 다르다. 직접 구현을 믿지 말 것 ***")
}

## ------------------------------------------ REML 민감도 (tau2 추정량) ----
# 주 적합의 적률법을 REML 로 바꾼다. Thompson & Sharp (1999) 가 권하는 쪽이다.
# 셋 다 판정이 같으면 Methods 에 "REML 로 추정해도 결론이 같다" 를 적는다.
# 다르면 본문을 고쳐야 하므로 그 자리에서 찍는다.
hr("REML 민감도")
reml_res <- list()
for (cl in names(CELLS)) {
  dd <- d[cell == cl]
  if (!nrow(dd)) next
  rr <- reml_rows(dd, cl)
  if (is.null(rr)) next
  y <- dd$beta_std; v <- dd$se_std^2
  L2 <- log2(dd$n); c2 <- median(L2)
  dl <- mreg(y, v, cbind(1, L2 - c2))
  rm1 <- rr[model == "log2(strains)"]
  say("  %-13s k %2d", cl, rm1$k)
  say("      DL   %+.4f [%+.3f, %+.3f]  p %.2g  tau2 %.4g",
      dl$b[2], dl$lo[2], dl$hi[2], dl$p[2], dl$tau2)
  say("      REML %+.4f [%+.3f, %+.3f]  p %.2g  tau2 %.4g",
      rm1$est, rm1$lo, rm1$hi, rm1$p, rm1$tau2)
  if (!isTRUE(attr(rr, "conv")))
    say("      *** REML tau2 가 수렴하지 않았다. 이 줄은 믿지 말 것 ***")
  if ((dl$p[2] < 0.05) != (rm1$p < 0.05))
    say("      *** DL 과 REML 의 유의 판정이 다르다. 본문을 고칠 것 ***")
  reml_res[[length(reml_res) + 1]] <- rr
}
res <- c(res, reml_res)
say("")
say("판정이 모두 같으면 Methods 는 적률법만 적고 REML 은 한 구절로 덧붙인다.")

## ----------------------------------------------------------- 저장 ----
R <- rbindlist(res)
fo <- file.path(FUN, "meta_regression.csv")
fwrite(R, fo)
hr("쓴 파일")
say("  %s  %d 행", fo, nrow(R))

hr("읽는 법")
say("주 분석은 각 cell 의 all fitted species 행에서 model = log2(strains) 다.")
say("")
say("  신뢰구간이 0 을 포함하면  -> 추세가 검출되지 않는다. (A) 와 모순되지 않는다")
say("  음수이고 0 을 제외하면    -> (B) 쪽 근거. 참 기울기가 strain 수와 함께 내려간다")
say("")
say("어느 쪽이든 'both' 행은 약한 검정이다. 위에 찍은 공선성 상관을 함께 볼 것.")
say("상관이 크면 두 조절변수를 가르지 못하는 것이고, 그 자체를 한계로 적는다.")
say("")
say("null 로 나오면 (A) 를 증명한 것이 아니라 가를 수 없다는 뜻이다. 본문에는")
say("'표본 크기로 설명된다' 가 아니라 '추세가 검출되지 않는다' 로 적는다.")
say("")
say("REML tau2 행은 민감도다. 본문 수치는 적률법 쪽을 쓴다.")
cat("\n")
