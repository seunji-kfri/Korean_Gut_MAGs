#!/usr/bin/env Rscript
# S06_heterogeneity.R   (2026-10-20 에 S08 에서 번호가 바뀌었다)
#
# Supplementary Figure S6: 종별 이질성을 무엇이 설명하는가.
#
# Fig 6 은 세 관계의 종별 기울기를 보이고 하나만 일관된다는 것을 말한다. 왜 하나만
# 일관되는지는 말하지 못한다. 이 그림이 그것을 맡는다.
#
# 종의 IS 보유량이 `adf -> ICE` 의 종 사이 이질성의 61% 를 설명한다. 나머지 두 관계는
# 같은 변수로 설명되지 않는다. **특이성이 핵심이므로 세 관계를 같은 축에 그린다.**
# 하나만 그리면 "IS 가 기울기를 설명한다" 로 읽히고, 그것은 이 자료가 말하는 것보다
# 넓다.
#
# x 축은 선형이다. 메타회귀를 원래 IS 에 선형으로 적합했으므로, 축을 바꾸면 그려진
# 선과 적합한 모형이 달라진다. IS 가 가장 큰 종의 지렛대도 선형 축에서 보인다.
# 그 종을 빼도 결과가 남는 것은 leave-one-out 으로 확인했다 (DECISION_RULES 15절).
#
# usage: Rscript S06_heterogeneity.R
#   environment: R44_env
#   output: figures_204/FigS6_heterogeneity.{pdf,png}
#           figures_204/panels/FigS6{a,b}.rds   <- Source Data 용

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
FIG  <- file.path(ROOT, "figures_204")
PAN  <- file.path(FIG, "panels")
dir.create(PAN, showWarnings = FALSE, recursive = TRUE)

say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

## ------------------------------------------- DL, meta_islands.R 과 동일 ----
meta_dl <- function(b, se) {
  w <- 1 / se^2; fixed <- sum(w * b) / sum(w)
  Q <- sum(w * (b - fixed)^2); k <- length(b)
  C <- sum(w) - sum(w^2) / sum(w)
  list(tau2 = max(0, (Q - (k - 1)) / C),
       I2 = max(0, 100 * (Q - (k - 1)) / Q))
}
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
  list(b0 = b[1], b1 = b[2], se1 = sb[2],
       p = 2 * pnorm(-abs(b[2] / sb[2])), tau2 = tau2,
       V = P2)
}

## ------------------------------------------------------------- 입력 ----
s <- fread(file.path(FUN, "fig5_species_bakta.csv"))
# 2026-11-22. se 를 CI 에서 역산하지 않고 125_fig5_inputs.R 이 쓴 se_std 를 쓴다.
# 역산은 CI 가 1.96 으로 그려졌다고 가정했는데, 2026-11-21 에 CI 를 t 임계값으로
# 바꾸면서 그 가정이 깨졌다 (자유도 5 이면 2.571, se 가 31% 부풀려진다)
if (!"se_std" %in% names(s))
  stop("fig5_species_bakta.csv 에 se_std 가 없다. 125_fig5_inputs.R 을 먼저 돌릴 것")
d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
s[, species_cluster := as.character(species_cluster)]
d[, species_cluster := as.character(species_cluster)]
sp <- d[, .(IS = as.double(median(internal_IS))), by = species_cluster]

CELLS <- c(adf_ICE      = "Anti-defense and conjugation systems",
           def_prophage = "Defense and prophages",
           def_IS       = "Defense and IS elements")

# 패널 제목은 plotmath 로 그린다. 방향을 화살표로 보이지 않으면 어느 쪽이 설명하고
# 어느 쪽이 설명되는지 알 수 없어 "두 변수를 나열" 로만 읽힌다.
#
# 화살표를 유니코드로 직접 쓰지 않는다. 앞서 유니코드 beta 와 tau 가 PNG 에서
# 글리프가 없어 점으로 깨졌다. plotmath 의 `%->%` 는 그려서 만들므로 안전하다.
#
# `%->%` 는 이항 연산자다. `~~` 를 그 앞뒤에 붙이면 피연산자가 비어 문법 오류가
# 난다. 간격은 plotmath 가 알아서 준다.
#
# 2026-10-24. "conjugative elements" 를 "conjugation systems" 로 바꿨다. CELLS 의 값이
# TITLES 의 열쇠이므로 둘을 같이 바꿔야 한다. 아래 stopifnot 은 문법만 보고 열쇠가
# 맞는지는 보지 않으므로, 한쪽만 바꾸면 mkp() 의 TITLES[[rel]] 에서 NULL 이 된다.
TITLES <- c(
  "Anti-defense and conjugation systems" =
    "Anti*'-'*defense %->% conjugation~systems",
  "Defense and prophages" = "Defense %->% prophages",
  "Defense and IS elements" = "Defense %->% IS~elements")
stopifnot(all(vapply(TITLES, function(s)
  !inherits(try(parse(text = s), silent = TRUE), "try-error"), logical(1))))

mk <- function(cl) {
  z <- merge(s[cell == cl], sp, by = "species_cluster")
  z[, `:=`(y = beta_std, se = se_std)]
  z[, w := 1 / se^2]
  z[, relation := factor(CELLS[[cl]], levels = unname(CELLS))]
  z[, .(species_cluster, species_name, relation, n, IS, y, se, w)]
}
D <- rbindlist(lapply(names(CELLS), mk))

hr("기울기의 분포")
print(D[, .(species = .N,
            min = round(min(y), 2), q1 = round(quantile(y, .25), 2),
            med = round(median(y), 2), q3 = round(quantile(y, .75), 2),
            max = round(max(y), 2),
            below_minus1 = sum(y < -1)), by = relation])
say("")
say("y 축을 어디서 끊을지 결정하는 수치다. 아래쪽 꼬리가 한두 점이면")
say("축이 그 점 때문에 늘어나 나머지 50 점이 눌린다.")

## ------------------------------------------------------------- 적합 ----
hr("적합")
FIT <- rbindlist(lapply(names(CELLS), function(cl) {
  z <- D[relation == CELLS[[cl]]]
  base <- meta_dl(z$y, z$se)
  xs <- (z$IS - mean(z$IS)) / sd(z$IS)
  r <- mreg1(z$y, z$se, xs)
  data.table(cell = cl, relation = CELLS[[cl]], k = nrow(z),
             b0 = r$b0, b1 = r$b1, se1 = r$se1, p = r$p,
             mx = mean(z$IS), sx = sd(z$IS),
             tau2_null = base$tau2, tau2_mod = r$tau2, I2_null = base$I2,
             drop = 100 * (base$tau2 - r$tau2) / base$tau2,
             v11 = r$V[1, 1], v12 = r$V[1, 2], v22 = r$V[2, 2])
}))
print(FIT[, .(relation, k, beta_per_sd = round(b1, 3), p = signif(p, 2),
              I2 = round(I2_null), tau2_drop = round(drop, 1))])

# 적합선과 그 띠. 표준화 x 에서 적합했으므로 원래 IS 로 되돌려 그린다.
band <- FIT[, {
  xr <- D[relation == .BY$relation, range(IS)]
  xg <- seq(xr[1], xr[2], length.out = 120)
  xz <- (xg - mx) / sx
  fit <- b0 + b1 * xz
  sef <- sqrt(v11 + 2 * xz * v12 + xz^2 * v22)
  .(IS = xg, fit = fit, lo = fit - 1.96 * sef, hi = fit + 1.96 * sef)
}, by = relation]

# plotmath 로 적는다. 유니코드 beta 와 tau 는 PNG 에서 글리프가 없어 점으로 깨진다
# (PATHS.md). `==` 는 R 문법에서 연쇄가 되지 않으므로 `list()` 로 이어 붙인다.
# plotmath 의 list 는 쉼표로 늘어놓는다.
LAB <- FIT[, .(relation,
               txt = sprintf("list(beta == %+.3f, italic(P) == %s, Delta*tau^2 == %+.0f*'%%')",
                             b1, format(signif(p, 2), scientific = TRUE), -drop))]

## --------------------------------------------------------- y 축 자르기 ----
# 한 점 때문에 축이 늘어나 나머지가 눌린다. 자르되 숨기지 않는다.
#
# 경계를 손으로 정하지 않고 자료가 정하게 한다. Q1 에서 IQR 의 3배 아래를 벗어난
# 점만 축 밖으로 본다. 1.5배의 통상 기준은 여기서 너무 많이 걸러, 설명되지 않는
# 관계의 정상적인 아래쪽 꼬리까지 삼각형이 된다.
D[, fence := quantile(y, .25) - 3 * IQR(y), by = relation]
D[, off := y < fence]
hr("축 밖으로 나가는 점")
print(D[off == TRUE, .(relation, species = species_name, n,
                       IS = round(IS, 1), y = round(y, 2),
                       fence = round(fence, 2))])
print(D[, .(species = .N, off = sum(off)), by = relation])

# 세 패널이 같은 y 축을 쓴다. a 가 가파르고 b 가 평평하다는 것이 이 그림의 전부이고,
# 축이 다르면 그 비교가 성립하지 않는다.
YR <- c(min(c(D[off == FALSE, y], band$lo)),
        max(c(D[off == FALSE, y], band$hi)))
YR <- YR + c(-1, 1) * 0.04 * diff(YR)
D[, yplot := pmax(y, YR[1])]
say("")
say("공통 y 축 %.2f ~ %.2f", YR[1], YR[2])

## -------------------------------------------------------------- 그림 ----
TH <- theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.15),
        strip.background = element_blank(),
        strip.text = element_text(size = 7.5, face = "bold"),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 10))

PT  <- "#1f6f8b"
ACC <- "#b4656f"

mkp <- function(rel, show_y_title, is_first = FALSE) {
  dd <- D[relation == rel]; bb <- band[relation == rel]
  ll <- LAB[relation == rel]
  ggplot(dd[off == FALSE], aes(IS, yplot)) +
    # 0 선이 읽기의 기준이다. 기울기가 0 이면 그 종 안에서 두 양이 함께 움직이지
    # 않는다는 뜻이므로, 점이 이 선 위인지 아래인지가 첫 번째로 보여야 한다.
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey35") +
    geom_ribbon(data = bb, aes(IS, ymin = lo, ymax = hi),
                inherit.aes = FALSE, fill = ACC, alpha = 0.16) +
    geom_line(data = bb, aes(IS, fit), inherit.aes = FALSE,
              colour = ACC, linewidth = 0.5) +
    geom_point(aes(size = w), colour = PT, alpha = 0.7, stroke = 0) +
    # 축 밖으로 나간 점. 경계에 삼각형으로 둔다
    geom_point(data = dd[off == TRUE], aes(IS, yplot), inherit.aes = FALSE,
               shape = 25, size = 1.4, colour = PT, fill = PT, alpha = 0.8) +
    scale_size_continuous(range = c(0.5, 2.6), guide = "none") +
    annotate("text", x = Inf, y = Inf, hjust = 1.04, vjust = 1.7,
             size = 2.2, parse = TRUE, label = ll$txt) +
    coord_cartesian(ylim = YR, clip = "off") +
    labs(x = "IS elements per genome, species median",
         y = if (show_y_title) "Within-species slope (SD per SD)" else NULL,
         title = parse(text = TITLES[[as.character(rel)]])[[1]],
         subtitle = if (is_first)
           "one point is one species; y is the strain-level slope inside it"
         else NULL) +
    TH + theme(plot.title = element_text(size = 8, face = "bold",
                                         hjust = 0.5, margin = margin(b = 1)),
               plot.subtitle = element_text(size = 6.5, colour = "grey35",
                                            hjust = 0.5, margin = margin(b = 3)))
}

pa <- mkp(unname(CELLS)[1], TRUE, is_first = TRUE)
pb <- mkp(unname(CELLS)[2], TRUE) | mkp(unname(CELLS)[3], FALSE)

fig <- pa / pb +
  plot_layout(heights = c(1.1, 1)) +
  plot_annotation(tag_levels = list(c("a", "b", ""))) &
  theme(plot.tag.location = "margin")

ggsave(file.path(FIG, "FigS6_heterogeneity.pdf"), fig,
       width = 180, height = 150, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG, "FigS6_heterogeneity.png"), fig,
       width = 180, height = 150, units = "mm", dpi = 400)

## ------------------------------------------- panel rds, S6 이후 규칙 ----
# Supp Fig 의 Source Data 는 이 rds 에서 만든다. S1~S5 는 아직 없다
# (MANUSCRIPT_PLAN 작업 순서 16번).
saveRDS(D[relation == unname(CELLS)[1]], file.path(PAN, "FigS6a.rds"))
saveRDS(D[relation != unname(CELLS)[1]], file.path(PAN, "FigS6b.rds"))

hr("쓴 파일")
say("  figures_204/FigS6_heterogeneity.pdf / .png   180 x 150 mm")
say("  figures_204/panels/FigS6a.rds  %d 행", D[relation == unname(CELLS)[1], .N])
say("  figures_204/panels/FigS6b.rds  %d 행", D[relation != unname(CELLS)[1], .N])

hr("legend 에 적을 것")
say("a 와 b 의 점 하나가 종 하나이고, 점의 크기는 그 종 기울기의 정밀도(1/SE^2)다.")
say("선과 띠는 DerSimonian-Laird 메타회귀의 적합과 95%% 신뢰구간이다.")
say("b 의 두 관계는 같은 변수로 설명되지 않는다. 특이성을 보이기 위해 같은 축에 둔다.")
say("a 의 오른쪽 끝 종을 빼도 결과가 남는 것은 leave-one-out 으로 확인했다.")
say("**아래 삼각형은 y 축 아래로 벗어난 종이며 그 자리에 있지 않다.** 세 관계에")
say("하나씩 있고, 적합은 자르지 않은 값으로 했다. legend 에 반드시 적는다.")
say("")
say("세 관계의 I^2 는 %s 다.",
    paste(sprintf("%s %.0f%%", FIT$cell, FIT$I2_null), collapse = ", "))
say("")
say("PNG 가 아니라 PDF 에서 패널 태그와 수식 라벨을 확인한다 (PATHS.md).")
