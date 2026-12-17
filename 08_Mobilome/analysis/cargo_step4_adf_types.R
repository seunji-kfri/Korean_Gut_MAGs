#!/usr/bin/env Rscript
# cargo_step4_adf_types.R
#
# Fig 4a 는 기능 범주별 농축을 주고 Fig 4b 는 요소 안 anti-defense 의 유형 구성을
# 준다. 둘은 다른 것을 묻는다. 4a 는 "요소 안이 바깥보다 그것을 더 담는가" 이고
# 4b 는 "요소 안에 있는 것들이 어떤 유형인가" 다. **4b 는 바깥과 비교하지 않으므로
# "Anti-RM 이 요소 안에 몰린다" 를 말하지 못한다.** Anti-RM 이 원래 흔하면 요소 안에
# 많은 것이 당연할 수 있다.
#
# 이 스크립트가 그 빈 자리를 메운다. 유형마다 Fig 4a 와 **똑같은 2x2** 를 유전체별로
# 만들고 Mantel-Haenszel 로 묶는다. 그러면 유형별 농축을 유전체를 고정한 채 말할 수
# 있다. 2026-11-24 에 열었다. 그 전에는 이 분석을 안 한 이유가 어느 문서에도 적혀
# 있지 않았다. 결정이 아니라 빈 자리였다.
#
# 분자는 bakta_adf_location.csv 에서 온다. 2,441 유전자마다 type 과 kind 가 있고
# 겹침 판정은 중점 규칙이다. 분모는 cargo_cds_counts.tsv 의 유전체별 CDS 수로,
# Fig 4a 가 쓰는 바로 그 분모다. 두 경로의 요소 안 개수는 이미 맞춰져 있다
# (bakta_location_analysis.R 3b 절).
#
# **문턱을 두지 않는다.** 유전자가 적은 유형을 빼면 사후 조정이 된다. 전부 돌리고
# 신뢰구간이 정밀도를 말하게 둔다. MH 는 희박한 2x2 를 묶으라고 있는 방법이다.
#
# BH 는 이 표 전체를 한 가족으로 본다. 유형 x 요소종류 칸 전부다. 돌리기 전에 정했다.
#
# usage: Rscript cargo_step4_adf_types.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

source(file.path(ROOT, "cargo_classes.R"))
stopifnot(exists("mh_or"))

## ------------------------------------------------------- 1. 분모 ----
hr("1. 분모. Fig 4a 와 같은 것을 쓴다")
counts <- fread(file.path(FUN, "cargo_cds_counts.tsv"), sep = "\t",
                na.strings = c("", "NA"), showProgress = FALSE)
tot <- counts[, .(n = sum(n_cds)), by = .(genome_id, membership)]
say("유전체 %d, CDS %s", uniqueN(tot$genome_id),
    format(tot[, sum(n)], big.mark = ","))
print(tot[, .(cds = sum(n)), by = membership][order(-cds)])

## ------------------------------------------------------- 2. 분자 ----
hr("2. 분자. 유형별 anti-defense 유전자")
adl <- fread(file.path(FUN, "bakta_adf_location.csv"))
stopifnot(all(c("genome_id", "type", "inside", "kind") %in% names(adl)))
say("anti-defense 유전자 %d, 유형 %d", nrow(adl), uniqueN(adl$type))
say("요소 안 %d", adl[inside == TRUE, .N])
print(adl[inside == TRUE, .N, by = kind][order(-N)])
# 3b 절이 cargo 경로와 맞춰 둔 값이다. 어긋나면 둘 중 하나가 다시 돌지 않은 것이다
stopifnot(adl[inside == TRUE & kind == "prophage", .N] == 370L,
          adl[inside == TRUE & kind == "ICE", .N] == 247L,
          adl[inside == TRUE & kind == "both", .N] == 6L)
say("3b 와 일치한다")

TYPES <- adl[, .N, by = type][order(-N), type]
say("")
print(adl[, .(genes = .N, inside = sum(inside)), by = type][order(-genes)])

## --------------------------------------------------- 3. 유형별 MH ----
hr("3. 유형마다 Mantel-Haenszel")
say("Fig 4a 와 같은 2x2 다. 행은 이 유형인가 아닌가, 열은 요소 안인가 바깥인가,")
say("층은 유전체다. OR > 1 이면 같은 유전체의 나머지보다 요소 안에 몰려 있다는 뜻이다.")
say("")

one_type <- function(kind, lab) {
  ins_lab <- if (kind == "prophage") c("prophage", "both") else c("ICE", "both")
  base <- merge(
    tot[membership %in% c(kind, "both"), .(cds_in = sum(n)), by = genome_id],
    tot[membership == "outside", .(cds_out = sum(n)), by = genome_id],
    by = "genome_id", all = TRUE)
  base[is.na(cds_in), cds_in := 0L][is.na(cds_out), cds_out := 0L]

  rbindlist(lapply(TYPES, function(k) {
    x <- adl[type == k]
    gi <- x[inside == TRUE & kind %in% ins_lab, .(g_in = .N), by = genome_id]
    go <- x[inside == FALSE, .(g_out = .N), by = genome_id]
    d <- merge(base, gi, by = "genome_id", all.x = TRUE)
    d <- merge(d, go, by = "genome_id", all.x = TRUE)
    d[is.na(g_in), g_in := 0L][is.na(g_out), g_out := 0L]
    # 분자가 분모를 넘을 수 없다. 넘으면 두 경로의 유전체 집합이 어긋난 것이다
    if (d[g_in > cds_in | g_out > cds_out, .N])
      stop(sprintf("%s / %s: 분자가 분모를 넘는 유전체 %d 개", lab, k,
                   d[g_in > cds_in | g_out > cds_out, .N]))
    r <- mh_or(d$g_in, d$cds_in - d$g_in, d$g_out, d$cds_out - d$g_out, label = k)
    r[, element := lab]
    r
  }))
}
res <- rbindlist(list(one_type("prophage", "prophage"), one_type("ICE", "ICE")))
setnames(res, "comparison", "adf_type")
res[, p_adj := p.adjust(p, method = "BH")]
res[, `:=`(in_pct = 100 * inside_gene / inside_cds,
           out_pct = 100 * outside_gene / outside_cds)]
# 2026-11-24. 수가 안 나오는 칸의 사유를 갈라 적는다. 처음에 전부 "유전자가 적어서"
# 로 묶었는데 틀렸다. NADP 는 요소 안 24 바깥 0 이고, 적어서가 아니라 **전부 안에
# 있어서** 오즈비가 무한대다. 가장 센 신호가 "추정 불가" 로 읽히면 정반대가 된다.
res[, status := fifelse(
  !is.na(OR), "estimated",
  fifelse(inside_gene == 0 & outside_gene == 0,
          "no gene of this type in the genomes carrying this element",
  fifelse(outside_gene == 0,
          "every gene of this type lies inside the element; the odds ratio is unbounded",
  fifelse(inside_gene == 0,
          "no gene of this type lies inside the element; the odds ratio is zero",
          "too sparse for a stratified estimate"))))]

for (el in c("prophage", "ICE")) {
  say("")
  say("-- %s --", el)
  print(res[element == el][order(-inside_gene),
        .(adf_type, k_strata, inside = inside_gene, outside = outside_gene,
          OR = round(OR, 2),
          CI = fifelse(is.na(OR), "-", sprintf("%.2f-%.2f", lo, hi)),
          p_adj = signif(p_adj, 2),
          status = fifelse(status == "estimated", "",
                    fifelse(grepl("^every", status), "all inside",
                     fifelse(grepl("^no gene of this type lies", status), "none inside",
                      fifelse(grepl("^no gene of this type in", status), "absent",
                              "too sparse")))))])
}

## ------------------------------------------------------- 4. 검산 ----
hr("4. 검산")
# 유형을 전부 더하면 anti-defense 전체의 요소 안 개수가 되어야 한다
for (el in c("prophage", "ICE")) {
  want <- adl[inside == TRUE &
              kind %in% (if (el == "prophage") c("prophage", "both")
                         else c("ICE", "both")), .N]
  got <- res[element == el, sum(inside_gene)]
  say("%-9s 유형 합 %d, 전체 %d", el, got, want)
  if (got != want) stop("유형별 합이 전체와 다르다")
}
say("")
say("수가 나오지 않은 칸 %d. 사유는 같지 않다", res[is.na(OR), .N])
if (res[is.na(OR), .N])
  print(res[is.na(OR), .(element, adf_type, inside_gene, outside_gene, status)])
say("")
say("**전부 안에 있어 오즈비가 무한대인 칸은 농축이 없는 것이 아니라 가장 센")
say("  경우다.** 유전자가 적어 수가 안 나오는 칸과 섞어 읽으면 안 된다.")

## ------------------------------- 5. 프로파지 안 대 접합 안, 직접 ----
hr("5. 두 요소를 다 가진 유전체에서 직접 맞대기")
# 위 두 오즈비는 같은 기준("요소 밖")을 쓰므로 나란히 읽을 수는 있다. 다만 층이
# 다르다. 프로파지 쪽은 1,394 유전체, 접합 쪽은 453 유전체에서 나온다. "ICE 가
# 프로파지보다 Anti-RM 을 더 싣는다" 를 주장하려면 기준을 거치지 않고 직접 맞대는
# 편이 낫다. 두 요소를 다 가진 유전체만 층으로 쓴다.
#
# **양쪽에 걸친 것은 뺀다.** 한 유전자가 프로파지 안이면서 접합 안이면 2x2 의 두 열에
# 동시에 들어가 표가 성립하지 않는다. 유전자 쪽은 kind == "both" 6 개를, 분모 쪽은
# membership == "both" 인 CDS 를 뺀다. 위 3 절은 Fig 4a 규칙대로 both 를 양쪽에
# 넣었으므로 두 절의 수가 다른 것이 정상이다.
bp <- merge(tot[membership == "prophage", .(cds_p = sum(n)), by = genome_id],
            tot[membership == "ICE",      .(cds_i = sum(n)), by = genome_id],
            by = "genome_id")
say("두 요소를 다 가진 유전체 %d", nrow(bp))
say("그 안의 CDS: 프로파지만 %s, 접합만 %s",
    format(bp[, sum(cds_p)], big.mark = ","), format(bp[, sum(cds_i)], big.mark = ","))

head2 <- rbindlist(lapply(TYPES, function(k) {
  x <- adl[type == k & inside == TRUE]
  gp <- x[kind == "prophage", .(g_p = .N), by = genome_id]
  gi <- x[kind == "ICE",      .(g_i = .N), by = genome_id]
  d <- merge(bp, gp, by = "genome_id", all.x = TRUE)
  d <- merge(d, gi, by = "genome_id", all.x = TRUE)
  d[is.na(g_p), g_p := 0L][is.na(g_i), g_i := 0L]
  if (d[g_p > cds_p | g_i > cds_i, .N]) stop("분자가 분모를 넘는다: ", k)
  r <- mh_or(d$g_p, d$cds_p - d$g_p, d$g_i, d$cds_i - d$g_i, label = k)
  r
}))
setnames(head2, c("comparison", "inside_gene", "inside_cds", "outside_gene",
                  "outside_cds"),
         c("adf_type", "prophage_gene", "prophage_cds", "ice_gene", "ice_cds"))
head2[, p_adj := p.adjust(p, method = "BH")]
head2[, status := fifelse(!is.na(OR), "estimated",
                 fifelse(prophage_gene == 0 & ice_gene == 0, "absent from both",
                 fifelse(ice_gene == 0, "found only inside prophages",
                 fifelse(prophage_gene == 0, "found only inside conjugation systems",
                         "too sparse"))))]
say("")
say("OR > 1 이면 접합 안보다 프로파지 안에 더 몰려 있다는 뜻이다")
print(head2[order(-prophage_gene - ice_gene),
      .(adf_type, prophage = prophage_gene, conjugation = ice_gene,
        OR = round(OR, 2),
        CI = fifelse(is.na(OR), "-", sprintf("%.2f-%.2f", lo, hi)),
        p_adj = signif(p_adj, 2),
        status = fifelse(status == "estimated", "", status))])
fwrite(head2, file.path(FUN, "cargo_step4_adf_type_head_to_head.tsv"), sep = "\t")
say("")
say("written: cargo_step4_adf_type_head_to_head.tsv")

fwrite(res[, .(element, adf_type, k_strata, inside_gene, inside_cds,
               outside_gene, outside_cds, in_pct, out_pct, OR, lo, hi, p, p_adj,
               status)],
       file.path(FUN, "cargo_step4_adf_type_enrichment.tsv"), sep = "\t")
say("")
say("written: cargo_step4_adf_type_enrichment.tsv")
say("")
say("읽는 법. Fig 4b 는 요소 안의 구성만 보인다. 이 표는 같은 유형이 요소 바깥보다")
say("안에 더 있는지를 유전체를 고정한 채 말한다. 둘이 갈리는 유형이 있으면,")
say("그 유형은 요소 안에 많지만 원래 흔해서 그런 것이다.")
