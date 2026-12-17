#!/usr/bin/env Rscript
# cargo_step2_composition.R   v2
#
# Step 2 of the cargo annotation: is each functional class denser inside
# prophages and ICEs than in the rest of the same genome?
#
# Each genome supplies its own 2x2 table of (class, other CDS) x (inside,
# outside) and the tables are combined by Mantel-Haenszel stratified on
# genome. Stratifying on genome controls species, strain, genome size and
# annotation batch at once, so the species structure that forced the Mundlak
# decomposition elsewhere does not arise here.
#
# v1 could only test the defence and anti-defence flags, because step 1 kept
# product strings for element interiors alone. Step 1 v5 classes every CDS, so
# all classes are testable now. The defence and anti-defence rows must come out
# at the values v1 produced, and that is asserted rather than eyeballed.
#
# What the classes are and are not is set out in cargo_classes.R. The
# antimicrobial resistance class is a keyword match on product names and
# indicates where to look; it is not a count of resistance determinants.
#
# usage:  Rscript cargo_step2_composition.R
#   environment: R44_env
#   inputs: cargo_cds_inside.tsv.gz, cargo_cds_counts.tsv  (step 1 v5)

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
OUT  <- file.path(ROOT, "analysis/rework/function_204")
source(file.path(ROOT, "cargo_classes.R"))
stopifnot(exists("cargo_class"), exists("mh_or"))

f_in  <- file.path(OUT, "cargo_cds_inside.tsv.gz")
f_cnt <- file.path(OUT, "cargo_cds_counts.tsv")
stopifnot(file.exists(f_in), file.exists(f_cnt))

# na.strings must include the empty string. fwrite writes NA as an empty field
# and fread reads that back as "" in a character column, so without this every
# row looks like it carries a system call.
inside <- fread(f_in,  sep = "\t", na.strings = c("", "NA"),
                showProgress = FALSE)
counts <- fread(f_cnt, sep = "\t", na.strings = c("", "NA"),
                showProgress = FALSE)

## -------------------------------------------------- 선택적 유전체 필터 ----
# 2026-12-08 신설. cargo_step3_amr.R 과 같은 장치다.
#
#   Rscript cargo_step2_composition.R                      기존과 완전히 같다
#   Rscript cargo_step2_composition.R keep.txt no_abx      목록의 유전체만 쓴다
#
# 두 번째 인자는 출력 파일 이름에 붙는 꼬리표이고, 있으면 본 분석 출력을 덮지
# 않는다. 인자가 없으면 아무것도 걸리지 않는다.
#
# 본문의 획득 내성 오즈비 1.80 은 이 스크립트의 이름 기반 키워드 범주에서 나온다.
# cargo_step3_amr.R 의 AMRFinderPlus 기반 값과 다른 측정이므로, 민감도를 물을
# 때는 본문이 쓰는 쪽에서도 같은 집합으로 돌려야 짝이 맞는다.
.args  <- commandArgs(trailingOnly = TRUE)
KEEP_F <- if (length(.args) >= 1) .args[1] else NA_character_
TAG    <- if (length(.args) >= 2) .args[2] else NA_character_
if (!is.na(KEEP_F)) {
  if (!file.exists(KEEP_F)) stop("유전체 목록이 없다: ", KEEP_F)
  if (is.na(TAG)) stop("꼬리표를 두 번째 인자로 줄 것. 본 분석 출력을 덮지 않기 위해서다")
  keep <- unique(fread(KEEP_F, header = FALSE)[[1]])
  n0 <- uniqueN(counts$genome_id)
  inside <- inside[genome_id %in% keep]
  counts <- counts[genome_id %in% keep]
  n1 <- uniqueN(counts$genome_id)
  cat(sprintf("\n*** 유전체 필터: %s ***\n목록 %d 개, 적용 전 %d, 적용 후 %d 유전체\n",
              KEEP_F, length(keep), n0, n1))
  if (n1 == 0) stop("남은 유전체가 없다. 목록의 id 형식을 확인할 것")
}

stopifnot("cargo_class" %in% names(counts))
cat(sprintf("inside-element CDS: %s\ncount rows: %s\n",
            format(nrow(inside), big.mark = ","),
            format(nrow(counts), big.mark = ",")))

## ------------------------------------------------- per genome totals ----
# "both" means inside a prophage and inside an ICE. Those CDS count towards
# each element class rather than being dropped, so a gene in an overlapping
# region is counted in both comparisons. The overlap is small and reported.
counts[, cargo_class := factor(cargo_class, levels = CARGO_CLASS_LEVELS)]
stopifnot(!any(is.na(counts$cargo_class)))

tot <- counts[, .(n = sum(n_cds)), by = .(genome_id, membership)]
cls <- counts[, .(n = sum(n_cds)), by = .(genome_id, membership, cargo_class)]

cat(sprintf("\nCDS inside both a prophage and an ICE: %s (%.2f%% of all CDS)\n",
            format(tot[membership == "both", sum(n)], big.mark = ","),
            100 * tot[membership == "both", sum(n)] / tot[, sum(n)]))

inside_of <- function(d, kind) {
  d[membership %in% c(kind, "both"),
    .(n = sum(n)), by = setdiff(names(d), c("membership", "n"))]
}
outside_of <- function(d) {
  d[membership == "outside",
    .(n = sum(n)), by = setdiff(names(d), c("membership", "n"))]
}

## ------------------------------------------------- the test, per class ----
one_class <- function(kind, lab) {
  ti <- inside_of(tot, kind); setnames(ti, "n", "cds_in")
  to <- outside_of(tot);      setnames(to, "n", "cds_out")
  base <- merge(ti, to, by = "genome_id", all = TRUE)
  base[is.na(cds_in),  cds_in  := 0L]
  base[is.na(cds_out), cds_out := 0L]

  ci <- inside_of(cls, kind); setnames(ci, "n", "g_in")
  co <- outside_of(cls);      setnames(co, "n", "g_out")

  rbindlist(lapply(CARGO_CLASS_LEVELS, function(k) {
    d <- merge(base, ci[cargo_class == k, .(genome_id, g_in)],
               by = "genome_id", all.x = TRUE)
    d <- merge(d, co[cargo_class == k, .(genome_id, g_out)],
               by = "genome_id", all.x = TRUE)
    d[is.na(g_in),  g_in  := 0L]
    d[is.na(g_out), g_out := 0L]
    r <- mh_or(d$g_in, d$cds_in - d$g_in,
               d$g_out, d$cds_out - d$g_out,
               label = k)
    r[, element := lab]
    r
  }))
}

res <- rbindlist(list(one_class("prophage", "prophage"),
                      one_class("ICE", "ICE")))
res[, p_adj := p.adjust(p, method = "BH")]
res[, `:=`(in_pct = 100 * inside_gene / inside_cds,
           out_pct = 100 * outside_gene / outside_cds)]

## ------------------------------------------- agreement with step 2 v1 ----
# v1 tested the two tool-called classes with the same estimator on the same
# data. Those numbers are the check that the rewrite did not change the test.
chk <- res[comparison %in% c("defence (tool call)",
                             "anti-defence (tool call)")]
# Updated when step 1 v6 brought the ICE spans in line with the convention in
# weekend_analyses.R: one span per contig, and none over 100 kb. The earlier
# spans ran past the element and took chromosome with them, which halved the
# ICE anti-defence odds ratio (18.58) and hid a depletion of defence (0.90).
# The prophage values did not move, because prophage spans never changed.
expected <- data.table(
  element    = c("prophage", "prophage", "ICE", "ICE"),
  comparison = c("defence (tool call)", "anti-defence (tool call)",
                 "defence (tool call)", "anti-defence (tool call)"),
  or_v1      = c(1.12, 5.24, 0.81, 30.01))
cmp <- merge(chk[, .(element, comparison, OR)], expected,
             by = c("element", "comparison"))
cat("\n===== agreement with the step 2 v1 values =====\n")
print(cmp[, .(element, comparison, OR = round(OR, 2), or_v1,
              diff = round(OR - or_v1, 3))])
if (cmp[abs(OR - or_v1) > 0.03, .N]) {
  cat("  MISMATCH. The rewrite changed the test, not only its scope.\n")
  cat("  Stop here and find the cause before reading anything below.\n")
} else {
  cat("  agrees\n")
}

## ------------------------------------------------------------ report ----
cat("\n===== within-genome enrichment by class, Mantel-Haenszel =====\n")
cat("OR > 1 means the class is denser inside the element than in the rest of\n")
cat("the same genome. in_pct and out_pct are the raw shares, for scale.\n")
for (k in c("ICE", "prophage")) {
  cat(sprintf("\n-- %s, %d genomes contribute\n",
              k, res[element == k, max(k_strata)]))
  print(res[element == k][order(-OR),
    .(class = comparison, inside = inside_gene, outside = outside_gene,
      in_pct = round(in_pct, 2), out_pct = round(out_pct, 2),
      OR = round(OR, 2), CI = sprintf("%.2f-%.2f", lo, hi),
      p_adj = signif(p_adj, 2))])
}

cat("\n===== classes depleted inside elements =====\n")
cat("a class below 1 is part of the resident genome that elements displace\n")
print(res[hi < 1][order(OR),
  .(element, class = comparison, OR = round(OR, 2),
    CI = sprintf("%.2f-%.2f", lo, hi), p_adj = signif(p_adj, 2))])

cat("\n===== anti-defence by system type and element =====\n")
adf_named <- inside[!is.na(adf_sys), .(n = .N),
                    by = .(membership, adf_sys)][order(-n)]
print(adf_named)

cat("\n===== resistance determinants inside elements, by name =====\n")
cat("the acquired-determinant class is a keyword match. These are the product\n")
cat("strings behind it, so the class can be judged rather than trusted.\n")
det <- inside[cargo_class == "acquired resistance determinant (keyword)",
              .(n = .N), by = .(membership, product)][order(-n)]
print(head(det, 25))

cat("\nREMINDER: this is still a keyword match. An enrichment here says the\n")
cat("question is worth asking properly with AMRFinderPlus; it is not a count\n")
cat("of resistance determinants and must not be reported as one.\n")

## --------------------------------------------------------------- write ----
f1 <- file.path(OUT, sprintf("cargo_step2_enrichment_by_class%s.tsv", if (is.na(TAG)) "" else paste0("_", TAG)))
f2 <- file.path(OUT, sprintf("cargo_step2_adf_by_type%s.tsv", if (is.na(TAG)) "" else paste0("_", TAG)))
f3 <- file.path(OUT, sprintf("cargo_step2_top_products%s.tsv", if (is.na(TAG)) "" else paste0("_", TAG)))

# 2026-11-16. 전수 목록을 따로 쓴다. f3 는 범주마다 상위 15 개만 남기는데 그것은
# 그림을 그리기 위한 것이고 보조 표로는 모자라다. 기능 범주 가운데 셋만 도구가
# 부르고 나머지는 Bakta product 이름에 건 정규식이므로, 심사자가 "그 범주 안에
# 무엇이 들어 있느냐" 를 물으면 전수를 보일 수 있어야 한다. 그래야 범주를 믿는
# 대신 확인할 수 있다. f3 는 그대로 둔다. S05_cargo_composition.R 이 그것을 읽는다.
f4 <- file.path(OUT, sprintf("cargo_step2_products_all%s.tsv", if (is.na(TAG)) "" else paste0("_", TAG)))
all_prod <- inside[, .(n = .N), by = .(membership, cargo_class, product)]

# 2026-11-17. 유전체 단위 product 표. 보조 표 S5 의 다른 시트들은 집계값이라
# 유전체마다 무엇이 실려 있는지 물을 수 없다. amrfinderplus_genes 시트는 그것이
# 되므로 Table S1 의 분류와 이어 붙여 볼 수 있는데, 기능 범주와 product 쪽에는
# 그 길이 없었다. genome_id 를 남기면 같은 방식으로 쓸 수 있다.
#
# **요소 안 CDS 만 담는다.** 유전체 전체로 넓히면 CDS 487 만 개가 되어 엑셀 한 시트
# 한계(약 104 만 행)를 넘는다. 요소 안은 17.8 만 개라 들어간다. 요소 밖까지 필요하면
# 엑셀이 아니라 별도 압축 파일로 내야 한다.
#
# 기능 범주의 유전체 단위 표는 새로 만들지 않는다. cargo_cds_counts.tsv 가 이미
# genome_id x membership x cargo_class 로 들어 있고(이 스크립트의 입력이다),
# 150_collect_submission.R 이 그 파일을 그대로 시트로 싣는다.
f5 <- file.path(OUT, sprintf("cargo_step2_products_by_genome%s.tsv", if (is.na(TAG)) "" else paste0("_", TAG)))
if (!"genome_id" %in% names(inside))
  stop("inside 에 genome_id 가 없다. cargo_step1_membership.R 의 출력 열을 확인한다")
prod_gid <- inside[, .(n = .N), by = .(genome_id, membership, cargo_class, product)]
setorder(prod_gid, genome_id, membership, cargo_class, -n, product)
cat(sprintf("products by genome: %d rows, %d genomes (엑셀 한 시트 한계 1,048,576)\n",
            nrow(prod_gid), uniqueN(prod_gid$genome_id)))
if (nrow(prod_gid) > 1000000)
  cat("*** 행이 엑셀 한계에 가깝다. 시트로 싣기 전에 줄일 기준을 정한다 ***\n")
setorder(all_prod, membership, cargo_class, -n, product)
cat(sprintf("\nproducts by class, full list: %d rows, %d distinct product strings\n",
            nrow(all_prod), uniqueN(all_prod$product)))

top <- inside[, .(n = .N), by = .(membership, cargo_class, product)]
setorder(top, membership, cargo_class, -n)
top <- top[, head(.SD, 15), by = .(membership, cargo_class)]
fwrite(res[, .(element, cargo_class = comparison, k_strata,
               inside_gene, inside_cds, outside_gene, outside_cds,
               in_pct, out_pct, OR, lo, hi, p, p_adj)], f1, sep = "\t")
fwrite(adf_named, f2, sep = "\t")
fwrite(top, f3, sep = "\t")
fwrite(all_prod, f4, sep = "\t")
fwrite(prod_gid, f5, sep = "\t")
cat(sprintf("\nwritten:\n  %s\n  %s\n  %s\n  %s\n  %s\n", f1, f2, f3, f4, f5))
