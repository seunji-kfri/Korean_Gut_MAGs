#!/usr/bin/env Rscript
# 63_checkm2_validate.R
#
# Validates a CheckM2 quality table before it is used for anything.
#
# The check that matters is the correlation of completeness with genome size and
# with coding sequence count. A correctly assigned table gives about 0.5; the
# table that was handed to dRep gave 0.20, which is how the identifier
# misassignment was found. Running this before the table is used is the whole
# point of the script.
#
# usage: Rscript 63_checkm2_validate.R <quality_report.tsv>

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("usage: Rscript 63_checkm2_validate.R <quality_report.tsv>")
}
QF   <- args[1]
BASE <- path.expand("~/Analysis/CRISPRome")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

q <- fread(QF)
say("파일: %s", QF)
say("컬럼: %s", paste(names(q), collapse = ", "))
setnames(q, gsub("[^A-Za-z0-9_]", "_", names(q)))
nm <- names(q)[tolower(names(q)) %in% c("name", "genome", "bin_id")][1]
cc <- names(q)[tolower(names(q)) == "completeness"][1]
ct <- names(q)[tolower(names(q)) == "contamination"][1]
if (any(is.na(c(nm, cc, ct)))) {
  stop("필요한 컬럼을 찾지 못했다: Name / Completeness / Contamination")
}
d <- q[, .(bin_id = as.character(get(nm)),
           comp = as.numeric(get(cc)), cont = as.numeric(get(ct)))]
d[, bin_id := sub("[.]fna$", "", bin_id)]
say("유전체 %d개", nrow(d))
say("중복 식별자: %d", sum(duplicated(d$bin_id)))

## --------------------------------------------------------- 1. 배정 검증 ----
hr("1. 식별자 배정 검증 (가장 중요)")
bs <- fread(file.path(BASE, "inputs/bin_summary_HaLD_hybrid.txt"))
bs[, bin_id := as.character(bin_id)]
pk <- file.path(BASE, "inputs/prokka_mge_counts.tsv")
m <- merge(d, bs[, .(bin_id, size, N50, count)], by = "bin_id")
has_pk <- file.exists(pk)
if (has_pk) {
  p <- fread(pk)
  p[, bin_id := as.character(bin_id)]
  m <- merge(m, p[, .(bin_id, n_cds)], by = "bin_id", all.x = TRUE)
}
say("대조 가능한 유전체 %d개", nrow(m))

r_size <- cor(m$comp, m$size, method = "spearman")
say("completeness 대 유전체 크기: rho %+.3f  (0.5 이상이어야 한다)", r_size)
ok <- r_size >= 0.5
if (has_pk) {
  r_cds <- cor(m$comp, m$n_cds, method = "spearman", use = "complete.obs")
  say("completeness 대 CDS 수      : rho %+.3f  (0.4 이상이어야 한다)", r_cds)
  ok <- ok && r_cds >= 0.4
}
if (ok) {
  say("\n통과. 식별자 배정에 문제가 없다.")
}
if (!ok) {
  say("\n실패. 배정이 어긋났을 수 있다. 파일명과 출력 Name 컬럼을 대조할 것.")
}

## ------------------------------------------------ 2. 이전 표들과의 대조 ----
hr("2. 이전 품질표와의 대조")
say("bin_summary (CheckM 1.0.18 로그 파싱)")
b <- merge(d, bs[, .(bin_id, b_comp = completeness, b_cont = contamination)], by = "bin_id")
say("  completeness 상관 %.3f | 중앙값 %.1f 대 %.1f",
    cor(b$comp, b$b_comp), median(b$comp), median(b$b_comp))
say("  contamination 상관 %.3f | 중앙값 %.2f 대 %.2f",
    cor(b$cont, b$b_cont), median(b$cont), median(b$b_cont))

gi <- file.path(BASE, "inputs/genomeInformation_bigliver.csv")
if (file.exists(gi)) {
  g <- fread(gi)
  g[, bin_id := sub("[.]fna$", "", genome)]
  gm <- merge(d, g[, .(bin_id, g_comp = completeness, g_cont = contamination)], by = "bin_id")
  say("genomeInformation (dRep 에 넘긴 표, 배정 오류)")
  say("  completeness 상관 %.3f | contamination 상관 %.3f",
      cor(gm$comp, gm$g_comp), cor(gm$cont, gm$g_cont))
  say("  상관이 bin_summary 쪽에서 높으면 그 표가 상대적으로 옳았다는 뜻이다")
}

## ------------------------------------------------------- 3. 품질 분포 ----
hr("3. 새 품질 분포")
d[, tier := fifelse(comp >= 90 & cont <= 5, "HQ",
             fifelse(comp >= 50 & cont <= 10, "MQ", "below MIMAG"))]
print(d[, .N, by = tier][order(-N)])
say("completeness 중앙값 %.1f (사분위 %.1f - %.1f)",
    median(d$comp), quantile(d$comp, .25), quantile(d$comp, .75))
say("contamination 중앙값 %.2f (사분위 %.2f - %.2f)",
    median(d$cont), quantile(d$cont, .25), quantile(d$cont, .75))
say("")
say("dRep 필터 통과 예상 (comp>=50, cont<=10): %d / %d",
    d[comp >= 50 & cont <= 10, .N], nrow(d))

## ------------------------------------------- 4. dRep 입력 파일 생성 ----
hr("4. dRep 입력 파일")
gi_out <- file.path(BASE, "inputs/genomeInfo_checkm2_204.csv")
out <- d[, .(genome = paste0(bin_id, ".fna"), completeness = comp,
             contamination = cont)]
fwrite(out, gi_out)
say("저장: %s (%d행)", gi_out, nrow(out))
say("")
say("dRep 실행 예시")
say("  dRep dereplicate -p 40 -g genomes.lst -l 50000 -comp 50 -con 10 \\")
say("    --genomeInfo %s \\", basename(gi_out))
say("    --S_algorithm skani -pa 0.9 -sa 0.95 -nc 0.3 \\")
say("    --greedy_secondary_clustering --run_tertiary_clustering <workdir>")

fwrite(d, file.path(BASE, "inputs/checkm2_quality_204.csv"))
say("\n저장: inputs/checkm2_quality_204.csv")
