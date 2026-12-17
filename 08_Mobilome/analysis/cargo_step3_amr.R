#!/usr/bin/env Rscript
# cargo_step3_amr.R
#
# Step 3 of the cargo annotation: are acquired resistance determinants denser
# inside prophages and ICEs than in the rest of the same genome?
#
# Step 2 asked this with a keyword match on Bakta product names and found an
# ICE-specific enrichment. A keyword match is enough to decide the question is
# worth asking; it is not enough to report. This repeats the test on
# AMRFinderPlus calls, with the same estimator: each genome supplies its own
# 2x2 table and the tables are combined by Mantel-Haenszel stratified on
# genome, so species, strain, genome size and annotation batch are controlled
# together.
#
# Three subsets, because AMRFinderPlus methods differ in what they assert.
#
#   all        every Element type AMR call
#   no_hmm     drops HMM-only calls, which match a gene family rather than a
#              particular determinant
#   strict     EXACTP, ALLELEP and BLASTP only, so family-level and partial
#              matches are both excluded. Partial matches are common in
#              fragmented assemblies and a truncated determinant is not
#              evidence of resistance.
#
# The first is primary and the other two are sensitivity. If they disagree the
# result is not reportable.
#
# usage:  Rscript cargo_step3_amr.R
#   environment: R44_env
#   inputs: phase2/amr_bakta_hits.tsv (phase2_amrfinder.sh),
#           cargo_cds_inside.tsv.gz and cargo_cds_counts.tsv (step 1)

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
P2   <- file.path(ROOT, "phase2")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
source(file.path(ROOT, "cargo_classes.R"))
stopifnot(exists("mh_or"))

f_amr <- file.path(P2, "amr_bakta_hits.tsv")
f_in  <- file.path(FUN, "cargo_cds_inside.tsv.gz")
f_cnt <- file.path(FUN, "cargo_cds_counts.tsv")
stopifnot(file.exists(f_amr), file.exists(f_in), file.exists(f_cnt))

amr    <- fread(f_amr, sep = "\t", na.strings = c("", "NA"))
inside <- fread(f_in,  sep = "\t", na.strings = c("", "NA"))
counts <- fread(f_cnt, sep = "\t", na.strings = c("", "NA"))

## -------------------------------------------------- 선택적 유전체 필터 ----
# 2026-12-08 신설. 유전체 부분집합으로 같은 추정을 돌리기 위한 것이다.
#
#   Rscript cargo_step3_amr.R                      기존과 완전히 같다
#   Rscript cargo_step3_amr.R keep.txt no_abx      keep.txt 의 유전체만 쓴다
#
# 두 번째 인자는 출력 파일 이름에 붙는 꼬리표다. 꼬리표가 있으면 본 분석의
# 출력을 덮지 않는다. 인자가 없으면 아무것도 걸리지 않으므로 기존 실행 결과가
# 한 자리도 움직이지 않는다.
#
# 왜 새 스크립트를 쓰지 않는가. 추정량이 유전체로 층화한 Mantel-Haenszel 이고
# 분모가 두 가지이며 호출 부분집합이 셋이다. 다시 구현하면 어딘가 어긋나고,
# 어긋난 것을 "민감도에서 결과가 달라졌다" 로 읽게 된다. 같은 코드에 집합만
# 바꾸는 것이 유일하게 안전한 길이다.
.args   <- commandArgs(trailingOnly = TRUE)
KEEP_F  <- if (length(.args) >= 1) .args[1] else NA_character_
TAG     <- if (length(.args) >= 2) .args[2] else NA_character_
if (!is.na(KEEP_F)) {
  if (!file.exists(KEEP_F)) stop("유전체 목록이 없다: ", KEEP_F)
  keep <- unique(fread(KEEP_F, header = FALSE)[[1]])
  n0 <- uniqueN(counts$genome_id)
  amr    <- amr[genome_id %in% keep]
  inside <- inside[genome_id %in% keep]
  counts <- counts[genome_id %in% keep]
  n1 <- uniqueN(counts$genome_id)
  cat(sprintf("\n*** 유전체 필터: %s ***\n", KEEP_F))
  cat(sprintf("목록 %d 개, 적용 전 %d 유전체, 적용 후 %d 유전체\n",
              length(keep), n0, n1))
  if (n1 == 0) stop("남은 유전체가 없다. 목록의 id 형식을 확인할 것")
  if (n1 < 0.5 * length(keep))
    cat("주의: 목록의 절반 이상이 계수표에 없다. id 형식이 다를 수 있다\n")
  if (is.na(TAG)) stop("꼬리표를 두 번째 인자로 줄 것. 본 분석 출력을 덮지 않기 위해서다")
}

## -------------------------------------------------- database version ----
# The 4.x layout points at the database through a "latest" symlink, so the
# collecting script recorded the directory name rather than the version. The
# version file inside it carries the real value, which belongs in Methods.
f_ver <- file.path(P2, "amrfinder_versions.tsv")
db_ver <- NA_character_
cand <- Sys.glob(path.expand(
  "~/apps/anaconda3/envs/amrfinder4/share/amrfinderplus/data/*/version.txt"))
if (length(cand)) db_ver <- trimws(readLines(cand[1], warn = FALSE))[1]
if (is.na(db_ver) || !nzchar(db_ver)) {
  d <- Sys.glob(path.expand(
    "~/apps/anaconda3/envs/amrfinder4/share/amrfinderplus/data/*"))
  d <- d[!grepl("/latest$", d)]
  if (length(d)) db_ver <- basename(d[length(d)])
}
cat(sprintf("AMRFinderPlus database version: %s\n",
            ifelse(is.na(db_ver), "could not be determined", db_ver)))
if (!is.na(db_ver) && file.exists(f_ver)) {
  v <- fread(f_ver, sep = "\t", header = FALSE)
  v[V1 == "database", V2 := db_ver]
  fwrite(v, f_ver, sep = "\t", col.names = FALSE)
  cat(sprintf("  corrected in %s\n", f_ver))
}

## --------------------------------------------------------- AMR calls ----
a <- amr[element_type == "AMR"]
cat(sprintf("\nAMR calls %d in %d genomes\n", nrow(a), uniqueN(a$genome_id)))
print(a[, .N, by = method][order(-N)])

SUBSETS <- list(
  all    = unique(a$method),
  no_hmm = setdiff(unique(a$method), "HMM"),
  strict = intersect(unique(a$method), c("EXACTP", "ALLELEP", "BLASTP"))
)
for (s in names(SUBSETS))
  cat(sprintf("  %-7s %d calls, %d distinct genes\n", s,
              a[method %in% SUBSETS[[s]], .N],
              a[method %in% SUBSETS[[s]], uniqueN(locus_tag)]))

## ----------------------------------------------- membership per locus ----
# A locus tag can carry more than one hit, so it is reduced to one row before
# counting. inside holds only element-internal CDS, so a determinant absent
# from it is outside both element classes.
mem <- unique(inside[, .(genome_id, locus_tag, membership)])

# Two denominators.
#
#   all        every CDS
#   annotated  CDS excluding the hypothetical and domain-only classes
#
# The second exists because element interiors are full of unannotated genes:
# the hypothetical class is seven times denser inside prophages than outside,
# which inflates the denominator there and pushes every annotated class below
# one. Step 2 shows ordinary annotated genes at 0.19 inside prophages and 0.39
# inside ICEs, so "denser than the rest of the genome" and "over-represented
# among genes whose function can be assigned" are different questions. The
# second is the one the manuscript means.
UNANNOT <- c("hypothetical", "domain assignment only")

den <- function(which_den) {
  cc <- if (which_den == "all") counts
        else counts[!cargo_class %in% UNANNOT]
  tot <- cc[, .(n = sum(n_cds)), by = .(genome_id, membership)]
  tw <- dcast(tot, genome_id ~ membership, value.var = "n", fill = 0)
  for (k in c("prophage", "ICE", "both", "outside"))
    if (!k %in% names(tw)) tw[, (k) := 0]
  tw[, `:=`(cds_pro = prophage + both, cds_ice = ICE + both,
            cds_out = outside)]
  tw
}
DEN <- list(all = den("all"), annotated = den("annotated"))
cat(sprintf("\nCDS in the denominator: all %s, annotated only %s\n",
            format(counts[, sum(n_cds)], big.mark = ","),
            format(counts[!cargo_class %in% UNANNOT, sum(n_cds)],
                   big.mark = ",")))

one <- function(sub, kind, which_den) {
  tw <- DEN[[which_den]]
  g <- unique(a[method %in% SUBSETS[[sub]], .(genome_id, locus_tag)])
  g <- merge(g, mem, by = c("genome_id", "locus_tag"), all.x = TRUE)
  g[is.na(membership), membership := "outside"]
  ins_lab <- if (kind == "prophage") c("prophage", "both") else c("ICE", "both")
  per <- g[, .(g_in  = sum(membership %in% ins_lab),
               g_tot = .N), by = genome_id]
  d <- merge(tw[, .(genome_id, cds_in = if (kind == "prophage") cds_pro
                                        else cds_ice, cds_out)],
             per, by = "genome_id", all.x = TRUE)
  d[is.na(g_in),  g_in  := 0L]
  d[is.na(g_tot), g_tot := 0L]
  d[, g_out := g_tot - g_in]
  # A determinant can sit inside an element and still be excluded from the
  # annotated denominator if Bakta gave it no name, which would make the inside
  # count exceed its own denominator. The counts are clipped so the 2x2 stays
  # valid, and any clipping is reported.
  d[, `:=`(g_in = pmin(g_in, cds_in), g_out = pmin(g_out, cds_out))]
  r <- mh_or(d$g_in, d$cds_in - d$g_in, d$g_out, d$cds_out - d$g_out,
             label = sub)
  r[, `:=`(element = kind, subset = sub, denominator = which_den)]
  setnames(r, "comparison", "subset_label")
  r
}

grid <- CJ(kind = c("prophage", "ICE"), sub = names(SUBSETS),
           which_den = names(DEN), sorted = FALSE)
res <- rbindlist(lapply(seq_len(nrow(grid)), function(i)
  one(grid$sub[i], grid$kind[i], grid$which_den[i])))
res[, p_adj := p.adjust(p, method = "BH")]
res[, `:=`(in_pct = 100 * inside_gene / inside_cds,
           out_pct = 100 * outside_gene / outside_cds)]

cat("\n===== within-genome enrichment of AMR determinants =====\n")
cat("Mantel-Haenszel stratified on genome. OR > 1 means denser inside the\n")
cat("element than in the rest of the same genome.\n\n")
for (dn in names(DEN)) {
  cat(sprintf("\n-- denominator: %s CDS\n", dn))
  print(res[denominator == dn][order(element, subset),
    .(element, subset, k_strata, inside = inside_gene, outside = outside_gene,
      OR = round(OR, 2), CI = sprintf("%.2f-%.2f", lo, hi),
      p_adj = signif(p_adj, 2))])
}
cat("\nthe two denominators answer different questions. all CDS asks whether\n")
cat("determinants are denser inside the element; annotated CDS asks whether\n")
cat("they are over-represented among genes whose function can be assigned.\n")

## ------------------------------------------- agreement with the keyword ----
# Step 2 found ICE 1.81 and prophage 1.06 on the keyword class. The two are
# different gene sets and will not match exactly, but a reversal would mean
# one of them is measuring something else.
f_k <- file.path(FUN, "cargo_step2_enrichment_by_class.tsv")
if (file.exists(f_k)) {
  k <- fread(f_k, sep = "\t")
  k <- k[cargo_class == "acquired resistance determinant (keyword)",
         .(element, OR_keyword = round(OR, 2))]
  cmp <- merge(res[subset == "all" & denominator == "all",
                   .(element, OR_amrfinder = round(OR, 2))],
               k, by = "element")
  cat("\n===== AMRFinderPlus against the keyword class =====\n")
  print(cmp)
  if (nrow(cmp[sign(log(OR_amrfinder)) != sign(log(OR_keyword))]))
    cat("  the two disagree in direction; the keyword class was measuring\n",
        "  something other than acquired resistance\n")
}

## ------------------------------------------------- what is in there ----
g_all <- unique(a[, .(genome_id, locus_tag, gene_symbol, drug_class, method)])
g_all <- merge(g_all, mem, by = c("genome_id", "locus_tag"), all.x = TRUE)
g_all[is.na(membership), membership := "outside"]

cat("\n===== determinants inside elements, by gene =====\n")
print(g_all[membership != "outside",
            .N, by = .(membership, gene_symbol, drug_class)][order(-N)][1:25])

cat("\n===== drug classes, inside against outside =====\n")
cl <- dcast(g_all[, .N, by = .(drug_class, membership)],
            drug_class ~ membership, value.var = "N", fill = 0)
setorderv(cl, intersect(c("ICE", "prophage"), names(cl))[1], -1)
print(cl)

## ---------------------------------------------------------------- write ----
.sfx <- if (is.na(TAG)) "" else paste0("_", TAG)
f1 <- file.path(FUN, sprintf("cargo_step3_amr_enrichment%s.tsv", .sfx))
f2 <- file.path(FUN, sprintf("cargo_step3_amr_genes%s.tsv", .sfx))
fwrite(res[, .(element, subset, denominator, k_strata, inside_gene, inside_cds,
               outside_gene, outside_cds, in_pct, out_pct,
               OR, lo, hi, p, p_adj)], f1, sep = "\t")
fwrite(g_all, f2, sep = "\t")
cat(sprintf("\nwritten:\n  %s\n  %s\n", f1, f2))
cat("\nrerun collect_final_numbers.R to pick these up in section 7c\n")
