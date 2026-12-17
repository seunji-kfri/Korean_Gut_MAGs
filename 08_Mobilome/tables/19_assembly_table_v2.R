#!/usr/bin/env Rscript
# 19_assembly_table_v2.R
#
# Fig1b: the same 204 subjects assembled three ways, compared on one table.
#
# Replaces 18_assembly_table_204.R, which read the 2025 dereplication runs. Those
# were built on CheckM1 quality scores, and the hybrid catalogue has since been
# rebuilt with CheckM2. Comparing a CheckM2 hybrid column against CheckM1
# long-only and short-only columns would put the difference between the two
# quality tools inside the comparison between assembly strategies.
#
# What changed
#   - all three strategies now read the CheckM2 dereplication runs under
#     catalog_checkm2_204/
#   - completeness and contamination come from CheckM2 for all three. bin_summary
#     keeps its CheckM1 values in those columns, so they are overwritten rather
#     than trusted
#   - the representative of each 99% cluster is taken from Wdb.csv, which is what
#     dRep actually chose. the old script reconstructed it from a
#     greedy_representative column that the new runs do not have
#   - rRNA and tRNA columns are reused from bin_summary unchanged. those come
#     from barrnap and tRNAscan on the bins and do not depend on which quality
#     tool was used
#
# usage: Rscript 19_assembly_table_v2.R

suppressPackageStartupMessages(library(data.table))

BASE <- path.expand("~/Analysis/CRISPRome")
INP  <- file.path(BASE, "inputs")
OUT  <- file.path(BASE, "catalog_rebuild")
CAT  <- "/kcgmSTO/userdata/MAGs_bigliver/catalog_checkm2_204"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
hr  <- function(t) cat("\n===== ", t, " =====\n", sep = "")

norm_id <- function(x) sub("\\.(fa|fna|fasta)(\\.gz)?$", "", basename(as.character(x)),
                           ignore.case = TRUE)

meta <- fread(file.path(INP, "sample_meta.csv"))
setnames(meta, names(meta)[1], "sample_id")
ids  <- as.character(meta$sample_id)
excl <- trimws(readLines(file.path(BASE, "excluded_20_pooled.txt")))
excl <- excl[nzchar(excl)]
keep_ids <- setdiff(ids, excl)
say("분석 코호트 %d명", length(keep_ids))

# a bin id normally starts with its sample id, but bin_summary is trusted first
# and this is only the fallback
g2s <- function(v) {
  v <- as.character(v); out <- rep(NA_character_, length(v))
  for (id in ids[order(-nchar(ids))]) {
    hit <- is.na(out) & startsWith(v, id)
    out[hit] <- id
  }
  out
}
msd <- function(x, d = 2, sc = 1) sprintf(paste0("%.", d, "f +/- %.", d, "f"),
                                          mean(x / sc, na.rm = TRUE),
                                          sd(x / sc, na.rm = TRUE))

# where each strategy's dereplication lives. hybrid used a different directory
# name because it was run first.
DIRS <- list(
  hybrid = list(d95 = file.path(CAT, "drep_95_checkm2_204"),
                d99 = file.path(CAT, "drep_99_checkm2_204"),
                bs  = file.path(INP, "bin_summary_HaLD_hybrid.txt"),
                cm  = file.path(INP, "checkm2_quality_204.csv")),
  long   = list(d95 = file.path(CAT, "drep_95_checkm2_long"),
                d99 = file.path(CAT, "drep_99_checkm2_long"),
                bs  = file.path(INP, "bin_summary_HaLD_long.txt"),
                cm  = file.path(BASE, "checkm2_longshort/checkm2_quality_long.tsv")),
  short  = list(d95 = file.path(CAT, "drep_95_checkm2_short"),
                d99 = file.path(CAT, "drep_99_checkm2_short"),
                bs  = file.path(INP, "bin_summary_HaLD_short.txt"),
                cm  = file.path(BASE, "checkm2_longshort/checkm2_quality_short.tsv")))

cover <- list()

compute <- function(method) {
  p <- DIRS[[method]]
  for (f in c(file.path(p$d95, "data_tables/Cdb.csv"),
              file.path(p$d99, "data_tables/Cdb.csv"),
              file.path(p$d99, "data_tables/Wdb.csv"), p$bs, p$cm)) {
    if (!file.exists(f)) {
      stop(sprintf("[%s] 없음: %s", method, f))
    }
  }

  c95 <- fread(file.path(p$d95, "data_tables/Cdb.csv"))
  c99 <- fread(file.path(p$d99, "data_tables/Cdb.csv"))
  w99 <- fread(file.path(p$d99, "data_tables/Wdb.csv"))
  c95[, gid := norm_id(genome)]
  c99[, gid := norm_id(genome)]
  setnames(c95, "secondary_cluster", "cl95")
  setnames(c99, "secondary_cluster", "cl99")

  bs <- fread(p$bs, check.names = TRUE)
  bs[, gid := norm_id(bin_id)]
  bs[, sample_id := as.character(sample_id)]

  # bin_summary carries CheckM1 completeness and contamination. every column that
  # depends on them is recomputed from CheckM2 below, so the originals are
  # dropped here rather than left to be picked up by accident.
  cm <- fread(p$cm)
  cnm <- names(cm)
  idc <- intersect(c("Name", "bin_id", "genome"), cnm)[1]
  cpc <- intersect(c("Completeness", "comp", "completeness"), cnm)[1]
  ctc <- intersect(c("Contamination", "cont", "contamination"), cnm)[1]
  cm2 <- data.table(gid = norm_id(cm[[idc]]),
                    completeness = as.numeric(cm[[cpc]]),
                    contamination = as.numeric(cm[[ctc]]))
  bs[, c("completeness", "contamination") := NULL]
  bs <- merge(bs, cm2, by = "gid", all.x = TRUE)
  say("  [%s] CheckM2 값 병합: %d / %d", method,
      bs[!is.na(completeness), .N], nrow(bs))
  bs[, QS := completeness - 5 * contamination]

  gmap <- bs[, .(gid, sample_id)]
  c99 <- merge(c99, gmap, by = "gid", all.x = TRUE)
  c95 <- merge(c95, gmap, by = "gid", all.x = TRUE)
  c99[is.na(sample_id), sample_id := g2s(gid)]
  c95[is.na(sample_id), sample_id := g2s(gid)]

  bad <- c99[is.na(sample_id) | grepl("^merge", sample_id, ignore.case = TRUE) |
             !sample_id %in% ids]
  if (nrow(bad) > 0) {
    say("  [%s] 제외한 비정상 항목 %d개", method, nrow(bad))
  }
  c99 <- c99[sample_id %in% keep_ids]
  c95 <- c95[sample_id %in% keep_ids]

  n_have <- uniqueN(c99$sample_id)
  cover[[method]] <<- n_have
  say("  [%s] 포함 샘플 %d명 / 204", method, n_have)

  # the representative of each 99% cluster is dRep's own choice, read from Wdb
  reps <- data.table(rep = norm_id(w99$genome), cl99 = as.character(w99$cluster))
  reps <- reps[rep %in% c99$gid]
  reps <- merge(reps, c95[, .(gid, cl95)], by.x = "rep", by.y = "gid", all.x = TRUE)
  b <- merge(reps, bs, by.x = "rep", by.y = "gid", all.x = TRUE)
  say("  [%s] 균주 대표 %d, 종 클러스터 %d", method, nrow(b), uniqueN(c95$cl95))

  n_sp     <- uniqueN(c95$cl95)
  per_samp <- b[, .N, by = sample_id]$N
  strains  <- b[!is.na(cl95), .N, by = cl95]$N
  hq     <- b[completeness >= 90 & contamination <= 5, .N]
  mq     <- b[!(completeness >= 90 & contamination <= 5) &
              completeness >= 50 & contamination < 10]
  strict <- b[completeness >= 90 & contamination <= 5 &
              X5S >= 1 & X16S >= 1 & X23S >= 1 & tRNA_type >= 18, .N]

  data.table(
    metric = c("Total MAGs (99% ANI)", "Species clusters (95% ANI)",
               "Mean MAGs per sample", "Range of MAGs per sample",
               "Median strains per species", "% species with >=2 strains",
               "Max strains in one species",
               "Genome size (Mbp)", "N50 (kb)", "Number of contigs", "Largest contig (kb)",
               "Completeness (%)", "Contamination (%)", "Quality score (QS)",
               "High-quality (HQ)", "Medium-quality (QS > 75)", "Medium-quality (QS <= 75)",
               "MIMAG strict HQ",
               "MAGs with 5S rRNA gene", "MAGs with 16S rRNA gene", "MAGs with 23S rRNA gene",
               "16S rRNA copies per MAG", "tRNA count per MAG", "MAGs with >=18 tRNA types"),
    value = c(
      format(nrow(b), big.mark = ","), format(n_sp, big.mark = ","),
      msd(per_samp, 1), sprintf("%d - %d", min(per_samp), max(per_samp)),
      as.character(median(strains)), sprintf("%.1f%%", 100 * mean(strains >= 2)),
      as.character(max(strains)),
      msd(b$size, 2, 1e6), msd(b$N50, 1, 1e3), msd(b$count, 1), msd(b$max, 1, 1e3),
      msd(b$completeness, 2), msd(b$contamination, 2), msd(b$QS, 2),
      format(hq, big.mark = ","), format(mq[QS > 75, .N], big.mark = ","),
      format(mq[QS <= 75 & QS > 50, .N], big.mark = ","), format(strict, big.mark = ","),
      format(b[X5S >= 1, .N], big.mark = ","), format(b[X16S >= 1, .N], big.mark = ","),
      format(b[X23S >= 1, .N], big.mark = ","),
      msd(b$X16S, 2), msd(b$trna, 1), format(b[tRNA_type >= 18, .N], big.mark = ",")))
}

hr("조립 방식별 카탈로그 (204명, CheckM2 기준)")
tab <- Reduce(function(a, b) merge(a, b, by = "metric", sort = FALSE),
  list(compute("hybrid")[, .(metric, hybrid = value)],
       compute("long")[,   .(metric, long_only = value)],
       compute("short")[,  .(metric, short_only = value)]))
cat("\n"); print(tab, nrows = 30)
fwrite(tab, file.path(OUT, "assembly_table_204.csv"))

hr("확인")
say("dRep 로그의 대표 수와 대조할 것")
say("  hybrid 95%% 1410 / 99%% 9999")
say("  long   95%% 1091 / 99%%  7747")
say("  short  95%% 1265 / 99%%  8092")
say("")
say("위 값보다 작게 나오면 204명 필터에서 빠진 것이다. 각주에 적을 것")
for (m in names(cover)) {
  say("  %-6s : 204명 중 %d명 포함", m, cover[[m]])
}
say("\n출력: %s", file.path(OUT, "assembly_table_204.csv"))
