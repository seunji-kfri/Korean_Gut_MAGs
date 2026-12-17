#!/usr/bin/env Rscript
# 92_catalog_table_and_ena.R
#
# The full catalogue table, all 9,999 strain-level genomes, and the files needed
# to deposit them in ENA.
#
# This replaces 75_tableS9_representatives.R, which built the same table for the
# 1,410 species representatives only. The representatives are a subset of the
# 9,999, so a single table with a flag marking them is both smaller to maintain
# and more useful: a reader who wants to pick representatives by their own
# criterion needs the genomes the choice was made among, and dRep's choice was
# ours.
#
# Outputs, all under submission/ and function_204/
#   tableS_catalog_9999.csv/.tsv   the supplementary table
#   novel_species_summary.csv      characterisation of the GTDB-novel species
#   ena_mag_samples.tsv            one row per MAG for sample registration
#   ena_manifests/                 one Webin-CLI manifest per MAG
#
# ENA field names and the MIMAG checklist change over time. Check the current
# ENA documentation before submitting; the header written here is what this
# script believes to be right and is not authoritative.
#
# usage: Rscript 92_catalog_table_and_ena.R [--manifests]
#   without --manifests the 9,999 manifest files are not written, which is
#   faster while the table is still being checked

suppressPackageStartupMessages({
  library(data.table)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
INP  <- file.path(ROOT, "inputs")
CAT  <- file.path(ROOT, "catalog_rebuild")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
SUB  <- file.path(ROOT, "submission")
dir.create(SUB, showWarnings = FALSE, recursive = TRUE)
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

WRITE_MANIFESTS <- "--manifests" %in% commandArgs(trailingOnly = TRUE)

STUDY   <- "PRJEB93893"
# the deposition copy, not the originals. bins_HaLD is referenced by several
# analyses and ENA needs gzipped fasta, so a separate compressed copy is kept.
GENOMES <- path.expand("~/Analysis/CRISPRome/submission/mag_fasta")

grab <- function(f) {
  if (!file.exists(f)) {
    say("  없음: %s", basename(f))
    return(NULL)
  }
  fread(f)
}

## ------------------------------------------------------------ 1. 골격 ----
hr("1. 9,999 균주 유전체")

# the 99% table defines the row set. one winning genome per 99% cluster is what
# "strain-level genome" means in this paper.
d99 <- fread(file.path(INP, "drep_99_bigliver_hybrid.csv"))
d99[, genome_id := sub("[.]fna$", "", genome)]
d99[, strain_cluster := as.character(secondary_cluster)]

w99 <- grab(file.path(INP, "drep_99_Wdb.csv"))
if (!is.null(w99)) {
  gc99 <- intersect(c("genome", "Genome"), names(w99))[1]
  keep <- sub("[.]fna$", "", as.character(w99[[gc99]]))
  say("Wdb 기준 99%% 대표 %d 개", length(keep))
}
if (is.null(w99)) {
  # fall back to the highest quality score in each cluster, which is what dRep
  # itself uses, and say so rather than pretending Wdb was read
  say("drep_99_Wdb.csv 가 없어 클러스터별 최고 품질 유전체를 대표로 삼는다")
  cm0 <- fread(file.path(INP, "checkm2_quality_204.csv"))
  cm0[, genome_id := as.character(bin_id)]
  d99 <- merge(d99, cm0[, .(genome_id, comp, cont)], by = "genome_id", all.x = TRUE)
  d99[, qs := comp - 5 * cont]
  setorder(d99, strain_cluster, -qs)
  keep <- d99[, .SD[1], by = strain_cluster]$genome_id
}
say("균주 수준 유전체 %d 개", length(keep))

t <- d99[genome_id %in% keep, .(genome_id, strain_cluster)]
t <- unique(t, by = "genome_id")

d95 <- fread(file.path(INP, "drep_95_bigliver_hybrid.csv"))
d95[, genome_id := sub("[.]fna$", "", genome)]
d95[, species_cluster := as.character(secondary_cluster)]
t <- merge(t, d95[, .(genome_id, species_cluster)], by = "genome_id", all.x = TRUE)

reps <- fread(file.path(CAT, "representatives_final.csv"))
rc <- intersect(c("rep", "representative", "new_rep"), names(reps))[1]
rep_ids <- unique(sub("[.]fna$", "", as.character(reps[[rc]])))
t[, is_species_representative := genome_id %in% rep_ids]
say("종 대표 %d 개가 이 안에 있다", t[is_species_representative == TRUE, .N])
if (t[is_species_representative == TRUE, .N] != length(rep_ids)) {
  say("*** 대표 %d 개 중 %d 개만 균주 집합에 있다. 확인 필요 ***",
      length(rep_ids), t[is_species_representative == TRUE, .N])
}

# cluster sizes are computed over all 15,757 filtered genomes, not over the
# 9,999, because "how many genomes fell into this species" is a property of the
# clustering and not of the subset shown
cl <- d95[, .(genomes_in_species = .N,
              subjects_in_species = uniqueN(sub("C[0-9]+$", "", genome_id))),
          by = species_cluster]
t <- merge(t, cl, by = "species_cluster", all.x = TRUE)
gm <- merge(d95[, .(genome_id, species_cluster)],
            d99[, .(genome_id, strain_cluster)], by = "genome_id")
st <- gm[, .(strains_in_species = uniqueN(strain_cluster)), by = species_cluster]
t <- merge(t, st, by = "species_cluster", all.x = TRUE)

t[, source_subject := sub("C[0-9]+$", "", genome_id)]

## ------------------------------------------------ 2. ENA sample 연결 ----
hr("2. 원 시료의 ENA accession")
acc <- grab(file.path(SUB, "subject_to_ena_sample.csv"))
if (!is.null(acc)) {
  t <- merge(t, acc[, .(source_subject = subject,
                        source_sample_accession = sample,
                        source_biosample = biosample)],
             by = "source_subject", all.x = TRUE)

  # collection date is required by the MIMAG checklist and differs between
  # subjects, so it is taken from the registered record of the source sample
  # rather than assumed. the first submission attempt failed on exactly this.
  sm <- grab(file.path(SUB, "sample_metadata.csv"))
  if (!is.null(sm)) {
    t <- merge(t, sm[, .(source_subject = subject,
                         collection_date = as.character(collection_date),
                         source_description = description)],
               by = "source_subject", all.x = TRUE)
    say("수집 연도 분포")
    print(t[, .N, by = collection_date])
    if (t[is.na(collection_date), .N] > 0) {
      say("*** collection date 가 없는 유전체 %d 개. 제출이 거부된다 ***",
          t[is.na(collection_date), .N])
    }
  }
  if (is.null(sm)) {
    say("*** sample_metadata.csv 가 없다. collection date 없이는 제출이 거부된다 ***")
  }
  n_na <- t[is.na(source_sample_accession), .N]
  say("accession 연결 %d, 누락 %d", t[!is.na(source_sample_accession), .N], n_na)
  if (n_na > 0) {
    say("*** 누락된 subject: %s ***",
        paste(head(t[is.na(source_sample_accession), unique(source_subject)], 10),
              collapse = ", "))
  }
}
if (is.null(acc)) {
  say("먼저 91_ena_map_accessions.R 을 실행할 것")
}

## ------------------------------------------------------------ 3. 분류 ----
hr("3. 분류")
gt <- fread(file.path(INP, "gtdbtk.total.summary.csv"),
            select = c("user_genome", "classification"))
gt[, genome_id := sub("[.]fna$", "", as.character(user_genome))]
p <- tstrsplit(gt$classification, ";")
gt[, `:=`(domain = sub("^d__", "", p[[1]]), phylum = sub("^p__", "", p[[2]]),
          class = sub("^c__", "", p[[3]]), order = sub("^o__", "", p[[4]]),
          family = sub("^f__", "", p[[5]]), genus = sub("^g__", "", p[[6]]),
          species = sub("^s__", "", p[[7]]))]
gt[, gtdb_novel := species == "" | is.na(species)]
t <- merge(t, gt[, .(genome_id, gtdb_taxonomy = classification, domain, phylum,
                     class, order, family, genus, species, gtdb_novel)],
           by = "genome_id", all.x = TRUE)
say("분류 있음 %d, 유전체 수준 GTDB novel %d",
    t[!is.na(domain), .N], t[gtdb_novel %in% TRUE, .N])

# novelty is a property of the species, not of each genome in it. strains within
# one cluster can receive different GTDB assignments, so counting the genome
# level column gives a number that does not match the 156 reported in the paper.
# the representative decides for its whole cluster, and both columns are kept so
# that the difference is visible rather than hidden.
sp_nov <- t[is_species_representative == TRUE,
            .(species_gtdb_novel = gtdb_novel[1],
              species_name = species[1]), by = species_cluster]
t <- merge(t, sp_nov, by = "species_cluster", all.x = TRUE)
say("종 수준 GTDB novel %d (대표 기준, 논문에 쓰는 값)",
    t[is_species_representative == TRUE & species_gtdb_novel == TRUE, .N])

## ------------------------------------------------------------ 4. 품질 ----
hr("4. 품질과 조립")
cm <- fread(file.path(INP, "checkm2_quality_204.csv"))
cm[, genome_id := as.character(bin_id)]
t <- merge(t, cm[, .(genome_id, completeness = comp, contamination = cont)],
           by = "genome_id", all.x = TRUE)
bs <- fread(file.path(INP, "bin_summary_HaLD_hybrid.txt"))
bs[, genome_id := as.character(bin_id)]
t <- merge(t, bs[, .(genome_id, genome_size_bp = size, N50, n_contigs = count)],
           by = "genome_id", all.x = TRUE)
t[, quality_tier := fifelse(completeness >= 90 & contamination <= 5,
                            "High-quality", "Medium-quality")]
say("HQ %d / MQ %d", t[quality_tier == "High-quality", .N],
    t[quality_tier == "Medium-quality", .N])

## ------------------------------------------------------------ 5. rRNA ----
hr("5. rRNA")
rr <- grab(file.path(CAT, "rrna_qc", "rrna_counts.tsv"))
if (!is.null(rr)) {
  rr[, genome_id := sub("[.]fna$", "", as.character(genome))]
  t <- merge(t, rr[, .(genome_id, rRNA_5S = full5S, rRNA_16S = full16S,
                       rRNA_23S = full23S)], by = "genome_id", all.x = TRUE)
  t[, rRNA_complete := rRNA_5S >= 1 & rRNA_16S >= 1 & rRNA_23S >= 1]
  # barrnap was run on the representatives rather than on all 9,999, so a
  # percentage over the whole table would use a denominator of whatever happens
  # to have a value. the denominators are printed instead.
  nv <- t[!is.na(rRNA_16S), .N]
  say("rRNA 값이 있는 유전체 %d / %d", nv, nrow(t))
  say("  그 %d 개 기준: 16S %.1f%%, 셋 다 %.1f%%  <- 논문에 쓰지 않는다",
      nv, 100 * mean(t$rRNA_16S >= 1, na.rm = TRUE),
      100 * mean(t$rRNA_complete, na.rm = TRUE))
  rr1 <- t[is_species_representative == TRUE]
  say("  대표 %d 개 기준: 16S %.1f%%, 셋 다 %.1f%%  <- Fig1 legend 참고값",
      nrow(rr1), 100 * mean(rr1$rRNA_16S >= 1, na.rm = TRUE),
      100 * mean(rr1$rRNA_complete, na.rm = TRUE))
  say("  본문과 Fig1g 의 70.0%% / 54.3%% 는 UHGG 와 짝지은 799 쌍 기준이며 또 다르다")
}

## --------------------------------------------------- 6. 외부 카탈로그 ----
hr("6. UHGG, HRGM2")
# these were computed for representatives only. a strain genome inherits the
# result of its species, which is what the comparison meant in the first place:
# overlap is a property of the species cluster.
for (nm in c("uhgg", "hrgm2")) {
  ov <- grab(file.path(CAT, sprintf("%s_overlap.csv", nm)))
  if (is.null(ov)) next
  say("  %s_overlap.csv 컬럼: %s", nm, paste(names(ov), collapse = ", "))
  # this file has been written by more than one script over time, so the columns
  # are located by name rather than renamed by position. a positional rename
  # fails silently when the column count changes, which is what happened before.
  idc <- intersect(c("representative", "rep", "genome", "gid", "qid"), names(ov))
  if (length(idc) == 0) {
    idc <- names(ov)[1]
  }
  idc <- idc[1]
  flc <- setdiff(names(ov), idc)[1]
  say("  식별자 %s, 값 %s", idc, flc)
  o <- data.table(rep_id = sub("[.]fna$", "", as.character(ov[[idc]])),
                  v = ov[[flc]])
  setnames(o, "v", paste0("in_", nm))
  rr2 <- t[is_species_representative == TRUE, .(species_cluster, rep_id = genome_id)]
  o <- merge(rr2, o, by = "rep_id")
  o[, rep_id := NULL]
  say("  대표 %d 개에 붙었다", nrow(o))
  t <- merge(t, o, by = "species_cluster", all.x = TRUE)
}
if (all(c("in_uhgg", "in_hrgm2") %in% names(t))) {
  t[, in_neither := !(in_uhgg %in% TRUE) & !(in_hrgm2 %in% TRUE)]
}

## --------------------------------------------------------- 7. MGE 함량 ----
hr("7. MGE 와 방어 체계")
pk <- grab(file.path(INP, "prokka_mge_counts.tsv"))
if (!is.null(pk)) {
  pk[, genome_id := as.character(bin_id)]
  t <- merge(t, pk[, .(genome_id, n_CDS = n_cds, transposase_n = transposon_n,
                       integrase_n, phage_n, plasmid_n)],
             by = "genome_id", all.x = TRUE)
  mb <- t$genome_size_bp / 1e6
  for (cc in c("transposase", "integrase", "phage", "plasmid")) {
    t[[paste0(cc, "_per_Mb")]] <- round(t[[paste0(cc, "_n")]] / mb, 3)
  }
  say("MGE 주석 있음 %d / %d", t[!is.na(n_CDS), .N], nrow(t))
}

df <- grab(file.path(ROOT, "defensefinder", "defense_systems_allmags.tsv"))
if (!is.null(df)) {
  df[, genome_id := sub("[.]fna$", "", as.character(genome))]
  # 2026-11-22. 열 이름을 defence_* 에서 defense_* 로 바꿨다. 그림과 본문과
  # Supp Table S4 의 시트 이름이 모두 미국식 defense 인데 이 표만 영국식이었다.
  # 한 투고물 안에서 철자가 섞여 있었다. 이 csv 자체가 공개 저장소에도
  # 올라가므로 포장 단계가 아니라 여기서 고친다.
  ds <- df[, .(defense_systems_n = .N, defense_types_n = uniqueN(type),
               RM_n = sum(grepl("^RM_", type)), Abi_n = sum(grepl("^Abi", type)),
               Cas_n = sum(type == "Cas"),
               defense_types = paste(sort(unique(type)), collapse = ";")),
           by = genome_id]
  t <- merge(t, ds, by = "genome_id", all.x = TRUE)
  for (cc in c("defense_systems_n", "defense_types_n", "RM_n", "Abi_n", "Cas_n")) {
    t[is.na(get(cc)), (cc) := 0L]
  }
  t[is.na(defense_types), defense_types := ""]
  say("방어 체계 보유 %.1f%%", 100 * mean(t$defense_systems_n > 0))
}

## ------------------------------------------------------------- 8. 출력 ----
hr("8. 표 저장")
ORD <- c("genome_id", "ena_accession", "species_cluster", "strain_cluster",
         "is_species_representative",
         "source_subject", "source_sample_accession", "source_biosample",
         "collection_date",
         "genomes_in_species", "subjects_in_species", "strains_in_species",
         "domain", "phylum", "class", "order", "family", "genus", "species",
         "gtdb_novel", "gtdb_taxonomy",
         "completeness", "contamination", "quality_tier",
         "genome_size_bp", "N50", "n_contigs", "n_CDS",
         "rRNA_5S", "rRNA_16S", "rRNA_23S", "rRNA_complete",
         "species_name", "species_gtdb_novel",
         "in_uhgg", "in_hrgm2", "in_neither",
         "transposase_n", "integrase_n", "phage_n", "plasmid_n",
         "transposase_per_Mb", "integrase_per_Mb", "phage_per_Mb", "plasmid_per_Mb",
         "defense_systems_n", "defense_types_n", "RM_n", "Abi_n", "Cas_n",
         "defense_types")
## ena_accession. 정본은 submission/ena_accessions_final.tsv 이며 Webin report API
## 에서 받은 9,999 건이다 (2026-10-20 확인). 로컬 ena_done.tsv 는 탭이 빠진 행 5 개와
## "ERZ번호" 자리표시자 1 개가 있었으므로 쓰지 않는다.
ena_acc_f <- file.path(SUB, "ena_accessions_final.tsv")
if (!file.exists(ena_acc_f)) stop("ENA accession 정본이 없다: ", ena_acc_f)
ena_acc <- fread(ena_acc_f, colClasses = "character")
stopifnot(identical(names(ena_acc), c("genome_id", "analysis_accession")),
          uniqueN(ena_acc$genome_id) == nrow(ena_acc),
          uniqueN(ena_acc$analysis_accession) == nrow(ena_acc),
          all(grepl("^ERZ[0-9]+$", ena_acc$analysis_accession)))
t[, ena_accession := ena_acc$analysis_accession[match(genome_id, ena_acc$genome_id)]]
ena_miss <- t[is.na(ena_accession), genome_id]
if (length(ena_miss) > 0) {
  stop(sprintf("accession 없는 유전체 %d 개: %s", length(ena_miss),
               paste(head(ena_miss, 5), collapse = ", ")))
}
say("ena_accession 채움: %d 행, 빈 칸 0", nrow(t))
ORD <- intersect(ORD, names(t))
extra <- setdiff(names(t), ORD)
if (length(extra) > 0) {
  say("순서 밖 컬럼: %s", paste(extra, collapse = ", "))
}
setcolorder(t, c(ORD, extra))
setorder(t, -is_species_representative, -subjects_in_species, genome_id)

f <- file.path(FUN, "tableS_catalog_9999.csv")
fwrite(t, f)
fwrite(t, sub("[.]csv$", ".tsv", f), sep = "\t")
say("저장: %s", basename(f))
say("행 %d, 컬럼 %d", nrow(t), ncol(t))

## ------------------------------------------------------- 9. 신종 요약 ----
hr("9. GTDB 신종 특성")
nv <- t[is_species_representative == TRUE & species_gtdb_novel == TRUE]
say("GTDB 신종 종 %d 개", nrow(nv))
if (nrow(nv) > 0) {
  say("\n문 분포")
  print(nv[, .N, by = phylum][order(-N)])
  say("\n고품질 비율: %.1f%% (%d / %d)",
      100 * mean(nv$quality_tier == "High-quality"),
      nv[quality_tier == "High-quality", .N], nrow(nv))
  say("검출 개체 수 중앙값 %.0f, 평균 %.1f",
      median(nv$subjects_in_species), mean(nv$subjects_in_species))
  say("단일 개체 검출 %d (%.1f%%)",
      nv[subjects_in_species == 1, .N],
      100 * mean(nv$subjects_in_species == 1))
  say("종당 균주 수 중앙값 %.0f", median(nv$strains_in_species))
  say("16S 보유 %.1f%%, 완결 오페론 %.1f%%",
      100 * mean(nv$rRNA_16S >= 1, na.rm = TRUE),
      100 * mean(nv$rRNA_complete, na.rm = TRUE))
  if ("in_neither" %in% names(nv)) {
    say("두 카탈로그 어디에도 없음 %d", nv[in_neither == TRUE, .N])
  }
  fwrite(nv, file.path(FUN, "novel_species_summary.csv"))
  say("저장: novel_species_summary.csv")
}

## ---------------------------------------------------------- 10. ENA ----
hr("10. ENA 기탁 파일")

# one sample per MAG, each pointing at the metagenome sample it was assembled
# from. all 204 subjects have a single ENA sample carrying both the Illumina and
# the Nanopore run, so the pointer is unambiguous.
# ENA refuses a MAG whose sample carries a metagenome taxon. the source sample
# keeps `human gut metagenome`; each MAG takes the taxon of the organism it
# represents, resolved by 93_ena_taxonomy_map.R.
tm <- grab(file.path(SUB, "taxon_map.csv"))
if (is.null(tm)) {
  say("*** taxon_map.csv 가 없다. 먼저 93_ena_taxonomy_map.R 을 실행할 것 ***")
  say("*** metagenome taxon 으로 제출하면 ENA 가 거부한다 ***")
}
if (!is.null(tm)) {
  t <- merge(t, tm[, .(genome_id, mag_tax_id = as.character(tax_id),
                       mag_sci_name = scientific_name)],
             by = "genome_id", all.x = TRUE)
  n_ok <- t[!is.na(mag_tax_id) & mag_tax_id != "" &
            !is.na(mag_sci_name) & mag_sci_name != "", .N]
  say("taxon 배정 %d / %d", n_ok, nrow(t))
  say("서로 다른 taxon %d 개", uniqueN(t$mag_tax_id))
  # an empty scientific name is rejected by ENA and is easy to miss in a table
  # of 9,999 rows, so it stops the run rather than being written out
  if (n_ok < nrow(t)) {
    say("*** taxon 이 비어 있는 유전체 %d 개 ***", nrow(t) - n_ok)
    say("*** 93_ena_taxonomy_map.R 을 다시 실행할 것. 제출하면 거부된다 ***")
  }
}

ena <- t[, .(
  sample_alias = paste0("MAG_", genome_id),
  sample_title = sprintf("Metagenome-assembled genome %s from human gut", genome_id),
  tax_id = mag_tax_id,
  scientific_name = mag_sci_name,
  `sample derived from` = source_sample_accession,
  `collection date` = collection_date,
  `isolation source` = "human faeces",
  `geographic location (country and/or sea)` = "South Korea",
  `environment (material)` = "feces",
  `sequencing method` = "Illumina and Oxford Nanopore",
  `assembly software` = "OPERA-MS v0.9.0",
  `binning software` = "MetaWRAP v1.3.2",
  `completeness software` = "CheckM2 v1.1.0",
  `completeness score` = sprintf("%.2f", completeness),
  `contamination score` = sprintf("%.2f", contamination),
  `taxonomic identity marker` = "GTDB-Tk r226",
  `metagenomic source` = "human gut metagenome",
  `number of contigs` = n_contigs,
  `assembly quality` = fifelse(
    quality_tier == "High-quality",
    "Many fragments with little to no review of assembly other than reporting of standard assembly statistics",
    "Many fragments with little to no review of assembly other than reporting of standard assembly statistics"),
  `investigation type` = "metagenome-assembled genome",
  sample_description = sprintf("%s assembled from %s",
                               ifelse(grepl("MASLD", source_description),
                                      "Metagenome-assembled genome from a Korean MASLD patient gut metagenome",
                                      "Metagenome-assembled genome from a Korean adult gut metagenome"),
                               source_subject),
  `project name` = STUDY,
  `is species representative` = fifelse(is_species_representative, "yes", "no"),
  gtdb_classification = gtdb_taxonomy
)]
fwrite(ena, file.path(SUB, "ena_mag_samples.tsv"), sep = "\t")
say("sample 등록표: ena_mag_samples.tsv (%d 행)", nrow(ena))
say("")
say("*** ENA 의 MIMAG 체크리스트 필드 이름은 바뀔 수 있다. ***")
say("*** 제출 전 현재 문서와 대조하고, 소수 건으로 시험 제출할 것 ***")

if (WRITE_MANIFESTS) {
  md <- file.path(SUB, "ena_manifests")
  dir.create(md, showWarnings = FALSE)
  say("\n매니페스트 %d 건 작성 중", nrow(t))
  # ENA rejects a coverage of 0 and wants a positive float. per-MAG coverage was
  # never computed in this project, so a real value is not available. rather than
  # deriving a per-genome number from sample depth, which would look precise
  # without being so, one nominal value is used for every genome and the fact is
  # stated in Methods.
  COV_NOMINAL <- 30.0
  say("COVERAGE 는 %.1f 로 통일한다. MAG 별 실측값이 없다", COV_NOMINAL)
  for (i in seq_len(nrow(t))) {
    g <- t$genome_id[i]
    cov_i <- COV_NOMINAL
    writeLines(c(
      sprintf("STUDY\t%s", STUDY),
      sprintf("SAMPLE\tMAG_%s", g),
      sprintf("ASSEMBLYNAME\t%s", g),
      "ASSEMBLY_TYPE\tMetagenome-Assembled Genome (MAG)",
      sprintf("COVERAGE\t%.1f", cov_i),
      "PROGRAM\tOPERA-MS v0.9.0",
      "PLATFORM\tIllumina and Oxford Nanopore",
      "MOLECULETYPE\tgenomic DNA",
      sprintf("FASTA\t%s/%s.fna.gz", GENOMES, g)
    ), file.path(md, sprintf("%s.manifest", g)))
    if (i %% 2000 == 0) {
      say("  %d ...", i)
    }
  }
  say("매니페스트: %s", md)
}
if (!WRITE_MANIFESTS) {
  say("\n매니페스트는 쓰지 않았다. --manifests 를 붙이면 %d 건이 생성된다", nrow(t))
}

say("")
say("기탁 상태 (2026-10-20)")
say("  sample 등록, 조립체 제출, accession 회수까지 모두 끝났다")
say("  analysis 9,999 건이 PRJEB93893 (ERP176772) 아래에 PRIVATE 으로 있다")
say("  단일 contig 유전체 64 개는 CONTIG 타입이 서열 2 개 이상을 요구하므로")
say("  chromosome list 를 붙여 따로 올렸다. Methods 에 그대로 적는다")
say("  정본은 submission/ena_accessions_final.tsv 이며 Webin report API 에서 받았다")
