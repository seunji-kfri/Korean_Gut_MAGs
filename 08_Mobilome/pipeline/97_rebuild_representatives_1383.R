#!/usr/bin/env Rscript
# 97_rebuild_representatives_1383.R
#
# The species representative list has one entry too many for 27 clusters.
#
# What happened
#   dRep writes two tables that were taken to say the same thing. Wdb.csv lists
#   the winner of each secondary cluster and has 1,410 rows. Cdb.csv gives the
#   final cluster assignment of every genome and has 1,383 distinct clusters.
#   The difference is dRep's tertiary clustering step, which merged 52 secondary
#   clusters into 25 after they were formed. Wdb was written before that merge
#   and never updated, so 25 clusters carry two or three winners.
#
#   The merges are real. All 29 pairs sit at 95.0% ANI or above, which is the
#   species threshold, and 27 of them align over more than the 30% required by
#   -nc 0.3. Keeping them apart would leave duplicate species in the catalogue.
#
#   Only the hybrid 95% run is affected. The long-only and short-only runs, and
#   all three 99% runs, have Wdb and Cdb in agreement.
#
# What this script does
#   Rebuilds the representative list from Cdb, one genome per cluster, choosing
#   the highest dRep score among the winners that fell into that cluster. It then
#   reports exactly what changes, so the downstream work can be scoped before any
#   of it is started.
#
#   Nothing downstream is modified here. The new list is written beside the old
#   one and the old one is left alone.
#
# usage: Rscript 97_rebuild_representatives_1383.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
INP  <- file.path(ROOT, "inputs")
CAT  <- file.path(ROOT, "catalog_rebuild")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
D95  <- "/kcgmSTO/userdata/MAGs_bigliver/catalog_checkm2_204/drep_95_checkm2_204/data_tables"
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")
nid  <- function(x) sub("\\.(fa|fna|fasta)$", "", basename(as.character(x)))

## ------------------------------------------------------------- 1. 입력 ----
hr("1. dRep 출력")
w <- fread(file.path(D95, "Wdb.csv"))
c <- fread(file.path(D95, "Cdb.csv"))
w[, gid := nid(genome)]
c[, gid := nid(genome)]
setnames(c, "secondary_cluster", "cluster95")
say("Wdb 행 %d, 고유 클러스터 %d", nrow(w), uniqueN(w$cluster))
say("Cdb 유전체 %d, 고유 클러스터 %d", uniqueN(c$gid), uniqueN(c$cluster95))

if (uniqueN(c$cluster95) == uniqueN(w$cluster)) {
  say("두 표가 일치한다. 이 스크립트는 필요하지 않다")
  quit(status = 0)
}

## --------------------------------------------------------- 2. 새 대표 ----
hr("2. 클러스터당 대표 하나")

# the winners keep their dRep score, which is the same criterion dRep used to
# choose them in the first place. picking the higher score among two winners of
# a merged cluster is therefore consistent with how every other cluster was
# decided, rather than a new rule invented here.
m <- merge(w[, .(gid, wdb_cluster = as.character(cluster), score)],
           c[, .(gid, cluster95)], by = "gid")
say("Wdb 대표 %d 개가 Cdb 클러스터 %d 개에 걸쳐 있다",
    nrow(m), uniqueN(m$cluster95))

setorder(m, cluster95, -score)
new_rep <- m[, .SD[1], by = cluster95]
dropped <- m[!gid %in% new_rep$gid]

say("남는 대표 %d, 빠지는 대표 %d", nrow(new_rep), nrow(dropped))

hr("3. 빠지는 대표")
dd <- merge(dropped[, .(cluster95, dropped_gid = gid, dropped_score = score)],
            new_rep[, .(cluster95, kept_gid = gid, kept_score = score)],
            by = "cluster95")
setorder(dd, cluster95)
print(dd)

## ------------------------------------------- 4. 옛 목록과 대조 ----
hr("4. 기존 representatives_final.csv 와 대조")
old_f <- file.path(CAT, "representatives_final.csv")
if (!file.exists(old_f)) {
  say("없음: %s", old_f)
}
if (file.exists(old_f)) {
  old <- fread(old_f)
  say("컬럼: %s", paste(names(old), collapse = ", "))
  rc <- intersect(c("rep", "representative", "new_rep", "genome", "gid"), names(old))[1]
  if (is.na(rc)) {
    rc <- names(old)[1]
  }
  say("식별자 컬럼: %s", rc)
  old_ids <- nid(old[[rc]])
  say("옛 대표 %d, 새 대표 %d", length(old_ids), nrow(new_rep))
  say("교집합 %d", length(intersect(old_ids, new_rep$gid)))
  gone <- setdiff(old_ids, new_rep$gid)
  added <- setdiff(new_rep$gid, old_ids)
  say("옛 목록에만 있는 것 %d", length(gone))
  say("새 목록에만 있는 것 %d", length(added))
  if (length(added) > 0) {
    say("*** 새로 들어온 것이 있다. 예상 밖이므로 확인할 것 ***")
    print(head(added, 10))
  }
  if (length(gone) > 0 && length(gone) <= 40) {
    say("빠지는 것: %s", paste(gone, collapse = ", "))
  }
}

## ------------------------------------------------------- 5. 영향 추정 ----
hr("5. 무엇이 얼마나 바뀌나")

qf <- file.path(FUN, "tableS_catalog_9999.csv")
if (file.exists(qf)) {
  t <- fread(qf)
  t[, is_new_rep := genome_id %in% new_rep$gid]
  say("표 S11 기준")
  say("  옛 대표 %d -> 새 대표 %d", t[is_species_representative == TRUE, .N],
      t[is_new_rep == TRUE, .N])

  o <- t[is_species_representative == TRUE]
  n <- t[is_new_rep == TRUE]
  cmp <- function(lab, fo, fn) say("  %-22s %s -> %s", lab, fo, fn)
  cmp("고품질 (HQ)", o[quality_tier == "High-quality", .N],
      n[quality_tier == "High-quality", .N])
  cmp("중품질 (MQ)", o[quality_tier == "Medium-quality", .N],
      n[quality_tier == "Medium-quality", .N])
  if ("species_gtdb_novel" %in% names(t)) {
    cmp("GTDB 신종", o[species_gtdb_novel == TRUE, .N],
        n[species_gtdb_novel == TRUE, .N])
  }
  if ("in_neither" %in% names(t)) {
    cmp("두 카탈로그 미포함", o[in_neither == TRUE, .N], n[in_neither == TRUE, .N])
  }
  if ("rRNA_16S" %in% names(t)) {
    cmp("16S 보유율 (%)", sprintf("%.1f", 100 * mean(o$rRNA_16S >= 1, na.rm = TRUE)),
        sprintf("%.1f", 100 * mean(n$rRNA_16S >= 1, na.rm = TRUE)))
  }
  say("  단일 컨티그            %d -> %d", o[n_contigs == 1, .N], n[n_contigs == 1, .N])
}

# the species used for the group comparison are defined by cluster, so a merge
# can push a cluster over the five-per-group threshold and change the test set
hr("6. Fig3 검정 대상 종에 미치는 영향")
d <- fread(file.path(FUN, "mag_mge_density_prokka.csv"))
d[, bin_id := as.character(bin_id)]
d[, grp := factor(grp, levels = c("Healthy", "MASLD"))]
setorder(d, species, sample, -qs)
u_old <- d[, .SD[1], by = .(species, sample)]
cl_old <- u_old[, .(n_h = sum(grp == "Healthy"), n_m = sum(grp == "MASLD")), by = species]
sp_old <- cl_old[n_h >= 5 & n_m >= 5]$species
say("현재 정의: 종 %d, 관측 %d", length(sp_old), u_old[species %in% sp_old, .N])

# remap each genome to its Cdb cluster and repeat
d2 <- merge(d, c[, .(bin_id = gid, cl_new = cluster95)], by = "bin_id", all.x = TRUE)
say("Cdb 클러스터 병합 %d / %d", d2[!is.na(cl_new), .N], nrow(d2))
setorder(d2, cl_new, sample, -qs)
u_new <- d2[!is.na(cl_new), .SD[1], by = .(cl_new, sample)]
cl_new <- u_new[, .(n_h = sum(grp == "Healthy"), n_m = sum(grp == "MASLD")), by = cl_new]
sp_new <- cl_new[n_h >= 5 & n_m >= 5]$cl_new
say("Cdb 기준:  종 %d, 관측 %d", length(sp_new), u_new[cl_new %in% sp_new, .N])
say("")
say("두 값이 다르면 Fig3 을 다시 적합해야 한다.")
say("같으면 Fig3 은 손대지 않아도 된다.")

## ------------------------------------------------------------ 7. 저장 ----
hr("7. 저장")
out <- merge(new_rep[, .(cluster95, rep = gid, dRep_score = score,
                         wdb_cluster)],
             c[, .(rep = gid, dummy = 1)], by = "rep", all.x = TRUE)
out[, dummy := NULL]
setorder(out, cluster95)
f1 <- file.path(CAT, "representatives_1383.csv")
fwrite(out, f1)
say("새 대표 목록: %s (%d행)", basename(f1), nrow(out))

f2 <- file.path(CAT, "representatives_dropped_27.csv")
fwrite(dd, f2)
say("빠지는 대표: %s (%d행)", basename(f2), nrow(dd))

f3 <- file.path(CAT, "cluster95_map_1383.csv")
fwrite(c[, .(genome_id = gid, cluster95)], f3)
say("유전체별 클러스터 배정: %s (%d행)", basename(f3), nrow(c))

say("")
say("기존 representatives_final.csv 는 건드리지 않았다.")
say("영향 확인 후 교체할 것.")
