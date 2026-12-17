#!/usr/bin/env Rscript
# bakta_location_analysis.R
#
# Where the defence and anti-defence genes sit, recomputed on Bakta coordinates.
#
# The earlier version of this ran on Prokka's GFF and gave 45% of anti-defence
# genes inside a prophage or ICE against 8.7% of defence systems, with the
# defence figure sitting at the 9.8% expected from how much of a contig the
# elements cover. The locus tags changed with the reannotation, so it has to be
# redone.
#
# Three categories, not two. A gene on a contig that carries no detected element
# cannot be judged either way, and folding those into "outside" is what made an
# earlier pass report 88% outside when the answer among judgeable genes was 55%.
#
# usage: Rscript bakta_location_analysis.R

suppressPackageStartupMessages({
  library(data.table); library(lme4); library(lmerTest)
})
set.seed(1)

ROOT <- path.expand("~/Analysis/CRISPRome")
P2   <- file.path(ROOT, "phase2")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
BK   <- "/kcgmSTO/userdata/bakta_run/bakta"
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))

## ------------------------------------------------- 1. gene coordinates ----
hr("1. locating the genes")
say("reading Bakta tables for %d genomes", nrow(d))

# protein -> coordinates, for the proteins each tool named
read_pos <- function(g) {
  f <- file.path(BK, g, paste0(g, ".tsv"))
  if (!file.exists(f)) return(NULL)
  b <- fread(f, skip = "#Sequence", sep = "\t", quote = "", header = TRUE)
  setnames(b, 1:9, c("seqid", "type", "start", "stop", "strand",
                     "locus", "gene", "product", "dbxrefs"))
  b[tolower(type) == "cds", .(genome_id = g, contig = seqid, start, end = stop,
                              locus)]
}
pos <- rbindlist(lapply(d$genome_id, read_pos))
setkey(pos, genome_id, locus)
say("CDS located %d", nrow(pos))

# defence and anti-defence proteins
grab <- function(f, lab) {
  x <- fread(f)
  idcol <- if ("genome" %in% names(x)) "genome" else "genome_id"
  y <- unique(x[, .(genome_id = get(idcol), type,
                    locus = unlist(strsplit(protein_in_syst, ","))),
               by = seq_len(nrow(x))])
  y[, seq_len := NULL]
  say("  %s: %d genes in %d genomes", lab, nrow(y), uniqueN(y$genome_id))
  y
}
df <- grab(file.path(P2, "defence_bakta_systems.tsv"), "defence")
ad <- grab(file.path(P2, "anti_bakta_systems.tsv"), "anti-defence")

df <- merge(df, pos, by = c("genome_id", "locus"))
ad <- merge(ad, pos, by = c("genome_id", "locus"))
say("  after matching coordinates: defence %d, anti-defence %d", nrow(df), nrow(ad))

## ------------------------------------------------------ 2. the elements ----
hr("2. element intervals")
pv <- fread(file.path(P2, "prophage_intervals.tsv"))[
      , .(genome_id, contig, start, end, kind = "prophage")]

# ICE spans from the Bakta CONJScan rerun: first to last gene of a system
ic_sys <- fread(file.path(P2, "conjscan_bakta_systems.tsv"))[wholeness >= 0.7]
ice <- rbindlist(lapply(unique(ic_sys$genome_id), function(g) {
  f <- file.path(P2, "conjscan_bakta", g, "best_solution.tsv")
  if (!file.exists(f)) return(NULL)
  # the file has comment lines, then a header starting with "replicon", then
  # rows. reading the lines and dropping the comments is more robust than
  # fread's skip= here, which interacted badly with fill=TRUE.
  ln <- readLines(f, warn = FALSE)
  ln <- ln[!startsWith(ln, "#")]
  ln <- ln[nzchar(ln)]
  if (length(ln) < 2) return(NULL)
  b <- fread(text = paste(ln, collapse = "\n"), sep = "\t", quote = "",
             header = TRUE, fill = TRUE)
  if (nrow(b) == 0 || !"hit_id" %in% names(b)) return(NULL)
  b <- b[sys_id %in% ic_sys[genome_id == g, sys_id]]
  if (nrow(b) == 0) return(NULL)
  m <- merge(b[, .(sys_id, locus = hit_id)],
             pos[genome_id == g, .(locus, contig, start, end)], by = "locus")
  if (nrow(m) == 0) return(NULL)
  m[, .(start = min(start), end = max(end)), by = .(sys_id, contig)][
    , .(genome_id = g, contig, start, end, kind = "ICE")]
}))
# An ICE is 20-100 kb. These spans run from the first to the last CONJScan gene
# of a system, which overshoots badly when a system's genes are scattered: 6.6%
# came out above 100 kb, up to 1.6 Mb, which are not elements. Capping drops
# 6.6% of the spans and leaves the median at 14.5 kb.
ICE_MAX <- 100000
n0 <- nrow(ice)
ice <- ice[(end - start) <= ICE_MAX]
say("ICE spans capped at %.0f kb: %d of %d kept (%.1f%%)",
    ICE_MAX / 1e3, nrow(ice), n0, 100 * nrow(ice) / n0)
fwrite(ice, file.path(FUN, "bakta_ice_intervals_capped.csv"))

el <- rbind(pv, ice)
say("prophage %d, ICE %d, in %d genomes",
    nrow(pv), nrow(ice), uniqueN(el$genome_id))
say("ICE span median %.1f kb", median(ice$end - ice$start) / 1e3)

## ---------------------------------------------------------- 3. overlap ----
hr("3. where each gene sits")
setkey(el, genome_id, contig, start, end)
has_el <- unique(el[, .(genome_id, contig, ok = TRUE)])

# 2026-11-23. 두 가지를 cargo 경로에 맞춘다. Fig 3 이 요소 안 anti-defense 를
# 프로파지 375 / ICE 249 로 세는데 Fig 4a 는 370 / 247 / both 6 으로 센다. 유전자
# 단위로 맞춰 본 결과(`check_inside_mismatch.R`) 어긋나는 원인이 정확히 둘이었고
# 반대 방향은 0건이었다.
#
#   1. 겹침 규칙. 여기는 foverlaps(type = "any") 로 1 bp 만 겹쳐도 요소 안이었다.
#      cargo 는 `cargo_step1_membership.R` 375행에서 CDS 중점이 구간에 들어가는지로
#      판정한다. 1,071 bp 중 4 bp 가 걸친 유전자(J0071C1 CNFJDP_00840, ICE 구간
#      684,007-690,511 에 690,508-691,578)를 요소 안이라 부를 수 없으므로 중점이
#      옳다. 폭 0 구간으로 질의하면 mid >= start & mid <= end 와 같고 foverlaps
#      속도를 그대로 쓴다.
#   2. both. kind[!is.na(kind)][1] 이 프로파지와 ICE 양쪽에 걸친 유전자를 먼저
#      걸린 쪽에 넣어 버렸다(프로파지로 5, ICE 로 1). cargo 처럼 "both" 를 따로
#      둔다. 이 범주를 어느 쪽에 더하지 않는 것이 Fig 4b 와 같은 처리다.
place <- function(x, lab) {
  x[, mid := (start + end) %/% 2L]
  x[, `:=`(s2 = mid, e2 = mid)]
  ov <- foverlaps(x, el, by.x = c("genome_id", "contig", "s2", "e2"),
                  type = "any", nomatch = NA)
  ov[, inside := !is.na(start)]
  g <- ov[, {
    k <- unique(kind[!is.na(kind)])
    .(inside = length(k) > 0L,
      kind   = if (length(k) == 0L) NA_character_
               else if (length(k) > 1L) "both" else k)
  }, by = .(genome_id, contig, locus, type)]
  g <- merge(g, has_el, by = c("genome_id", "contig"), all.x = TRUE)
  g[is.na(ok), ok := FALSE]
  g[, where := fifelse(inside, "inside an element",
             fifelse(ok, "outside, same contig", "contig has no element"))]
  cat(sprintf("\n-- %s --\n", lab))
  print(g[, .(n = .N, pct = as.double(round(100 * .N / nrow(g), 1)))
          , by = where][order(-n)])
  m <- g[ok == TRUE]
  say("  judgeable %d, inside %d (%.1f%%)", nrow(m), m[inside == TRUE, .N],
      100 * mean(m$inside))
  print(g[inside == TRUE, .N, by = kind][order(-N)])
  g
}
dfl <- place(df, "defence systems")
adl <- place(ad, "anti-defence")

say("")
say("previous values on Prokka coordinates: anti-defence 45.0%%, defence 8.7%%")

## ------------------------------------- 3b. cargo 경로와 일치하는지 검산 ----
hr("3b. cargo 경로와의 일치")
# 두 경로가 소속을 따로 계산하므로, 같은 규칙을 쓰기로 한 뒤에는 결과가 같아야
# 한다. 어긋나면 멈춘다. 이 검산이 없으면 한쪽만 고쳐 놓고 알아채지 못한다.
cf <- file.path(FUN, "cargo_cds_inside.tsv.gz")
if (!file.exists(cf)) {
  say("cargo_cds_inside.tsv.gz 없음. 검산을 건너뛴다")
} else {
  cc <- fread(cmd = paste("zcat", shQuote(cf)), sep = "\t", quote = "",
              na.strings = c("", "NA"))
  cc <- unique(cc[!is.na(adf_sys), .(genome_id, locus = locus_tag, membership)],
               by = c("genome_id", "locus"))
  a <- adl[inside == TRUE, .N, by = .(cls = kind)][order(cls)]
  b2 <- cc[, .N, by = .(cls = membership)][order(cls)]
  cmp <- merge(a, b2, by = "cls", all = TRUE, suffixes = c("_here", "_cargo"))
  cmp[is.na(N_here), N_here := 0L][is.na(N_cargo), N_cargo := 0L]
  print(cmp)
  if (!identical(cmp$N_here, cmp$N_cargo)) {
    say("")
    say("두 경로가 어긋난다. check_inside_mismatch.R 로 유전자 단위로 비교할 것")
    stop("inside counts differ from the cargo path")
  }
  say("일치한다 (%s)", paste(sprintf("%s %d", cmp$cls, cmp$N_here),
                             collapse = ", "))
}

## ---------------------------------------------------------- 4. baseline ----
hr("4. against chance")
say("elements cover part of each contig, so some overlap happens anyway.")
say("")
# The expectation is conservative in two ways, and both belong in Methods
# because they make the ratio a lower bound rather than an inflated one.
#   1. cov sums the element spans on a contig, so a prophage and a conjugation
#      system that overlap are counted twice; pmin(1, .) only caps the gross
#      case. That raises the expectation and lowers the ratio.
#   2. len is the end of the last CDS, not the true contig length, so a contig
#      is treated as shorter than it is. That also raises the expectation.
clen <- pos[, .(len = max(end)), by = .(genome_id, contig)]
cov  <- el[, .(cov = sum(end - start)), by = .(genome_id, contig)]
b <- merge(clen, cov, by = c("genome_id", "contig"))
b[, frac := pmin(1, cov / len)]

# 2026-11-23. R3 quotes these four numbers, 45.1% observed against 11.2%
# expected for anti-defence and 10.1% against 7.2% for defence, but they lived
# only in this script's console output. A number the manuscript uses has to come
# from a file that collect_final_numbers.R can register, or it cannot be checked
# later. The denominators are written out too, since the ratio alone hides them.
chance <- rbindlist(lapply(c("defence", "anti-defence"), function(nm) {
  g <- if (nm == "defence") dfl else adl
  m <- merge(g[ok == TRUE], b, by = c("genome_id", "contig"))
  data.table(gene_set        = nm,
             genes_judgeable = nrow(m),
             genes_inside    = m[inside == TRUE, .N],
             observed_pct    = round(100 * mean(m$inside), 2),
             expected_pct    = round(100 * mean(m$frac), 2),
             ratio           = round(mean(m$inside) / mean(m$frac), 3))
}))
print(chance)
for (i in seq_len(nrow(chance)))
  say("  %-13s observed %.1f%%, expected %.1f%%, ratio %.2fx",
      chance$gene_set[i], chance$observed_pct[i], chance$expected_pct[i],
      chance$ratio[i])
fwrite(chance, file.path(FUN, "bakta_location_vs_chance.csv"))
say("written: bakta_location_vs_chance.csv")

## ------------------------------------------------- 4b. 종별로 ----
hr("4b. 종별 요소 안 비율과 우연 기댓값")
# 2026-11-23. Fig 3 이 45.0% 와 10.0% 를 통합값으로만 준다. 독자가 떠올리는 질문은
# "그 45% 가 일반적인 성질인가, 균주 많은 몇 종이 끌어올린 것인가" 이고, Fig 6 이
# Fig 5 에 해준 일을 Fig 3 에 해주는 것이 이 표다.
#
# **여기서 낸다.** 별도 스크립트로 다시 계산하면 요소 판정 규칙과 우연 기댓값이
# 두 벌이 되고, 그것이 오늘 249 대 253 을 만든 원인이었다. 한 자리에서 낸다.
MIN_GENES <- 10L   # 사전 규칙. 판정 가능 유전자가 이보다 적은 종은 비율을 읽지 않는다

# 클러스터로만 묶는다. `.(species_cluster, species)` 로 묶으면 한 클러스터에
# species 문자열이 둘 이상일 때(이름이 빈 균주가 섞이면) 쪼개져서 종 수가 138 을
#넘는다. 2026-11-24 에 defence 가 161 종으로 나와 발견했다. 이름은 클러스터마다
# 비어 있지 않은 첫 값을 쓴다.
nm <- d[nzchar(species) & !is.na(species), .(species = species[1]), by = species_cluster]
sp <- unique(d[, .(genome_id, species_cluster)])
sp <- merge(sp, nm, by = "species_cluster", all.x = TRUE)
sp[is.na(species), species := ""]
stopifnot(uniqueN(sp$species_cluster) == uniqueN(d$species_cluster))
by_species <- rbindlist(lapply(c("defence", "anti-defence"), function(nm) {
  g <- if (nm == "defence") dfl else adl
  m <- merge(g[ok == TRUE], b, by = c("genome_id", "contig"))
  m <- merge(m, sp, by = "genome_id")
  r <- m[, .(n_strains = uniqueN(genome_id),
             genes_judgeable = .N,
             genes_inside = sum(inside),
             observed_pct = round(100 * mean(inside), 2),
             expected_pct = round(100 * mean(frac), 2),
             species = species[1]),
         by = species_cluster]
  # 2026-11-24. 미국식 철자로 적는다. 150 의 VALUES 사전이 "defence" 를 모형 칸
  # 이름인 "Defense genes per Mb" 로 바꾸는데, 여기서는 밀도가 아니라 유전자 집합
  # 이름이므로 그 치환이 걸리면 뜻이 달라진다. 사전을 고치면 다른 시트가 흔들리니
  # 출처에서 바꾼다. 원고의 철자와도 맞는다
  r[, `:=`(gene_set = sub("defence", "defense", nm, fixed = TRUE),
           ratio = round(observed_pct / expected_pct, 3),
           readable = genes_judgeable >= MIN_GENES)]
  setcolorder(r, "gene_set")
  r[order(-genes_judgeable)]
}))
for (nm in unique(by_species$gene_set)) {
  z <- by_species[gene_set == nm]
  say("%-13s 종 %d, 그 중 판정 가능 유전자 %d 개 이상인 종 %d",
      nm, nrow(z), MIN_GENES, z[readable == TRUE, .N])
  zz <- z[readable == TRUE]
  if (nrow(zz)) {
    say("  요소 안 비율 중앙 %.1f%%, 사분위 %.1f ~ %.1f, 범위 %.1f ~ %.1f",
        median(zz$observed_pct), quantile(zz$observed_pct, .25),
        quantile(zz$observed_pct, .75), min(zz$observed_pct), max(zz$observed_pct))
    say("  우연 대비가 1 보다 큰 종 %d / %d", zz[ratio > 1, .N], nrow(zz))
  }
}
say("")
say("통합값과 비교하면 치우침이 보인다. 중앙값이 통합값보다 낮으면 유전자를 많이")
say("가진 종이 비율을 끌어올린 것이다")
say("")
say("anti-defence, 판정 가능 유전자가 많은 종 상위 12")
print(head(by_species[gene_set == "anti-defence",
           .(species, n_strains, genes_judgeable, genes_inside,
             observed_pct, expected_pct, ratio)], 12))
fwrite(by_species, file.path(FUN, "bakta_location_by_species.csv"))
say("")
say("written: bakta_location_by_species.csv")

## ------------------------------------------ 4c. 종 x 유형 (점검) ----
hr("4c. 종 x anti-defense 유형, 읽을 수 있는 칸이 몇인가")
# 2026-11-24. Fig 3d 가 유형별로 Anti-RM 67.9% 대 Anti-CRISPR 13.8% 를 보인다.
# 그 대비가 일반적인지 몇 종이 만든 것인지는 아직 모른다. 다만 Anti_CRISPR 658 개가
# 116 종에 흩어지면 종당 여섯 개꼴이라 10 개 기준을 걸면 칸이 얼마 안 남을 수 있다.
# **먼저 세고 나서 표로 낼지 정한다.** 읽히는 칸이 적으면 "유형별로는 종 수준에서
# 볼 수 없었다" 가 결과이고, 그것도 보고할 값이 있다.
mt <- merge(adl[ok == TRUE], b, by = c("genome_id", "contig"))
mt <- merge(mt, sp, by = "genome_id")
st <- mt[, .(n_strains = uniqueN(genome_id),
             genes_judgeable = .N,
             genes_inside = sum(inside),
             observed_pct = round(100 * mean(inside), 2),
             expected_pct = round(100 * mean(frac), 2),
             species = species[1]),
         by = .(species_cluster, type)]
st[, `:=`(ratio = round(observed_pct / expected_pct, 3),
          readable = genes_judgeable >= MIN_GENES)]
setcolorder(st, c("type", "species_cluster", "species"))
say("종 x 유형 칸 %d, 그 중 판정 가능 유전자 %d 개 이상 %d",
    nrow(st), MIN_GENES, st[readable == TRUE, .N])
say("")
say("유형별로 읽을 수 있는 종이 몇인가")
print(st[, .(species_with_any = .N,
             readable = sum(readable),
             genes = sum(genes_judgeable),
             pooled_inside_pct = round(100 * sum(genes_inside) / sum(genes_judgeable), 1)),
         by = type][order(-genes)])
say("")
for (ty in st[readable == TRUE, .N, by = type][N >= 3, type]) {
  z <- st[type == ty & readable == TRUE]
  say("%-13s 읽을 수 있는 종 %d, 요소 안 비율 중앙 %.1f%% (범위 %.1f ~ %.1f), 기댓값 초과 %d/%d",
      ty, nrow(z), median(z$observed_pct), min(z$observed_pct), max(z$observed_pct),
      z[ratio > 1, .N], nrow(z))
}
say("")
say("판정. 읽히는 종이 유형마다 열 몇 이상이면 시트로 낼 값이 있다.")
say("서넛뿐이면 표를 만들지 않고 '유형별로는 종 수준에서 볼 수 없었다' 로 보고한다.")
fwrite(st, file.path(FUN, "bakta_location_by_species_type.csv"))
say("written: bakta_location_by_species_type.csv (점검용. 쓸지는 위 수를 보고 정한다)")

## -------------------------------------------------------- 5. by type ----
hr("5. anti-defence by type, judgeable genes only")
m <- adl[ok == TRUE]
print(merge(m[, .(judgeable = .N), by = type],
            m[inside == TRUE, .(inside = .N), by = type],
            by = "type", all.x = TRUE)[
      , .(type, judgeable, inside = fifelse(is.na(inside), 0L, inside),
          pct = as.double(round(100 * fifelse(is.na(inside), 0L, inside) / judgeable, 1)))
      ][order(-judgeable)])

## ------------------------------------------- 6. association, outside only ----
hr("6. the association using only genes outside any element")
free <- adl[where == "outside, same contig" | where == "contig has no element",
            .(adf_free = .N), by = genome_id]
x <- merge(d, free, by = "genome_id", all.x = TRUE)
x[is.na(adf_free), adf_free := 0L]
x[, `:=`(y = adf_free / mb, logn50 = log10(N50), sp = factor(species_cluster))]
for (mm in c("external_prophage", "external_ICE", "internal_IS", "defence")) {
  f <- suppressMessages(suppressWarnings(
    lmer(get(mm) ~ y + mb + completeness + logn50 + (1 | sp), data = x)))
  co <- summary(f)$coefficients
  say("  %-18s beta %+.4f (se %.4f), p %.3g", mm,
      co["y", "Estimate"], co["y", "Std. Error"], co["y", "Pr(>|t|)"])
}
say("")
say("if this holds, the association is not the elements carrying their cargo")

fwrite(dfl, file.path(FUN, "bakta_defence_location.csv"))
fwrite(adl, file.path(FUN, "bakta_adf_location.csv"))
say("")
say("written: bakta_defence_location.csv, bakta_adf_location.csv")
