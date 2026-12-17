#!/usr/bin/env Rscript
# collect_final_numbers.R
#
# Every number the manuscript will cite, in one file.
#
# The results are spread across a dozen CSVs written at different points, some
# of them superseded: Prokka-based tables sit beside Bakta ones, and the ICE
# spans were recomputed with a 100 kb cap after several analyses had already
# run. Writing figures and text against that directly is how a figure ends up
# disagreeing with its own legend.
#
# This reads only the current files and writes a single table with one row per
# reportable number, its value, and where it came from. Anything the manuscript
# states should be traceable to a row here.
#
# usage: Rscript collect_final_numbers.R

suppressPackageStartupMessages(library(data.table))

ROOT <- path.expand("~/Analysis/CRISPRome")
P2   <- file.path(ROOT, "phase2")
FUN  <- file.path(ROOT, "analysis/rework/function_204")
say  <- function(...) cat(sprintf(...), "\n", sep = "")
hr   <- function(t) cat("\n===== ", t, " =====\n", sep = "")

R <- list()
add <- function(section, item, value, source, note = "") {
  R[[length(R) + 1]] <<- data.table(section, item,
                                    value = as.character(value),
                                    source, note)
}

# 2026-11-16. 자료의 유형 이름 `NADP` 는 AntiDefenseFinder 의 모델 폴더 이름이고
# 그 안의 모델은 NARP1 / NARP2 다. 그림과 본문은 NARP 로 쓴다. 이 등록부는 원고를
# 쓸 때 숫자를 찾는 곳이므로 항목 이름이 본문과 같아야 한다. 자료 파일(source 열이
# 가리키는 곳)에는 NADP 로 남아 있고, 그 사실은 Methods 와 legend 가 밝힌다.
narp <- function(x) ifelse(x == "NADP", "NARP", x)

## ---------------------------------------------------------- 1. resource ----
hr("1. resource")
d <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
cat9 <- fread(file.path(FUN, "tableS_catalog_9999.csv"))
rep9 <- cat9[is_species_representative == TRUE]

add("resource", "subjects", 204, "study design")
add("resource", "strain-level genomes", nrow(cat9), "tableS_catalog_9999.csv")
add("resource", "species", uniqueN(cat9$species_cluster), "tableS_catalog_9999.csv")
add("resource", "species representatives", nrow(rep9), "tableS_catalog_9999.csv")
add("resource", "analysis set: strains", nrow(d), "phase5_analysis_table_bakta.csv",
    "N50 >= 500 kb, species with >= 5 such strains")
add("resource", "analysis set: species", uniqueN(d$species_cluster),
    "phase5_analysis_table_bakta.csv")
add("resource", "median N50, analysis set (kb)",
    round(median(d$N50) / 1e3), "phase5_analysis_table_bakta.csv")
add("resource", "median genome size, analysis set (Mb)",
    round(median(d$mb), 2), "phase5_analysis_table_bakta.csv")
for (i in seq_along(R)) if (i > length(R) - 8)
  say("  %-38s %s", R[[i]]$item, R[[i]]$value)

## ------------------------------------------- 1b. assembly to catalog (Fig 1a) ----
hr("1b. assembly to catalog, as counted in 15b_catalog_rebuild.R")
# 16,535 was typed into 15b_catalog_rebuild.R; here it is counted from the bin
# table, and the run stops if any count differs from the figure
excl <- trimws(readLines(file.path(ROOT, "excluded_20_pooled.txt"))); excl <- excl[nzchar(excl)]
bins <- fread(file.path(ROOT, "inputs", "bin_summary_HaLD_hybrid.txt"))
n_bins <- bins[!sample_id %in% excl, .N]
# the current catalog comes from the CheckM2 dRep of the 204 subjects
# (catalog_checkm2_204), written out by 97_rebuild_representatives_1383.R. The
# older 224-subject CheckM1 run (drep_95_bigliver_hybrid) gives 15,488 and is
# not the catalog.
cmap <- fread(file.path(ROOT, "catalog_rebuild", "cluster95_map_1383.csv"))
n_qf <- nrow(cmap)
if (uniqueN(cmap$cluster95) != 1383) stop("cluster95_map_1383.csv does not hold 1,383 clusters")
cat4 <- fread(file.path(FUN, "tableS_catalog_9999.csv"))[is_species_representative == TRUE]
n_novel <- cat4[species_gtdb_novel == TRUE, .N]
n_neither <- cat4[in_neither == TRUE, .N]
n_neither_novel <- cat4[in_neither == TRUE & species_gtdb_novel == TRUE, .N]
say("  bins (204 subjects)             %d  (224 subjects: %d)", n_bins, nrow(bins))
say("  MAGs passing quality filter     %d  (clusters %d)", n_qf, uniqueN(cmap$cluster95))
say("  novel species (GTDB unassigned) %d", n_novel)
say("  in neither UHGG nor HRGM2       %d, of which GTDB unassigned %d", n_neither, n_neither_novel)
exp <- c(16535, 15757, 141, 171, 97)
got <- c(n_bins, n_qf, n_novel, n_neither, n_neither_novel)
if (any(got != exp)) stop(sprintf("Fig 1 counts differ from the figure: got %s, expected %s",
                                  paste(got, collapse = "/"), paste(exp, collapse = "/")))
add("resource", "bins from hybrid binning", n_bins, "inputs/bin_summary_HaLD_hybrid.txt",
    sprintf("204 subjects; %d before excluding 20", nrow(bins)))
add("resource", "MAGs passing quality filter", n_qf,
    "catalog_rebuild/cluster95_map_1383.csv",
    "CheckM2 dRep of 204 subjects (catalog_checkm2_204), via 97_rebuild_representatives_1383.R")
add("resource", "novel species (GTDB-Tk species unassigned)", n_novel,
    "tableS_catalog_9999.csv", "species representatives")
# strain-level contiguity and quality (Fig 1b), all 9,999 strain-level genomes
cat9 <- fread(file.path(FUN, "tableS_catalog_9999.csv"))
n_n50 <- cat9[N50 >= 5e5, .N]
say("  strains with N50 >= 500 kb      %d of %d (DECISION_RULES section 7: 2,549)", n_n50, nrow(cat9))
if (n_n50 != 2549) stop("strains with N50 >= 500 kb differ from DECISION_RULES section 7")
qt <- cat9[, .N, by = quality_tier][order(-N)]
add("resource", "strains with N50 >= 500 kb", n_n50, "tableS_catalog_9999.csv",
    sprintf("of %d strain-level genomes (%.0f%%)", nrow(cat9), 100 * n_n50 / nrow(cat9)))
add("resource", "strain quality tiers", paste(sprintf("%s %d", qt$quality_tier, qt$N), collapse = ", "),
    "tableS_catalog_9999.csv", "CheckM2; all strain-level genomes")
add("resource", "median N50, all strains (kb)", round(median(cat9$N50) / 1e3),
    "tableS_catalog_9999.csv", "all 9,999 strain-level genomes")
add("resource", "species in neither UHGG nor HRGM2", n_neither,
    "tableS_catalog_9999.csv", sprintf("%d of them GTDB unassigned", n_neither_novel))

## ------------------------------- 1c. what the N50 threshold selects ----
hr("1c. the N50 threshold (S02_n50_thresholds.R, Supp Fig S2)")
# 2026-11-25. Supp Fig S2 의 값이 등록부에 하나도 없었다. R1 이 문턱이 무엇을
# 걸러내는지 쓰려면 이 수들이 필요하고, 특히 **조성이 움직인다**는 사실이 필요하다.
# 안 움직인다고 쓰려던 초안이 있었는데 Bacillota 가 9 포인트 넘게 빠진다.
# S2c 는 선택이 안정되는 지점이 없다는 것을 보이려고 만든 패널이고 본문도 그렇게
# 써야 한다. 치우침에 대한 방어는 조성이 아니라 종 안 설계가 한다.
php <- fread(file.path(FUN, "figS2_threshold_phylum.csv"))
php <- php[thr_kb %in% c(0, 500)]
# 분모를 같이 적는다. "no threshold" 만으로는 9,999 균주 유전체 기준인지 15,757 MAG
# 기준인지 구별되지 않는다. S02 는 tableS_catalog_9999.csv 를 읽으므로 전자다
tot0   <- php[thr_kb == 0, sum(n)]
tot500 <- php[thr_kb == 500, sum(n)]
add("resource", "denominator for Supp Fig S2c",
    sprintf("strain-level genomes passing the threshold; %s at no threshold, %s at 500 kb",
            formatC(tot0, big.mark = ",", format = "d"),
            formatC(tot500, big.mark = ",", format = "d")),
    "figS2_threshold_phylum.csv",
    "read from tableS_catalog_9999.csv, so the base is the strain-level genomes, not the MAGs")
pw <- dcast(php, ph2 ~ thr_kb, value.var = c("pct", "n"))
setnames(pw, c("pct_0", "pct_500", "n_0", "n_500"), c("at0", "at500", "k0", "k500"))
if (nrow(pw) == 0L) stop("figS2_threshold_phylum.csv 에서 0 과 500 kb 를 못 찾았다")
# 차이는 원값이 아니라 **본문에 찍히는 반올림 값**에서 뺀다. 77.9 와 68.5 를 쓰면서
# 차이를 9.5 로 적으면 독자가 뺄셈을 해 보고 걸린다
pw[, `:=`(r0 = round(at0, 1), r500 = round(at500, 1))]
pw[, shift := r500 - r0]
say("  phylum composition, 0 kb -> 500 kb")
for (i in seq_len(nrow(pw))) {
  r <- pw[i]
  add("resource", sprintf("genomes retained, %s (%%)", r$ph2),
      sprintf("%.1f at no threshold, %.1f at 500 kb", r$r0, r$r500),
      "figS2_threshold_phylum.csv",
      sprintf(paste("Supp Fig S2c; %s of %s strain-level genomes at no threshold and",
                    "%s of %s at 500 kb; the composition shifts, so the species retained",
                    "are not a random sample of the catalogue"),
              formatC(r$k0, big.mark = ",", format = "d"),
              formatC(tot0, big.mark = ",", format = "d"),
              formatC(r$k500, big.mark = ",", format = "d"),
              formatC(tot500, big.mark = ",", format = "d")))
  say("    %-16s %5.1f -> %5.1f  (%+.1f)   %s -> %s", as.character(r$ph2),
      r$r0, r$r500, r$shift,
      formatC(r$k0, big.mark = ",", format = "d"),
      formatC(r$k500, big.mark = ",", format = "d"))
}
add("resource", "largest shift in phylum share, no threshold to 500 kb (points)",
    sprintf("%+.1f (%s)", pw[which.max(abs(shift)), shift],
            pw[which.max(abs(shift)), ph2]),
    "figS2_threshold_phylum.csv",
    "taken from the rounded shares above so the three numbers agree in the text")

mr <- fread(file.path(FUN, "figS2_min_strains.csv"))
if (!identical(sort(mr$min_strains), c(3L, 5L, 10L)))
  stop("figS2_min_strains.csv 에 3, 5, 10 이 다 있어야 한다. S02 를 먼저 돌릴 것")
for (i in seq_len(nrow(mr)))
  add("resource", sprintf("analysis set at 500 kb, %d or more strains per species",
                          mr$min_strains[i]),
      # comma() 는 S02 안에만 있는 함수다. 여기서는 formatC 를 쓴다
      sprintf("%d species, %s strains", mr$species[i],
              formatC(mr$strains[i], big.mark = ",", format = "d")),
      "figS2_min_strains.csv",
      "answers why not three; the species-level rule needs ten strains either way")

## ------------------- 1d. 조립 전략별 카탈로그와 분석 집합 (2026-12-16) ----
# Methods 에 hybrid 를 고른 이유가 한 줄도 없었다. 그리고 심사자가 할 수 있는
# 산술이 하나 있다. long-read-only 가 더 연속적이니 N50 >= 500 kb 를 넘는 유전체가
# 더 많을 것이고, 그러면 분석 집합이 더 컸을 수 있다는 것이다.
#
# **그 추측은 맞다.** 2026-12-16 에 세 전략에 논문과 같은 규칙을 적용해 확인했다.
# hybrid 가 이긴 것은 카탈로그의 폭이고(유전체와 species 수), 분석 집합 크기는
# 졌다. 트레이드오프를 숨기면 심사자가 직접 계산해서 지적한다.
#
# strategy_analysis_set.R 이 수를 계산해 CSV 로 쓰고 여기서는 읽기만 한다. 등록부가
# 직접 계산하게 하면 /kcgmSTO 마운트에 묶이고 같은 코드가 두 곳에 생긴다.
hr("1d. assembly strategies (strategy_analysis_set.R)")
f_str <- file.path(FUN, "strategy_analysis_set.csv")
if (!file.exists(f_str)) {
  say("  strategy_analysis_set.csv 가 없다. strategy_analysis_set.R 을 돌릴 것")
} else {
  st3 <- fread(f_str)
  need_st <- c("strategy", "strains", "species_all", "n50_median_kb",
               "pass_n50", "set_strains", "set_species", "set_subjects")
  if (!all(need_st %in% names(st3)))
    stop("strategy_analysis_set.csv 에 열이 없다: ",
         paste(setdiff(need_st, names(st3)), collapse = ", "))
  hy <- st3[strategy == "hybrid"]
  if (nrow(hy) != 1L) stop("strategy_analysis_set.csv 에 hybrid 행이 하나가 아니다")
  # hybrid 열이 논문 수치를 재현해야 세 전략의 절대 수를 쓸 수 있다. 재현하지
  # 못하면 규칙이 어긋난 것이므로 등록하지 않고 멈춘다. 앞선 판이 균주 수준
  # 유전체를 "피험자 x species 당 하나" 로 정의해 15,745 를 냈던 적이 있다
  EXP_ST <- c(strains = 9999L, pass_n50 = 2549L, set_strains = 1909L,
              set_species = 138L)
  bad <- names(EXP_ST)[vapply(names(EXP_ST),
                              function(nm) !isTRUE(hy[[nm]] == EXP_ST[[nm]]),
                              TRUE)]
  if (length(bad))
    stop(sprintf(paste("strategy_analysis_set.csv 의 hybrid 열이 논문 수치와 다르다 (%s).",
                       "규칙이 어긋났으므로 세 전략의 절대 수를 등록하지 않는다"),
                 paste(bad, collapse = ", ")))
  say("  hybrid 가 9,999 / 2,549 / 1,909 / 138 을 재현한다. 세 전략을 등록한다")

  for (i in seq_len(nrow(st3))) {
    r <- st3[i]
    add("resource", sprintf("%s assembly, catalogue", r$strategy),
        sprintf("%s strain-level genomes in %s species",
                format(r$strains, big.mark = ","),
                format(r$species_all, big.mark = ",")),
        "strategy_analysis_set.csv",
        sprintf(paste("the same 204 subjects assembled this way, dereplicated at 99%% and 95%%",
                      "with the same thresholds; median N50 %d kb"),
                r$n50_median_kb))
    add("resource", sprintf("%s assembly, analysis set", r$strategy),
        sprintf("%s strains in %d species from %d subjects",
                format(r$set_strains, big.mark = ","), r$set_species,
                r$set_subjects),
        "strategy_analysis_set.csv",
        sprintf(paste("N50 >= 500 kb (%s of %s genomes, %.1f%%), then species with at",
                      "least five such strains; the same rule as the main analysis set"),
                format(r$pass_n50, big.mark = ","),
                format(r$strains, big.mark = ","),
                100 * r$pass_n50 / r$strains))
    say("  %-6s 카탈로그 %s / %s, 분석 집합 %s / %d",
        r$strategy, format(r$strains, big.mark = ","),
        format(r$species_all, big.mark = ","),
        format(r$set_strains, big.mark = ","), r$set_species)
  }

  lo_ <- st3[strategy == "long"]
  if (nrow(lo_) == 1L)
    add("resource", "hybrid against long-read-only, the trade-off Methods must state",
        sprintf(paste("hybrid recovers %s more genomes and %d more species;",
                      "long-read-only would have given %s more strains and %d more",
                      "species in the analysis set"),
                format(hy$strains - lo_$strains, big.mark = ","),
                hy$species_all - lo_$species_all,
                format(lo_$set_strains - hy$set_strains, big.mark = ","),
                lo_$set_species - hy$set_species),
        "strategy_analysis_set.csv",
        paste("DO NOT write that hybrid gives the larger analysis set: it does not.",
              "The catalogue was built once as a resource shared with the other",
              "analyses rather than optimised for this one, and that is the reason",
              "to give. A reviewer can do this arithmetic from Supplementary Table S2"))
}

## ------------------------------------------------------------ 2. counts ----
hr("2. element and defence counts")
add("counts", "transposase per Mb, median", round(median(d$internal_IS), 2),
    "phase5_analysis_table_bakta.csv", "Bakta; Prokka gave 6.59")
add("counts", "integrase per Mb, median", round(median(d$integrase_per_Mb), 2),
    "phase5_analysis_table_bakta.csv", "Bakta; Prokka gave 2.96")
add("counts", "prophage per genome, mean", round(mean(d$n_provirus), 2),
    "phase5_analysis_table_bakta.csv", "geNomad default; pig gut study reports 1.43")
add("counts", "prophage carriage (%)", round(100 * mean(d$n_provirus > 0)),
    "phase5_analysis_table_bakta.csv")
add("counts", "ICE carriage (%)", round(100 * mean(d$ice_sys > 0)),
    "phase5_analysis_table_bakta.csv", "CONJScan wholeness >= 0.7; literature 10-25%")
add("counts", "defence genes per Mb, median", round(median(d$defence), 2),
    "phase5_analysis_table_bakta.csv")
add("counts", "anti-defence per genome, mean", round(mean(d$adf_sys), 2),
    "phase5_analysis_table_bakta.csv", "AntiDefenseFinder; RefSeq study 1.92")
add("counts", "anti-defence carriage (%)", round(100 * mean(d$adf_sys > 0)),
    "phase5_analysis_table_bakta.csv")
add("counts", "plasmids", "not analysed", "see Methods",
    "binning does not recover plasmid contigs; 93% of the most contiguous genomes had none")
for (i in seq_along(R)) if (i > length(R) - 9)
  say("  %-38s %s", R[[i]]$item, R[[i]]$value)

## ------------------------------------------------- 3. the three relations ----
hr("3. the three relations, within species")
sep <- fread(file.path(FUN, "phase5_separate_estimates_bakta.csv"))
for (i in seq_len(nrow(sep))) {
  r <- sep[i]
  add("relations", sprintf("%s ~ %s", r$outcome, r$exposure),
      sprintf("%+.4f (se %.4f), p_adj %.2g", r$beta, r$se, r$p_adj),
      "phase5_separate_estimates_bakta.csv",
      "lmer, adjusted for genome size, completeness, log10 N50, (1|species)")
  say("  %-34s %+.4f (p_adj %.2g)", sprintf("%s ~ %s", r$outcome, r$exposure),
      r$beta, r$p_adj)
}

da <- fread(file.path(FUN, "fig4_defadf_bakta.csv"))
add("relations", "adf ~ defence",
    sprintf("%+.4f (se %.4f), p %.2g", da$beta, da$se, da$p), "fig4_defadf_bakta.csv",
    "same lmer; unadjusted, outside the six-test BH family")
add("relations", "adf ~ defence, standardized",
    sprintf("%+.3f SD (%.3f to %.3f)", da$beta_std, da$lo_std, da$hi_std),
    "fig4_defadf_bakta.csv", "outcome and exposure scaled over the analysis set")
say("  %-34s %+.4f (p %.2g)", "adf ~ defence", da$beta, da$p)

## --------------------------------------------------- 3b. defence islands ----
hr("3b. defence islands")
say("  from phase3_defence_islands_bakta.R; the Prokka run is superseded")
isl <- fread(file.path(FUN, "phase3_defence_islands_bakta.csv"))
ic  <- fread(file.path(FUN, "phase3_island_counts_bakta.csv"))
ie  <- fread(file.path(FUN, "phase3_island_estimates_bakta.csv"))
pos <- fread(file.path(P2, "defence_positions_bakta.tsv"))

add("islands", "definition", "3 or more defence systems on one contig, <= 10 kb apart",
    "phase3_defence_islands_bakta.R")
add("islands", "islands", sprintf("%d in %d genomes", nrow(isl), uniqueN(isl$genome_id)),
    "phase3_defence_islands_bakta.csv")
add("islands", "island carriage (%)", round(100 * mean(ic$n_islands > 0)),
    "phase3_island_counts_bakta.csv")
add("islands", "defence systems in an island (%)",
    round(100 * sum(isl$n_sys) / nrow(pos), 1), "phase3_defence_islands_bakta.csv",
    sprintf("%d of %d system spans; Beavogui 2024 about 11%%", sum(isl$n_sys), nrow(pos)))
add("islands", "island size, median",
    sprintf("%g systems, %.1f kb", median(isl$n_sys), median(isl$span) / 1e3),
    "phase3_defence_islands_bakta.csv")
add("islands", "island count vs N50 (Spearman)",
    sprintf("%+.3f", cor(ic$N50, ic$n_islands, method = "spearman")),
    "phase3_island_counts_bakta.csv")

# 2026-11-25. Supp Fig S4a 의 유형별 비율이 계획서에만 있고 등록부에 없었다. 본문이
# 그 패널의 점선(전체 10.9%)만 인용할 수 있었던 이유다. 유형을 쓰면 섬이라는 현상이
# 방어 유형을 가린다는 것이 보인다. CRISPR-Cas 가 가장 낮다
icat <- fread(file.path(FUN, "fig2_island_categories.csv"))
need_ic <- c("cat", "all", "in_island", "pct_in_island")
if (!all(need_ic %in% names(icat)))
  stop("fig2_island_categories.csv 에 열이 없다: ",
       paste(setdiff(need_ic, names(icat)), collapse = ", "))
setorder(icat, pct_in_island)
say("  유형별 섬 안 비율")
for (i in seq_len(nrow(icat))) {
  r <- icat[i]
  add("islands", sprintf("%s systems inside an island (%%)", r$cat),
      sprintf("%.1f", r$pct_in_island), "fig2_island_categories.csv",
      sprintf("%s of %s systems of this type; Supp Fig S4a, where the dashed line is the %.1f%% across all types",
              format(r$in_island, big.mark = ","), format(r$all, big.mark = ","),
              100 * sum(icat$in_island) / sum(icat$all)))
  say("    %-14s %5.1f%%  (%s / %s)", r$cat, r$pct_in_island,
      format(r$in_island, big.mark = ","), format(r$all, big.mark = ","))
}
add("islands", "range of the island share across defense types (%)",
    sprintf("%.1f in %s to %.1f in %s", icat$pct_in_island[1], icat$cat[1],
            icat$pct_in_island[nrow(icat)], icat$cat[nrow(icat)]),
    "fig2_island_categories.csv",
    "quoted when the text says that the overall share hides a difference between types")
for (i in seq_len(nrow(ie))) {
  r <- ie[i]
  add("islands", sprintf("%s ~ island density", r$outcome),
      sprintf("%+.4f (se %.4f), p_adj %.2g", r$beta, r$se, r$p_adj),
      "phase3_island_estimates_bakta.csv",
      "same lmer as the relations; BH within the four island models, a separate family")
  say("  %-34s %+.4f (se %.4f, p_adj %.2g)",
      sprintf("%s ~ island density", r$outcome), r$beta, r$se, r$p_adj)
}

## -------------------------------------------------------- 4. interaction ----
hr("4. interaction test")
say("  values from bakta_recompute_all.R; recorded here for traceability")
# 2026-11-23. 여기 있던 네 줄(internal slope, external slope, interaction p,
# verdict)을 지웠다. 전부 bakta_recompute_all.R 로그 출처였고, 아래 루프가 같은
# 값을 fig4_interaction_bakta.csv 에서 CI 와 se 까지 붙여 등록한다. 로그 쪽은
# 어느 class 와 어느 elements 인지가 항목명에 없어 더 나쁜 사본이었다.
#
# N50 >= 1 Mb 민감도("same sign, p 3.5e-07")도 여기서 뺐다. phase5_interaction.R
# 로그 출처이고 **Prokka 표에서 계산한 값**이다. 원고가 쓰지 않는 표의 수를
# interaction 절에 두면 인용 가능한 것으로 읽힌다. discarded 절로 옮겼다.
ia <- fread(file.path(FUN, "fig4_interaction_bakta.csv"))
# 상호작용 p 는 두 행에 같은 값으로 들어 있으므로 한 번만 등록한다
add("interaction", "interaction p, internal against external",
    sprintf("%.3g", unique(ia$p_interaction)[1]), "fig4_interaction_bakta.csv",
    "the interaction test behind Fig 4; the two slopes are registered below, each labelled with its class and element set")
add("interaction", "verdict", "opposite to the selective-filtering prediction",
    "fig4_interaction_bakta.csv",
    "internal is positive while external is not distinguishable from zero")
for (i in seq_len(nrow(ia))) {
  r <- ia[i]
  add("interaction", sprintf("%s slope with CI (%s)", r$class, r$elements),
      sprintf("%+.4f (se %.4f, %.4f to %.4f), p %.2g", r$slope, r$se, r$lo, r$hi, r$p_slope),
      "fig4_interaction_bakta.csv",
      "outcome in SD within measure, per defence gene per Mb; external SE from vcov")
}

## ----------------------------------------------- 4b. standardised effects ----
hr("4b. standardised coefficients")
st <- fread(file.path(FUN, "fig4_std_effects_bakta.csv"))
for (i in seq_len(nrow(st))) {
  r <- st[i]
  add("standardised", sprintf("%s ~ %s", r$outcome, r$exposure),
      sprintf("%+.3f SD (se %.3f, %.3f to %.3f), p %.2g",
              r$beta_std, r$se_std, r$lo_std, r$hi_std, r$p_std),
      "fig4_std_effects_bakta.csv",
      "outcome and exposure scaled over the analysis set; same lmer; p is unadjusted")
  say("  %-34s %+.3f SD  p %.2g", sprintf("%s ~ %s", r$outcome, r$exposure),
      r$beta_std, r$p_std)
}

## ------------------------------------------ 4c. Mundlak (primary, 2026-09-23) ----
hr("4c. Mundlak within / between (primary estimator, DECISION_RULES section 11)")
say("  sections 3, 3b, 4 and 4b are random-intercept values, kept as the original")
say("  model under DECISION_RULES section 10")
mu <- fread(file.path(FUN, "mundlak_effects_bakta.csv"))
for (i in seq_len(nrow(mu))) {
  r <- mu[i]
  add("mundlak", sprintf("%s ~ %s", r$outcome, r$exposure),
      sprintf("within %+.4f (p_adj %.2g), %+.3f SD; between %+.3f SD; meta %+.3f [%.3f, %.3f] %d/%d; %s",
              r$within, r$within_padj, r$within_std, r$between_std,
              r$meta, r$meta_lo, r$meta_hi, r$meta_pos, r$meta_k, r$verdict),
      "mundlak_effects_bakta.csv", "123_mundlak.R; verdict by DECISION_RULES section 11")
  say("  %-28s within %+.3f SD  between %+.3f SD  %s",
      sprintf("%s ~ %s", r$outcome, r$exposure), r$within_std, r$between_std, r$verdict)
}
# 2026-11-23. 여기 있던 블록을 지웠다. `mi[component == cp]` 가 노출변수 넷을 모두
# 담는데 exposure 로 거르지 않아서, sprintf 가 벡터를 받아 한 항목 이름 아래 네 줄이
# 생겼다. 어느 노출변수인지 구별할 수 없었다. 7d 절이 exposure 와 보정 P 를 붙여
# 다시 등록한다.
if (FALSE) {
mi <- fread(file.path(FUN, "mundlak_interaction_bakta.csv"))
for (cp in c("within", "between")) {
  r <- mi[component == cp]
  add("mundlak", sprintf("interaction, %s component", cp),
      sprintf("internal %+.4f, external %+.4f, p %.2g",
              r[class == "internal", slope], r[class == "external", slope],
              unique(r$p_interaction)),
      "mundlak_interaction_bakta.csv",
      if (cp == "within") "section 3 reading: classes not distinguished"
      else "the random-intercept 'opposite' result comes from this component")
}
}  # end if (FALSE)
mc <- fread(file.path(FUN, "mundlak_cargo_bakta.csv"))
for (i in seq_len(nrow(mc))) {
  r <- mc[i]
  add("mundlak", sprintf("cargo check, %s, %s", r$outcome, r$set),
      sprintf("within %+.4f (se %.4f), p %.2g", r$within, r$within_se, r$within_p),
      # 2026-11-24. 주석이 "(Fig 4b)" 였는데 이 값은 Fig 5b 다. Fig 4b 는 요소 안
      # anti-defense 의 유형 구성이고 여기와 아무 관계가 없다. 인용할 때 잘못 집는다
      "mundlak_cargo_bakta.csv",
      "gene counts per Mb for all three sets; this is Fig 5b, not Fig 4b")
}
ms <- fread(file.path(FUN, "mundlak_sensitivity_bakta.csv"))
for (i in seq_len(nrow(ms[(outcome == "external_ICE" & exposure == "adf") |
                          (outcome == "external_prophage" & exposure == "defence")]))) {
  r <- ms[(outcome == "external_ICE" & exposure == "adf") |
          (outcome == "external_prophage" & exposure == "defence")][i]
  add("mundlak", sprintf("sensitivity, %s ~ %s, %s", r$outcome, r$exposure, r$set),
      sprintf("within %+.4f (se %.4f), p %.2g; %d strains", r$within, r$within_se,
              r$within_p, r$n), "mundlak_sensitivity_bakta.csv", "sections 7 and 8-4")
}
add("mundlak", "sign changes across sensitivity sets",
    sprintf("%d (%s)", ms[sign(within) != sign(base), .N],
            paste(ms[sign(within) != sign(base), sprintf("%s ~ %s at %s", outcome, exposure, set)],
                  collapse = "; ")),
    "mundlak_sensitivity_bakta.csv", "8-4; the flipped cell was not detected in the primary set")
mis <- fread(file.path(FUN, "mundlak_interaction_sensitivity_bakta.csv"))
add("mundlak", "interaction within component across sensitivity sets",
    paste(sprintf("%s p %.2g", mis$set, mis$p_within), collapse = "; "),
    "mundlak_interaction_sensitivity_bakta.csv", "not distinguished in every set")

## ------------------------------- 4d. conjugation systems: what they are ----
# CONJScan 이 찾은 것은 접합 시스템이고, 그 안에 세 종류가 섞여 있다. T4SS 는 접합
# 기구를 갖춰 스스로 옮겨가고, MOB 는 relaxase 만 있어 남의 기구를 빌려야 하며,
# dCONJ 는 기구가 손상된 것이다. "conjugative element" 라는 이름이 이 집합보다
# 좁아서 2026-10-24 에 "conjugation system" 으로 바꿨다. 주 결과가 T4SS 만으로도
# 남는지는 민감도로 보인다.
hr("4d. conjugation system composition and the T4SS sensitivity")
f_spn <- file.path(FUN, "check_span_models.csv")
f_t4  <- file.path(FUN, "check_t4ss_sensitivity.csv")

if (file.exists(f_spn)) {
  spn <- fread(f_spn)
  g <- spn[, .N, by = grp][order(-N)]
  g[, pct := round(100 * N / sum(N))]
  add("conjugation", "span composition by CONJScan model family",
      paste(sprintf("%s %d (%d%%)", g$grp, g$N, g$pct), collapse = "; "),
      "check_span_models.csv",
      "T4SS self-transmissible, MOB relaxase only (mobilizable), dCONJ decayed")
  add("conjugation", "spans used", nrow(spn), "check_span_models.csv")
  say("  span composition  %s", paste(sprintf("%s %d", g$grp, g$N), collapse = ", "))
} else {
  say("  check_span_models.csv not found; run check_span_models.R")
}

# 2026-12-06. 접합 보유량에는 **두 단위**가 있고, 둘을 섞으면 분모가 어긋난다.
#
#   시스템  wholeness >= 0.7 을 통과한 CONJScan 시스템. 본문의 external_ICE 열과
#           T4SS 민감도 적합이 쓰는 단위다
#   구간    한 시스템의 첫 유전자부터 마지막 유전자까지의 범위. 100 kb 를 넘는 것을
#           버린 뒤 남은 것이고, 위치 판정에만 쓴다
#
# 한 시스템이 여러 contig 에 흩어지면 구간이 안 잡히거나 쪼개지므로 구간 기준이
# 늘 더 작다. 그래서 보유 유전체가 489(시스템) 대 453(구간), T4SS 보유가
# 336(시스템) 대 326(구간)으로 갈린다. 네 수가 등록부에 없어서 본문이 T4SS
# 민감도 문단(시스템 기준 적합)에 326(구간 기준)을 적고 있었다. 네 수를 단위와
# 함께 한자리에 둔다.
f_an2 <- file.path(FUN, "phase5_analysis_table_bakta.csv")
f_sys <- file.path(ROOT, "phase2", "conjscan_bakta_systems.tsv")
if (file.exists(f_an2) && file.exists(f_sys) && file.exists(f_spn)) {
  d2 <- fread(f_an2)
  sy <- fread(f_sys)[wholeness >= 0.7][genome_id %in% d2$genome_id]
  sy[, grp := fifelse(grepl("/MOB$", model), "MOB",
            fifelse(grepl("/T4SS_", model), "T4SS",
            fifelse(grepl("/dCONJ_", model), "dCONJ", "other")))]
  sp2 <- fread(f_spn)
  n_sys_any <- uniqueN(sy$genome_id)
  n_sys_t4  <- uniqueN(sy[grp == "T4SS", genome_id])
  n_spn_any <- uniqueN(sp2$genome_id)
  n_spn_t4  <- uniqueN(sp2[grp == "T4SS", genome_id])
  add("conjugation", "genomes carrying a conjugation system, by unit",
      sprintf("%d counted as systems, %d counted as spans", n_sys_any, n_spn_any),
      "conjscan_bakta_systems.tsv + check_span_models.csv",
      "the system count is the one the external_ICE column and every model in the paper use; the span count is smaller because a system scattered across contigs yields no usable span")
  add("conjugation", "genomes carrying a type IV secretion system, by unit",
      sprintf("%d counted as systems, %d counted as spans", n_sys_t4, n_spn_t4),
      "conjscan_bakta_systems.tsv + check_span_models.csv",
      "quote the system count beside the T4SS sensitivity estimate, which is fitted on systems; the span count belongs with the 850 spans")
  say("  보유 유전체   시스템 %d, 구간 %d", n_sys_any, n_spn_any)
  say("  T4SS 보유     시스템 %d, 구간 %d", n_sys_t4, n_spn_t4)
} else {
  say("  보유 유전체 수를 건너뛴다 (입력 부족)")
}

if (file.exists(f_t4)) {
  t4 <- fread(f_t4)
  for (i in seq_len(nrow(t4))) {
    r <- t4[i]
    add("conjugation", sprintf("T4SS sensitivity, %s", r$set),
        sprintf("within %+.3f (%.3f to %.3f); between %+.3f; t %.1f",
                r$within, r$lo, r$hi, r$between, r$t),
        "check_t4ss_sensitivity.csv",
        "Mundlak, same covariates as section 4c; outcome is the element measure")
    say("  %-34s within %+.3f [%+.3f, %+.3f]", r$set, r$within, r$lo, r$hi)
  }
  # the paper column must reproduce the main result, or the comparison is not
  # on the same scale and must not be quoted
  pap <- t4[grepl("paper column", set), within]
  mn  <- mu[outcome == "external_ICE" & exposure == "adf", within_std]
  if (length(pap) == 1L && abs(pap - mn) >= 0.01)
    stop(sprintf("T4SS sensitivity does not reproduce the main result: %+.3f against %+.3f",
                 pap, mn))
  aa <- t4[set == "systems per Mb, all"]; bb <- t4[set == "systems per Mb, T4SS only"]
  if (nrow(aa) == 1L && nrow(bb) == 1L)
    add("conjugation", "main result restricted to self-transmissible systems",
        sprintf("%+.3f [%.3f, %.3f] against %+.3f [%.3f, %.3f] for all systems",
                bb$within, bb$lo, bb$hi, aa$within, aa$lo, aa$hi),
        "check_t4ss_sensitivity.csv",
        if (bb$lo > 0) "the interval excludes zero; the result does not rest on MOB"
        else "the interval includes zero; the result rests on MOB")
} else {
  say("  check_t4ss_sensitivity.csv not found; run check_t4ss_sensitivity.R")
}

## -------------------------------------------------------- 5. localisation ----
hr("5. localisation")
adl <- fread(file.path(FUN, "bakta_adf_location.csv"))
dfl <- fread(file.path(FUN, "bakta_defence_location.csv"))
ice <- fread(file.path(FUN, "bakta_ice_intervals.csv"))
ice[, len := end - start]

add("localisation", "ICE span cap applied (kb)", 100,
    "bakta_location_analysis.R", "6.6% of spans exceeded this; median after cap 14.5 kb")
add("localisation", "ICE spans used", nrow(ice), "bakta_ice_intervals.csv")

# 2026-11-16. 프로파지 쪽에는 길이 규칙을 걸지 않았다. Methods 가 그 비대칭을
# 설명하면서 아래 숫자들을 쓰므로 여기 등록한다. geNomad 는 경계를 내놓는 도구라
# 구간이 도구의 판정이고, 접합 span 은 우리가 유전자 처음과 끝으로 만든 것이다.
# 밀도 검사는 긴 호출이 유전자가 빈약한지 본 것이고, 빈약하지 않았다.
f_pv <- file.path(FUN, "check_prophage_spans.csv")
if (file.exists(f_pv)) {
  pvs <- fread(f_pv)
  n_over <- pvs[span > 100000, .N]
  add("localisation", "prophage spans (analysis set)", nrow(pvs),
      "check_prophage_spans.csv", "no length rule applied")
  add("localisation", "prophage spans over 100 kb", n_over,
      "check_prophage_spans.csv",
      sprintf("%.2f%% of spans; the conjugation figure is 6.6%%",
              100 * n_over / nrow(pvs)))
  add("localisation", "prophage span median (kb)",
      round(median(pvs$span) / 1000, 1), "check_prophage_spans.csv",
      sprintf("95th percentile %.1f kb, maximum %.1f kb",
              quantile(pvs$span, 0.95) / 1000, max(pvs$span) / 1000))
  add("localisation", "prophage coding density (CDS per 10 kb)",
      round(median(pvs$dens), 1), "check_prophage_spans.csv",
      sprintf("spans over 100 kb %.1f; Spearman with length %+.3f",
              median(pvs[span > 100000, dens]),
              suppressWarnings(cor(log10(pvs$span), pvs$dens,
                                   method = "spearman"))))
  say("  prophage spans %d, over 100 kb %d (%.2f%%), median density %.1f",
      nrow(pvs), n_over, 100 * n_over / nrow(pvs), median(pvs$dens))
} else {
  say("  check_prophage_spans.csv not found; run check_prophage_spans.R")
}
ma <- adl[ok == TRUE]; md <- dfl[ok == TRUE]
add("localisation", "anti-defence inside an element (%)",
    sprintf("%.1f", 100 * mean(ma$inside)), "bakta_adf_location.csv",
    sprintf("%d of %d judgeable", ma[inside == TRUE, .N], nrow(ma)))
add("localisation", "defence inside an element (%)",
    sprintf("%.1f", 100 * mean(md$inside)), "bakta_defence_location.csv",
    sprintf("%d of %d judgeable", md[inside == TRUE, .N], nrow(md)))
split3 <- function(x) {
  n <- nrow(x); ins <- x[ok == TRUE & inside == TRUE, .N]; okn <- x[ok == TRUE, .N]
  sprintf("inside %.0f%%, outside same contig %.0f%%, not placeable %.0f%% (of %d)",
          100 * ins / n, 100 * (okn - ins) / n, 100 * (n - okn) / n, n)
}
add("localisation", "anti-defence genes, three-way split", split3(adl),
    "bakta_adf_location.csv", "Fig 3a; denominator is every gene, not only the placeable")
add("localisation", "defence genes, three-way split", split3(dfl),
    "bakta_defence_location.csv", "Fig 3a; denominator is every gene, not only the placeable")
# 2026-11-23. 여기 있던 일곱 줄을 지웠다. 전부 로그 출처였고 7d 절이 같은 값을
# 파일에서 다시 계산해 등록한다. 두 벌이 남아 있으면 인용할 때 잘못 집는다.
# 지운 것: anti-defence/defence vs chance 두 줄, 밀도 세 줄, 요소 안 개수 두 줄.
# 그 중 "anti-defence inside an ICE 254" 는 **어느 정의로도 재현되지 않는 값**이라
# 되살리지 않는다 (check_numbers.R, 2026-11-23).

byt <- merge(ma[, .(judgeable = .N), by = type],
             ma[inside == TRUE, .(inside = .N), by = type],
             by = "type", all.x = TRUE)
byt[is.na(inside), inside := 0L]
byt[, pct := round(100 * inside / judgeable, 1)]
# 문턱 20 은 Fig 3d 가 쓰는 값이다 (120_fig3_localisation.R 의 MIN_JUDGEABLE).
# 2026-11-04 까지 여기는 10 이었고 그림은 20 이어서, 이 표에 그림에 없는 두 유형이
# 더 들어 있었다. 같은 분해를 두 문턱으로 자르면 문서가 그림과 어긋난다.
for (i in seq_len(nrow(byt))) if (byt$judgeable[i] >= 20)
  add("localisation", sprintf("%s inside an element (%%)", narp(byt$type[i])),
      byt$pct[i], "bakta_adf_location.csv",
      sprintf("%d of %d judgeable", byt$inside[i], byt$judgeable[i]))
print(byt[judgeable >= 10][order(-judgeable)][
      , .(type = narp(type), judgeable, inside, pct)])

## --------------------- 5b1. 100 kb 규칙이 버린 접합 구간 ----
# 2026-12-02. R3 이 남은 850 만 적고 버린 수를 적지 않는다. 분모 없이 남은 수만
# 쓰면 규칙의 크기를 독자가 모른다. 그리고 `bakta_ice_intervals.csv` 는 이미 자른
# 판이라 저장된 파일 어디에도 자르기 전 수가 없었다. S04_element_spans.R 이
# 2026-12-02 부터 이 파일을 남긴다.
f_spc <- file.path(FUN, "figS_element_span_counts.csv")
if (!file.exists(f_spc)) {
  say("  figS_element_span_counts.csv 가 없다. S04_element_spans.R 을 먼저 돌릴 것")
} else {
  spc <- fread(f_spc)
  add("localisation", "conjugation spans built before the length rule", spc$built[1],
      "figS_element_span_counts.csv",
      sprintf("one span per system and contig, from the first to the last system gene; the rule discards spans over %s bp whole rather than truncating them",
              format(spc$max_span_bp[1], big.mark = ",")))
  add("localisation", "conjugation spans discarded by the length rule",
      sprintf("%d of %d", spc$discarded[1], spc$built[1]),
      "figS_element_span_counts.csv",
      sprintf("median %.1f kb, longest %.2f Mb; quote this beside the retained count, never the retained count alone",
              spc$disc_median_kb[1], spc$longest_mb[1]))
  add("localisation", "conjugation spans retained", spc$kept[1],
      "figS_element_span_counts.csv",
      sprintf("median %.1f kb", spc$kept_median_kb[1]))
  say("  접합 구간 %d 중 %d 버리고 %d 남음", spc$built[1], spc$discarded[1], spc$kept[1])
}

## ----------------------------- 5b2. IS 계수가 조립을 타는가 ----
# 2026-12-02. Prokka 대 Bakta 비교 시트를 뺀 자리를 이 수 하나가 대신한다.
# 이름으로 센 값이 조립 연속성을 타지 않는다는 것이 심사자에게 할 답이고,
# 두 번째 도구가 필요 없다. 분석표의 internal_IS 가 Bakta 산물이라는 것은
# check_is_source.R 이 확인했다 (1,878 유전체, 최대 절대차 5.7e-14).
if (all(c("internal_IS", "N50") %in% names(d))) {
  .z <- d[is.finite(internal_IS) & is.finite(N50)]
  add("resource", "IS genes per Mb vs contig N50 (Spearman)",
      sprintf("%+.3f", cor(.z$N50, .z$internal_IS, method = "spearman")),
      "phase5_analysis_table_bakta.csv",
      sprintf("%d genomes; a gene-name count would report contiguity rather than load if the annotation missed genes unevenly",
              nrow(.z)))
  say("  IS/Mb vs N50 Spearman %+.3f (%d genomes)",
      cor(.z$N50, .z$internal_IS, method = "spearman"), nrow(.z))
} else {
  say("  internal_IS 또는 N50 열이 없어 조립 상관을 건너뛴다")
}

## ------------------------------------------- 5c. 종별 위치 판정 (S4) ----
# 2026-11-25. Supp Table S4 의 by_species 시트가 R3 에 쓸 다섯 수를 들고 있는데
# 등록부에 없었다. 읽을 수 있는 종 수, 그 종들의 중앙값, 자기 기댓값을 넘는 종 수다.
# **이 셋이 있어야 "통합값이 몇몇 종이 끌어올린 것이 아니다" 를 종 수준에서 말할 수
# 있다.** 통합값만으로는 같은 주장을 할 수 없다.
f_bsp <- file.path(FUN, "bakta_location_by_species.csv")
if (!file.exists(f_bsp)) {
  say("  bakta_location_by_species.csv 가 없다. bakta_location_analysis.R 을 돌릴 것")
} else {
  bsp <- fread(f_bsp)
  need_b <- c("gene_set", "genes_judgeable", "observed_pct", "expected_pct", "readable")
  if (!all(need_b %in% names(bsp)))
    stop("bakta_location_by_species.csv 에 열이 없다: ",
         paste(setdiff(need_b, names(bsp)), collapse = ", "))
  # 2026-11-25. 철자를 박아 넣었다가 한 행도 안 맞아 이 절이 조용히 건너뛰어졌다.
  # 이 파일은 defence 로 쓰고 다른 파일은 defense 로 쓴다. 값에서 읽는다
  bsp[, readable := as.logical(readable)]
  gsets <- sort(unique(bsp$gene_set))
  if (!length(gsets) || !any(grepl("defen[cs]e", gsets)))
    stop("bakta_location_by_species.csv 의 gene_set 값을 알 수 없다: ",
         paste(gsets, collapse = ", "))
  if (!bsp[, any(readable, na.rm = TRUE)])
    stop("bakta_location_by_species.csv 에 readable 이 참인 행이 없다. ",
         "bakta_location_analysis.R 의 MIN_GENES 규칙을 확인할 것")
  MIN_G <- min(bsp[readable == TRUE, genes_judgeable])
  # anti- 가 붙은 것을 먼저 둔다
  gsets <- c(grep("^anti", gsets, value = TRUE), grep("^anti", gsets, value = TRUE, invert = TRUE))
  for (gs in gsets) {
    z <- bsp[gene_set == gs & readable == TRUE]
    if (!nrow(z)) { say("  %s: readable species none", gs); next }
    lab <- gsub("defence", "defense", gs)   # 본문 철자에 맞춘다
    over <- z[observed_pct > expected_pct, .N]
    add("localisation", sprintf("%s, species readable at the per-species rule", lab),
        nrow(z), "bakta_location_by_species.csv",
        sprintf("species with at least %d placeable genes of this set; the rule is fixed in bakta_location_analysis.R",
                MIN_G))
    add("localisation", sprintf("%s, median of the per-species inside percentage (%%)", lab),
        sprintf("%.1f", median(z$observed_pct)), "bakta_location_by_species.csv",
        sprintf("across the %d readable species; compare with the pooled value, which weights species by gene count",
                nrow(z)))
    add("localisation", sprintf("%s, species above their own expected percentage", lab),
        sprintf("%d of %d", over, nrow(z)), "bakta_location_by_species.csv",
        "each species compared against the percentage expected from its own element coverage, not against a common value")
    say("  %-13s readable %3d, median %5.1f%%, above own expectation %3d",
        lab, nrow(z), median(z$observed_pct), over)
  }
}

## ------------------------- 5e. Fig 6a 에서 빠진 종 ----
# 2026-12-06. R6 이 쓰는 분모가 왜 61 이 아닌지 본문이 말해야 하고, 그 수가
# 등록부에 없었다.
#
# **방향을 바로잡는다.** 이 모형은 lm(external_ICE ~ adf + 공변량) 이다. 접합
# 보유량이 결과변수이고 anti-defense 가 노출이다. 빠진 종에서 상수인 것은
# **결과변수**다. 앞 판에 "노출이 0 으로 상수" 라고 적었던 것은 틀렸다.
# 노출 쪽은 멀쩡해서 그 종들 대부분에서 anti-defense 가 변한다. 자료가 얕아서가
# 아니다.
#
# **빠지는 사유가 둘이고 묶으면 안 된다.**
#   (1) 門 규칙. 2026-12-06 부터 125_fig5_inputs.R 이 접합 보유량을 쓰는 species
#       수준 모형에서 Actinomycetota 를 적합 전에 뺀다. 그 門에서 T4SS 가 한 건도
#       검출되지 않아 남는 신호가 relaxase 몇 건뿐이고, 그것을 접합 보유량이라고
#       부를 수 없다. 이 부류는 결과변수가 0 이라서 빠지는 것이 아니다. 실제로
#       Collinsella sp959596505 는 14 균주 중 2 균주가 relaxase 를 갖는다.
#       앞 판은 이 종을 BH 생존 목록에 named species 로 싣고 있었다.
#   (2) 결과변수가 상수. 어느 균주에서도 접합 시스템이 검출되지 않아 기울기가
#       정의되지 않는다. 이쪽은 Gram 양성 모형이 실제로 맞는 門에서 나온 관찰이다.
# 두 사유를 따로 등록한다. 합쳐서 "빠진 12종" 으로만 적으면 본문이 (1) 을 (2) 로
# 읽게 된다.
f_sl6 <- file.path(FUN, "tableS_species_slopes.csv")
if (!file.exists(f_sl6)) {
  say("  tableS_species_slopes.csv 가 없다. 종별 기울기를 건너뛴다")
} else {
  sl6 <- fread(f_sl6)
  if (!all(c("species_cluster", "adf_conjugation_slope") %in% names(sl6))) {
    say("  tableS_species_slopes.csv 에 기울기 열이 없다")
  } else {
    n_all <- nrow(sl6)
    n_est <- sl6[!is.na(adf_conjugation_slope), .N]
    ms    <- sl6[is.na(adf_conjugation_slope)]
    add("fig6", "species eligible for the per-species slopes", n_all,
        "tableS_species_slopes.csv",
        "species of the analysis set with at least ten strains")
    add("fig6", "species entering the anti-defense against conjugation panel",
        sprintf("%d of %d", n_est, n_all), "tableS_species_slopes.csv",
        "two separate reasons remove the rest; they are registered below and must not be merged")
    if (!"phylum" %in% names(ms)) stop("tableS_species_slopes.csv 에 phylum 열이 없다")

    DROP_PHY <- "Actinomycetota"
    ms_rule <- ms[phylum %in% DROP_PHY]
    ms_zero <- ms[!phylum %in% DROP_PHY]
    zc      <- d[species_cluster %in% ms$species_cluster]
    zr      <- d[species_cluster %in% ms_rule$species_cluster]
    zz      <- d[species_cluster %in% ms_zero$species_cluster]

    # 두 번째 부류는 정의상 결과변수가 0 이어야 한다. 아니면 사유가 틀린 것이므로
    # 조용히 지나가지 않는다.
    if (nrow(zz) && max(zz$ice_sys) != 0)
      stop(sprintf("결과변수가 상수라고 적은 %d 종에서 접합 시스템이 최대 %d 개 검출됐다",
                   ms_zero[, .N], max(zz$ice_sys)))

    add("fig6", "species removed from that panel by the phylum rule",
        sprintf("%d of %d, holding %s strains", ms_rule[, .N], n_all,
                format(nrow(zr), big.mark = ",")),
        "tableS_species_slopes.csv",
        sprintf("Actinomycetota, excluded before fitting because no type IV secretion system is detected anywhere in that phylum; %d of these %d species do carry a relaxase hit, so this is a rule and not an observation of zero",
                nrow(zr[, .(k = max(ice_sys)), by = species_cluster][k > 0]),
                ms_rule[, .N]))

    add("fig6", "species left out because the outcome is constant at zero",
        sprintf("%d of %d, holding %s strains", ms_zero[, .N], n_all,
                format(nrow(zz), big.mark = ",")),
        "phase5_analysis_table_bakta.csv",
        sprintf("no conjugation system is detected in any of their strains, so the slope is undefined; %d of the %d still vary in anti-defense, so the exposure side is not the limitation",
                ms_zero[, .N] -
                  nrow(zz[, .(k = uniqueN(adf_sys)), by = species_cluster][k == 1]),
                ms_zero[, .N]))

    pt6 <- merge(ms[, .(species_cluster, phylum)],
                 zc[, .(strains = .N), by = species_cluster],
                 by = "species_cluster")[, .(species = .N, strains = sum(strains)),
                                         by = phylum][order(-species)]
    add("fig6", "phyla of the species left out of the conjugation panel",
        paste(sprintf("%s %d species %d strains", pt6$phylum, pt6$species,
                      pt6$strains), collapse = "; "),
        "tableS_species_slopes.csv",
        "the Actinomycetota entries are removed by rule, the others for a constant zero outcome; the two are not the same statement")
    say("  Fig 6a: %d / %d 종 적합, 빠진 %d 종 (門 규칙 %d, 결과변수 상수 %d)",
        n_est, n_all, ms[, .N], ms_rule[, .N], ms_zero[, .N])
    print(pt6)
  }
}

## ------------------------------------------------------ 6. meta-analysis ----
hr("6. species-level meta-analysis")
# 2026-12-06. 출처를 meta_analysis_summary.csv 에서 mundlak_effects_bakta.csv 로
# 옮겼다. 앞 파일은 옛 파이프라인(weekend_analyses.R) 산물이고 지금 저장소의 어떤
# 스크립트도 다시 쓰지 않는다. 그 사이 123_mundlak.R 이 접합 보유량을 결과로 쓰는
# species 별 칸에서 Actinomycetota 를 빼도록 바뀌었는데 앞 파일은 그대로였다.
# 그 결과 등록부 안에 같은 관계의 메타 값이 둘 있었다. meta 절이 +0.206 41/50,
# mundlak 절이 +0.199 40/49 다. 본문이 등록부를 보고 쓰는데 같은 값이 두 자리에서
# 달랐다. 123 이 쓰는 파일 하나만 읽게 해서 갈릴 수 없게 한다.
f_me <- file.path(FUN, "mundlak_effects_bakta.csv")
if (!file.exists(f_me)) stop("없다: ", f_me, "\n123_mundlak.R 을 먼저 돌릴 것")
mt <- fread(f_me)
need_me <- c("outcome", "exposure", "meta", "meta_lo", "meta_hi", "meta_p",
             "meta_k", "meta_pos")
miss_me <- setdiff(need_me, names(mt))
if (length(miss_me))
  stop("mundlak_effects_bakta.csv 에 메타 열이 없다: ", paste(miss_me, collapse = ", "))
# 옛 파일이 아직 디스크에 남아 있으면 다음 사람이 그쪽을 집을 수 있다. 값이
# 갈리면 알려 준다. 지우지는 않는다. 옛 판을 되짚을 일이 있을 수 있다
f_old <- file.path(FUN, "meta_analysis_summary.csv")
if (file.exists(f_old)) {
  o <- fread(f_old)
  if (all(c("outcome", "exposure", "pooled") %in% names(o))) {
    cmp <- merge(mt[, .(outcome, exposure, new = meta)],
                 o[, .(outcome, exposure, old = pooled)],
                 by = c("outcome", "exposure"))
    dif <- cmp[abs(new - old) > 0.001]
    if (nrow(dif)) {
      say("  주의. meta_analysis_summary.csv 가 묵었다. 등록에는 쓰지 않는다")
      print(dif)
    }
  }
}
for (i in seq_len(nrow(mt))) {
  r <- mt[i]
  add("meta", sprintf("%s ~ %s", r$outcome, r$exposure),
      sprintf("%+.3f (%.3f to %.3f), p %.2g, %d/%d positive",
              r$meta, r$meta_lo, r$meta_hi, r$meta_p, r$meta_pos, r$meta_k),
      "mundlak_effects_bakta.csv",
      if (r$outcome == "external_ICE")
        "DerSimonian-Laird random effects; Actinomycetota excluded before fitting, so the species count is lower than in the cells that do not interpret conjugation load"
      else "DerSimonian-Laird random effects")
  say("  %-34s %+.3f  %d/%d positive  p %.2g",
      sprintf("%s ~ %s", r$outcome, r$exposure), r$meta, r$meta_pos,
      r$meta_k, r$meta_p)
}
add("meta", "defence-IS: species individually significant",
    "3 positive, 1 negative, 57 null", "heterogeneity_check.R log",
    "the split in direction is weak signal per species, not opposing biology; for the manuscript cite the fig5 row, which is file-sourced")
# 2026-11-23. anti-defence-ICE 의 같은 수(20 positive, 0 negative)를 지웠다.
# fig5 절이 "individually significant after BH correction" 으로 파일에서 등록하고
# R6 본문이 쓰는 것은 그쪽이다. 로그 행이 남아 있으면 인용할 때 잘못 집는다.
add("meta", "defence-IS heterogeneity: predictors",
    "none (genome size, defence load, strain count, phylum all null)",
    "heterogeneity_check.R log",
    "from the heterogeneity analysis held back from the submission; not cited anywhere")

## ------------------------------------------------- 5b. Fig 2 landscape ----
hr("5b. Fig 2 landscape (132_fig2_inputs.R)")
f2 <- fread(file.path(FUN, "fig2_summary.csv"))
for (i in seq_len(nrow(f2))) {
  add("fig2", f2$item[i], f2$value[i], "fig2_summary.csv",
      if (grepl("^variance", f2$item[i])) "lmer(y ~ 1 + (1 | species)), share of variance between species"
      else "analysis set, Bakta")
  say("  %-45s %s", f2$item[i], f2$value[i])
}

## ------------------------------- 5c. the same split inside each order ----
hr("5c. variance split by order (132_fig2_inputs.R, e2)")
# 2026-11-24. R2 가 접합 시스템의 종간 몫을 네 목에서 수로 쓴다. 그 수가 지금까지
# 등록부에 없었다. 이것은 기술 통계가 아니라 **종 안 설계가 성립한다는 근거**이고,
# 수 없이 "네 목 모두 낮다" 로만 쓰면 심사자가 얼마나 낮은지 물을 때 본문에 답이
# 없다. 큰 네 목만 등록한다. 나머지 열여섯 목은 S3 의 시트가 사유와 함께 담는다.
#
# 2026-11-24, 같은 날 넓혔다. 접합만 넣었더니 곧 Anti-CRISPR 두 값을 물어 왔다.
# 계획서가 R2 에서 수로 쓰겠다고 적어 둔 읽기가 셋이고 아래 다섯 측정값이 그 셋을
# 덮는다. 전이효소와 방어 섬은 "목을 가려도 같다", Anti-CRISPR 과 anti-defense
# 시스템은 "목마다 다르다", 접합은 "종 안 설계가 성립한다" 에 쓰인다.
BIG4 <- c("Lachnospirales", "Bacteroidales", "Oscillospirales", "Coriobacteriales")
VO_MEAS <- c("Transposases per Mb", "Defense islands per genome",
             "Anti-defense systems per genome", "Anti-CRISPR genes per genome",
             "Conjugation systems per genome")
vo <- fread(file.path(FUN, "variance_by_order.csv"))
for (ms in VO_MEAS) {
  v4 <- vo[order %in% BIG4 & measure == ms]
  if (nrow(v4) != length(BIG4))
    stop("variance_by_order.csv 에서 큰 네 목의 \"", ms, "\" 행을 못 찾았다: ",
         nrow(v4), " 행. 측정값 이름이 132_fig2_inputs.R 의 VARS 와 다를 수 있다")
  v4[, order := factor(order, levels = BIG4)]
  setorder(v4, order)
  # 추정되지 않은 칸에서 멈추지 않는다. 그런 칸도 S3 에 행으로 남으므로 등록부에는
  # 사유를 그대로 값으로 적는다. 본문이 그 칸을 인용하려 하면 수가 아니라 사유가 나온다
  v4[, shown := fifelse(grepl("^estimated|^boundary", status),
                        as.character(round(share_between)), status)]
  say("  %s", ms)
  for (i in seq_len(nrow(v4))) {
    r <- v4[i]
    # 2026-11-25. Coriobacteriales 의 접합 행에 경고를 단다. 값은 지우지 않는다.
    # 재현에 필요하고, 왜 쓰지 않는지가 값 옆에 적혀 있어야 한다. 그 목은
    # Actinomycetota 이고 그 문에서 T4SS 가 하나도 검출되지 않았다(양성 2/68 이
    # 전부 MOB, 분비 기구 없음). 거의 상수인 변수를 분해한 값이다
    nte <- sprintf("lmer(y ~ 1 + (1 | species)) fitted inside the order; %d species, %d strains",
                   r$species, r$strains)
    if (grepl("^conjugation", ms, ignore.case = TRUE) &&
        as.character(r$order) == "Coriobacteriales")
      nte <- paste(nte,
                   "DO NOT CITE as evidence that conjugation load varies within species:",
                   "this order is Actinomycetota, where no type IV secretion system was",
                   "detected at all, so the variable is near constant and the split",
                   "describes the detection limit. R2 cites three orders, not four")
    add("fig2", sprintf("between-species share, %s, %s (%%)", tolower(ms), r$order),
        r$shown, "variance_by_order.csv", nte)
    say("    %-18s %6s  (%d species, %d strains)", as.character(r$order), r$shown,
        r$species, r$strains)
  }
  # 묶음 행도 값마다 목 이름을 붙인다. 네 수만 나열하면 짝이 어긋나도 보이지 않는다.
  # 2026-11-24 에 계획서의 R2 초안이 정확히 그렇게 틀렸다
  add("fig2", sprintf("between-species share, %s, four largest orders (%%)", tolower(ms)),
      paste(sprintf("%s %s", BIG4, v4$shown), collapse = "; "), "variance_by_order.csv",
      if (grepl("^conjugation", ms, ignore.case = TRUE))
        paste("each value carries its order; R2 cites the first three only, because",
              "Coriobacteriales is Actinomycetota and no type IV secretion system was",
              "detected in that phylum") else
      "each value carries its order; a bare list of four numbers hides a wrong pairing")
}

## --------------------------------- 5d. Fig 2a 의 목별 보유율과 그 폭 ----
hr("5d. carriage by order and its spread (fig2_order_summary.csv)")
# 2026-11-25. Fig 2a 의 목별 보유율이 등록부에 한 행도 없었다. 그래서 "anti-defense
# 가 목 사이에서 가장 넓게 변한다" 같은 문장을 두 채팅이 **그림을 눈으로 읽고**
# 서로 다르게 썼다. 한쪽은 최대를 67 로 읽었고(실제 77), 다른 쪽은 Abi 를 빼놓고
# 최상급을 썼다. Abi 는 차이로 80 포인트, 비로 약 5 배라 양쪽 척도를 다 깬다.
#
# 폭을 비교하는 문장을 쓰려면 척도를 말해야 하고, 그 값이 여기 있어야 한다.
# 측정값마다 최소와 최대를 목 이름과 함께 등록하고, 차이와 비를 같이 적는다.
# "Other" 와 "All" 은 목이 아니므로 뺀다.
osum <- fread(file.path(FUN, "fig2_order_summary.csv"))
osum <- osum[!order_grp %in% c("All", "Other")]
if (!nrow(osum)) stop("fig2_order_summary.csv 에 이름 붙은 목이 없다")

CARR <- c(adf_carriage          = "anti-defense carriage",
          adf_RM_carriage       = "Anti-RM carriage",
          adf_CRISPR_carriage   = "Anti-CRISPR carriage",
          `carr_RM`             = "RM carriage",
          `carr_CRISPR-Cas`     = "CRISPR-Cas carriage",
          `carr_Abi`            = "Abi carriage",
          `carr_Other`          = "other defense carriage",
          ice_carriage          = "conjugation system carriage",
          prophage_carriage     = "prophage carriage")
CARR <- CARR[names(CARR) %in% names(osum)]
if (!length(CARR)) stop("fig2_order_summary.csv 에서 보유율 열을 못 찾았다")

# 검출이 걸린 목. 여기서 빼지는 않는다. 어느 끝값이 이 목에서 나왔는지만 표시한다.
# 뺄지 말지는 문장을 쓰는 쪽이 정하고, 그 근거가 측정값마다 다르다
DETECT_FLAG <- c("Actinomycetales", "Coriobacteriales")

spread <- rbindlist(lapply(names(CARR), function(cl) {
  v <- osum[[cl]]
  lo <- which.min(v); hi <- which.max(v)
  data.table(measure = unname(CARR[cl]),
             lo_order = osum$order_grp[lo], lo = round(v[lo]),
             hi_order = osum$order_grp[hi], hi = round(v[hi]),
             points = round(v[hi]) - round(v[lo]),
             ratio = if (round(v[lo]) > 0) round(v[hi] / v[lo], 1) else NA_real_)
}))
setorder(spread, -points)
say("  목 %d 개에 걸친 보유율의 폭 (차이 큰 순)", nrow(osum))
say("  %-26s %-18s %4s  %-18s %4s %6s %6s",
    "measure", "lowest", "%", "highest", "%", "points", "ratio")
for (i in seq_len(nrow(spread))) {
  r <- spread[i]
  mark <- function(o) paste0(o, if (o %in% DETECT_FLAG) "*" else "")
  say("  %-26s %-18s %4.0f  %-18s %4.0f %6.0f %6s",
      r$measure, mark(r$lo_order), r$lo, mark(r$hi_order), r$hi, r$points,
      if (is.na(r$ratio)) "inf" else sprintf("%.1f", r$ratio))
  add("fig2", sprintf("%s, range across orders (%%)", r$measure),
      sprintf("%.0f in %s to %.0f in %s", r$lo, r$lo_order, r$hi, r$hi_order),
      "fig2_order_summary.csv",
      sprintf(paste("named orders only, Other and All excluded; %.0f points, ratio %s;",
                    "an endpoint in Actinomycetales or Coriobacteriales carries the",
                    "detection caveat of Fig 2a"),
              r$points, if (is.na(r$ratio)) "undefined, the low end is zero"
                        else sprintf("%.1f", r$ratio)))
}
say("  * 검출 단서가 붙은 목이다 (Fig 2a 의 단검).")
add("fig2", "widest carriage spread across orders, by points",
    sprintf("%s (%.0f points)", spread$measure[1], spread$points[1]),
    "fig2_order_summary.csv",
    "the superlative depends on the scale; by ratio the order differs, so a sentence claiming the widest spread must name the scale")
sr <- spread[!is.na(ratio)][order(-ratio)]
if (nrow(sr))
  add("fig2", "widest carriage spread across orders, by ratio",
      sprintf("%s (%.1f-fold)", sr$measure[1], sr$ratio[1]),
      "fig2_order_summary.csv",
      "measures whose low end is zero are left out of the ratio ranking and are listed with an undefined ratio")

## ------------------------------- 5f. IS 계열 (Supp Fig S3a-c) ----
# 2026-12-16. 본문이 세 패널을 "Carriage and copy number differ between families"
# 한 마디로만 가리키고 있어서 수를 넣기로 했다. 그 수가 등록부에 없었다.
#
# **UNASSIGNED 를 범위에서 뺀다.** 보유율 최대 96.2% 와 복제 수 최대 14.5 는 둘 다
# 계열 미배정 묶음이다. 계열이 아니므로 "계열 사이의 범위" 에 넣으면 틀린다. 본문은
# 바로 앞 문장이 미배정 33.7% 를 말하므로 제외를 따로 적지 않는다.
#
# **per_carrier 는 중앙값이 아니다.** 계열마다 유전자 수를 보유 strain 수로 나눈
# 값이고, 그 계열을 가진 strain 한 개당 평균 복제 수다. "median copies in a carrying
# strain" 으로 적으면 strain 수준 중앙값으로 읽힌다. 항목 이름에 mean 을 박아 둔다.
hr("5f. IS families (S03_is_families.R, Supp Fig S3a-c)")
f_isf <- file.path(FUN, "bakta_is_families_full.csv")
if (!file.exists(f_isf)) {
  say("  bakta_is_families_full.csv 가 없다. bakta_is_family_analysis.R 을 돌릴 것")
} else {
  isf <- fread(f_isf)
  need_if <- c("family", "genes", "strains", "pct_gene", "carriage", "per_carrier")
  if (!all(need_if %in% names(isf)))
    stop("bakta_is_families_full.csv 에 열이 없다: ",
         paste(setdiff(need_if, names(isf)), collapse = ", "))
  if (!"UNASSIGNED" %in% isf$family)
    stop("bakta_is_families_full.csv 에 UNASSIGNED 행이 없다")
  nmd <- isf[family != "UNASSIGNED"]
  una <- isf[family == "UNASSIGNED"]

  add("fig2", "IS families, named", nrow(nmd), "bakta_is_families_full.csv",
      "families taken from the Bakta product names; the unassigned bin is not one of them")
  add("fig2", "IS genes with no family assignment (%)",
      sprintf("%.1f", una$pct_gene), "bakta_is_families_full.csv",
      sprintf("%s genes; the figure keeps this bin in grey at the bottom, and it is not a family",
              format(una$genes, big.mark = ",")))

  hi_c <- nmd[which.max(carriage)]
  hi_p <- nmd[which.max(per_carrier)]
  add("fig2", "IS family with the highest carriage",
      sprintf("%s, %.1f%% of strains, mean %.1f copies in a carrying strain",
              hi_c$family, hi_c$carriage, hi_c$per_carrier),
      "bakta_is_families_full.csv",
      sprintf("%s genes in %d strains; named families only, the unassigned bin reaches %.1f%% and is excluded",
              format(hi_c$genes, big.mark = ","), hi_c$strains, una$carriage))
  add("fig2", "IS family with the most copies per carrying strain",
      sprintf("%s, mean %.1f copies, carried by %.1f%% of strains",
              hi_p$family, hi_p$per_carrier, hi_p$carriage),
      "bakta_is_families_full.csv",
      sprintf("%s genes in %d strains, so the mean does not rest on a handful of strains; the unassigned bin reaches %.1f copies and is excluded",
              format(hi_p$genes, big.mark = ","), hi_p$strains, una$per_carrier))
  add("fig2", "the most widespread IS family is not the most amplified one",
      sprintf("%s against %s", hi_c$family, hi_p$family),
      "bakta_is_families_full.csv",
      "this is why Supp Fig S3 draws carriage and copies per carrier as separate panels; a sentence citing S3a-c should say it rather than only that families differ")

  one <- nmd[strains == 1]
  add("fig2", "IS families present in a single strain",
      sprintf("%d of %d", nrow(one), nrow(nmd)), "bakta_is_families_full.csv",
      sprintf("one strain of the analysis set, which is %.4f%% and is the lower end of the carriage range: %s",
              min(nmd$carriage), paste(sort(as.character(one$family)), collapse = ", ")))
  add("fig2", "IS family carriage, range across named families (%)",
      sprintf("%.4f in a single strain to %.1f in %s",
              min(nmd$carriage), hi_c$carriage, hi_c$family),
      "bakta_is_families_full.csv",
      "named families only; write the low end as a single strain rather than as a percentage, which reads as a rounding artefact")
  add("fig2", "IS family copies per carrying strain, range across named families",
      sprintf("mean %.1f to mean %.1f in %s", min(nmd$per_carrier),
              hi_p$per_carrier, hi_p$family),
      "bakta_is_families_full.csv",
      "a per-family mean, not a median over strains")
  add("fig2", "IS families in fewer than 1% of strains",
      sprintf("%d of %d", nmd[carriage < 1, .N], nrow(nmd)),
      "bakta_is_families_full.csv")
  add("fig2", "IS families in more than half of strains",
      sprintf("%d of %d", nmd[carriage > 50, .N], nrow(nmd)),
      "bakta_is_families_full.csv",
      paste(sort(as.character(nmd[carriage > 50, family])), collapse = ", "))

  say("  이름 붙은 계열 %d, 미배정 %.1f%%", nrow(nmd), una$pct_gene)
  say("  보유율 최대  %-8s %.1f%%  (복제 %.1f)", hi_c$family, hi_c$carriage,
      hi_c$per_carrier)
  say("  복제 최대    %-8s %.1f    (보유율 %.1f%%, strain %d)", hi_p$family,
      hi_p$per_carrier, hi_p$carriage, hi_p$strains)
  say("  strain 한 개뿐인 계열 %d", nrow(one))
}

## ------------------------------------------------ 6b. Fig 5 species level ----
hr("6b. Fig 5, species-level pooled estimates")
f5 <- fread(file.path(FUN, "fig5_meta_bakta.csv"))
# 2026-11-21. relation 별 BH 보정 뒤 개별적으로 유의한 species 수를 함께 등록한다.
# 본문이 이 수를 쓰는데 지금까지 어디에도 적혀 있지 않았다. 원고를 쓰는 쪽은 이
# 분석을 다시 돌리지 않으므로, 쓰는 수는 전부 여기에 있어야 한다.
# "up / down" 도 "positive / negative" 로 고쳤다. 가로축이 기울기인 forest plot 이라
# 올라가고 내려가는 것이 없고, 말하려는 것은 기울기의 부호다.
f5s <- fread(file.path(FUN, "fig5_species_bakta.csv"))
f5s[, q := p.adjust(p, "BH"), by = cell]
qn <- f5s[, .(sig_q = sum(q < 0.05)), keyby = cell]
for (i in seq_len(nrow(f5))) {
  r  <- f5[i]
  nq <- qn[cell == r$cell, sig_q]
  nq <- if (length(nq) == 0) NA_integer_ else nq
  add("fig5", r$cell,
      sprintf("pooled %+.3f [%.3f, %.3f], raw %+.3f; %d/%d positive; P<0.05 %d positive, %d negative; BH q<0.05 %s/%d; I2 %.0f%%",
              r$meta, r$lo, r$hi, r$meta_raw, r$positive, r$species,
              r$sig_pos, r$sig_neg,
              if (is.na(nq)) "?" else if (nq == 0) "none" else as.character(nq),
              r$species, r$I2),
      "fig5_meta_bakta.csv + fig5_species_bakta.csv",
      paste0("125_fig5_inputs.R; BH within relation; scale: ", r$scale))
  say("  %-13s %+.3f [%.3f, %.3f]  %d/%d positive  P<0.05 %d+ %d-  q<0.05 %s",
      r$cell, r$meta, r$lo, r$hi, r$positive, r$species, r$sig_pos, r$sig_neg,
      if (is.na(nq)) "?" else as.character(nq))
}
# 보정이 세 관계를 가른다. 이 한 줄이 R6 의 주장을 받치므로 따로 등록한다
add("fig5", "individually significant after BH correction",
    sprintf("adf->conjugation %d/%d; defence->prophage %d/%d; defence->IS %d/%d",
            qn[cell == "adf_ICE", sig_q], f5[cell == "adf_ICE", species],
            qn[cell == "def_prophage", sig_q], f5[cell == "def_prophage", species],
            qn[cell == "def_IS", sig_q], f5[cell == "def_IS", species]),
    "fig5_species_bakta.csv",
    "BH within relation. Only the first relation survives correction in any species")

# 2026-12-06 신설. 통합 추정치의 leave-one-out.
#
# 외부 검토가 Fig 6a 에서 "기울기가 가장 큰 species 가 strain 수가 가장 적다" 를
# 짚었다. 소표본에서 추정치가 흔들린 것인지 실제 차이인지는 이 자료로 가를 수
# 없지만, **한 종이 통합 추정치를 끌고 있지는 않다**는 것은 보일 수 있다.
#
# 지금까지 이 수를 계산하는 스크립트가 없었다. FigS6 legend 의 "leave-one-out 으로
# 확인했다" 는 check_het_loo.R 의 이질성 메타회귀를 가리킨 것이고, 통합 추정치
# 쪽이 아니다. 둘을 같은 문장으로 쓰면 안 된다.
#
# 125_fig5_inputs.R 과 같은 DerSimonian-Laird 추정량을 쓴다. 한 종씩 빼고 다시
# 통합해 최솟값과 최댓값, 그리고 신뢰구간이 0 을 포함하게 되는 경우가 있는지 센다.
meta_dl_loo <- function(b, se) {
  w <- 1 / se^2
  fixed <- sum(w * b) / sum(w)
  Q <- sum(w * (b - fixed)^2); k <- length(b)
  C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (se^2 + tau2)
  est <- sum(wr * b) / sum(wr); sem <- sqrt(1 / sum(wr))
  list(est = est, lo = est - 1.96 * sem, hi = est + 1.96 * sem)
}
for (cl in c("adf_ICE", "def_prophage", "def_IS")) {
  v <- f5s[cell == cl & is.finite(beta_std) & is.finite(se_std) & se_std > 0]
  if (nrow(v) < 5) { say("  %s: leave-one-out 을 돌릴 종이 모자라다", cl); next }
  full <- meta_dl_loo(v$beta_std, v$se_std)
  lo1 <- vapply(seq_len(nrow(v)), function(i) {
    m <- meta_dl_loo(v$beta_std[-i], v$se_std[-i]); c(m$est, m$lo, m$hi)
  }, numeric(3))
  cross <- sum(lo1[2, ] <= 0 & lo1[3, ] >= 0)
  worst <- v$species_name[which.max(abs(lo1[1, ] - full$est))]
  add("fig5", sprintf("%s, leave-one-out of the pooled estimate", cl),
      sprintf("%+.3f over %d species, ranging %+.3f to %+.3f when one species is dropped; the interval includes zero in %d of %d",
              full$est, nrow(v), min(lo1[1, ]), max(lo1[1, ]), cross, nrow(v)),
      "fig5_species_bakta.csv",
      sprintf("DerSimonian-Laird, the same estimator as the pooled value; the species that moves it most is %s",
              worst))
  say("  %-13s leave-one-out %+.3f to %+.3f (full %+.3f), interval includes zero in %d of %d; largest mover %s",
      cl, min(lo1[1, ]), max(lo1[1, ]), full$est, cross, nrow(v), worst)
}

## ------------------ 6c. 기울기가 strain 수를 타는가 (2026-12-15) ----
# meta_regression.R 의 출력. 외부 검토가 Fig 6a 에서 "기울기가 가장 큰 species 가
# strain 수가 가장 적다" 를 짚었고, 6b 의 leave-one-out 은 한 종이 통합 추정치를
# 끌지 않는다는 것만 보인다. 기울기 자체가 strain 수를 타는지는 보지 않는다.
#
# **null 을 '표본 크기로 설명된다' 로 읽으면 안 된다.** 표준오차는 대략
# sigma / (s_x * sqrt(n)) 이라 log2(strain 수)와 기계적으로 묶여 있다. 둘을 가를
# 힘이 없으므로 본문에는 "추세가 검출되지 않는다" 로 적는다.
hr("6c. meta-regression of the species-level slopes on strain count")
f_mr <- file.path(FUN, "meta_regression.csv")
if (!file.exists(f_mr)) {
  say("  meta_regression.csv 가 없다. meta_regression.R 을 돌릴 것")
} else {
  mrg <- fread(f_mr)
  need_mr <- c("set", "cell", "model", "k", "est", "lo", "hi", "p", "tau2",
               "I2", "R2")
  if (!all(need_mr %in% names(mrg)))
    stop("meta_regression.csv 에 열이 없다: ",
         paste(setdiff(need_mr, names(mrg)), collapse = ", "))
  MAIN  <- "all fitted species"
  REMLS <- "all fitted species, REML tau2"

  # 절편만 모형이 6b 의 통합 추정치를 재현해야 한다. 재현하지 못하면 둘 중 하나가
  # 묵은 것이고, 그 상태로 등록하면 등록부 안에 같은 양의 값이 둘 생긴다
  for (cl in c("adf_ICE", "def_prophage", "def_IS")) {
    i0 <- mrg[set == MAIN & cell == cl & model == "intercept only"]
    ref <- f5[cell == cl, meta]
    if (nrow(i0) == 1L && length(ref) == 1L && abs(i0$est - ref) > 0.002)
      stop(sprintf(paste("meta_regression.csv 의 %s 절편(%+.4f)이 fig5_meta_bakta.csv 의",
                         "통합값(%+.4f)과 다르다. 둘 중 하나가 묵었다"),
                   cl, i0$est, ref))
  }

  for (cl in c("adf_ICE", "def_prophage", "def_IS")) {
    r  <- mrg[set == MAIN  & cell == cl & model == "log2(strains)"]
    rr <- mrg[set == REMLS & cell == cl & model == "log2(strains)"]
    if (!nrow(r)) next
    add("meta", sprintf("%s, slope against log2(strain count)", cl),
        sprintf("%+.3f (%.3f to %.3f), p %.2g, over %d species; R2 %s",
                r$est, r$lo, r$hi, r$p, r$k,
                if (is.na(r$R2)) "not defined" else sprintf("%.0f%%", r$R2)),
        "meta_regression.csv",
        paste0("moment-based random-effects meta-regression, the same estimator as the ",
               "pooled values (Thompson and Sharp 1999); ",
               if (r$lo <= 0 && r$hi >= 0)
                 paste("the interval includes zero, so no trend is detected. This does",
                       "NOT establish that the spread is a sampling artefact: the",
                       "standard error and the strain count are mechanically tied, so",
                       "the two cannot be separated. Write 'no trend is detected', not",
                       "'explained by sample size'")
               else
                 paste("the interval excludes zero, so the per-species slope changes",
                       "with the number of strains"),
               if (nrow(rr) == 1L)
                 sprintf("; restricted maximum likelihood gives %+.3f (%.3f to %.3f), p %.2g",
                         rr$est, rr$lo, rr$hi, rr$p)
               else ""))
    say("  %-13s log2(strains) %+.3f [%+.3f, %+.3f]  p %.2g  (k %d)",
        cl, r$est, r$lo, r$hi, r$p, r$k)
  }

  # 민감도는 관계마다 한 줄로 묶는다. 셋이 같은 방향이라는 것이 전하려는 내용이다
  for (cl in c("adf_ICE", "def_prophage", "def_IS")) {
    sens <- mrg[set %in% c("strains >= 15", "largest slope dropped",
                           "smallest slope dropped") &
                cell == cl & model == "log2(strains)"]
    if (!nrow(sens)) next
    add("meta", sprintf("%s, slope against log2(strain count), sensitivity", cl),
        paste(sprintf("%s %+.3f (p %.2g)", sens$set, sens$est, sens$p),
              collapse = "; "),
        "meta_regression.csv",
        "the subsets drop the smallest species, the largest slope and the smallest slope in turn")
  }

  # 한계가 수로 남아 있어야 한다. 이 행은 근거가 아니라 한계로만 인용한다
  for (cl in c("adf_ICE", "def_prophage", "def_IS")) {
    b <- mrg[set == MAIN & cell == cl & model == "both"]
    if (!nrow(b)) next
    add("meta", sprintf("%s, strain count with the standard error in the model", cl),
        sprintf("%+.3f (%.3f to %.3f), p %.2g", b$est, b$lo, b$hi, b$p),
        "meta_regression.csv",
        paste("a weak test by construction: the standard error carries the strain",
              "count, so this model cannot separate them. Quote it as a limitation,",
              "never as evidence either way"))
  }
}

## ------------------------------------------------------- 7. tautology ----
hr("7. cargo-counting check")
tt <- fread(file.path(FUN, "tautology_summary.csv"))
for (i in seq_len(nrow(tt))) {
  r <- tt[i]
  lab <- if (r$model == "all") "all anti-defence" else "ICE-external only"
  add("tautology", sprintf("anti-defence ~ ICE, %s", lab),
      sprintf("%+.3f (%.3f to %.3f), p %.2g, %d/%d positive, %d individually sig",
              r$pooled, r$lo, r$hi, r$p, r$positive, r$species, r$sig_pos),
      "tautology_summary.csv")
  say("  %-22s %+.3f  %d/%d positive  %d sig", lab, r$pooled, r$positive,
      r$species, r$sig_pos)
}
add("tautology", "pooled coefficient change", "-53%", "tautology_check.R log",
    "+0.169 to +0.080; ICE carries about half the signal")
add("tautology", "sequence removed per ICE-carrying genome",
    "median 22.5 kb (0.7% of genome)", "tautology_check.R log")

# 2026-11-23. 항목 이름에 모형을 밝혔다. 전에는 "association using genes outside
# any element" 라고만 적혀 있어서, 같은 질문에 대한 cargo check 의 Mundlak 값과
# 구별되지 않았다. 값도 다르다 (+0.0246 / +0.0787 대 -0.0107 / +0.0854).
# **R5 가 보고하는 것은 Mundlak 쪽이다.**
add("localisation", "outside-element association, random-intercept model: prophage",
    "+0.0246 (se 0.0326), p 0.45", "bakta_location_analysis.R section 6",
    "not the value R5 reports. R5 uses the Mundlak within-species slope from the cargo check, which is -0.0107")
add("localisation", "outside-element association, random-intercept model: conjugation system",
    "+0.0787 (se 0.0143), p 3.9e-08", "bakta_location_analysis.R section 6",
    "not the value R5 reports. The Mundlak within-species slope is +0.0854")

## ----------------------------------------------------- 7b. cognate pairs ----
hr("7b. cognate pairs")
cg <- fread(file.path(FUN, "phase4_adf_pairing_within_bakta.csv"))
NOTE <- c(mundlak = "primary; glmer with inhibitor split into within and species mean, covariates",
          re_adjusted = "original model (random intercept), covariates",
          re_unadjusted = "original model, no covariates")
for (i in seq_len(nrow(cg))) {
  r <- cg[i]
  # 2026-11-24. with_inh 를 넣었다. Fig 5d 가 "both / with_inh" 를 점 옆에 인쇄하는데
  # (441/630, 246/281, 10/72) 분모가 등록부에 없었다. strains 는 그 종들의 균주 전체라
  # 분모가 아니다. 그림에 인쇄되는 수는 전부 여기 있어야 한다
  add("cognate", sprintf("%s with its target, %s", r$anti, r$model),
      sprintf(paste("OR %.2f (%.2f to %.2f), p_adj %.2g; %d species, %d strains,",
                    "%d carrying the anti-defense system, %d carrying both"),
              r$OR, r$lo, r$hi, r$p_adj, r$species, r$strains, r$with_inh, r$both),
      "phase4_adf_pairing_within_bakta.csv", NOTE[[r$model]])
  if (r$model == "mundlak") {
    add("cognate", sprintf("%s, strains printed on Fig 5d", r$anti),
        sprintf("%d / %d", r$both, r$with_inh), "phase4_adf_pairing_within_bakta.csv",
        "carrying both over carrying the anti-defense system; the pair printed beside the point")
    say("  %-13s OR %.2f (%.2f to %.2f)  %d / %d", r$anti, r$OR, r$lo, r$hi,
        r$both, r$with_inh)
  }
}
cp <- fread(file.path(FUN, "phase4_adf_pairing_bakta.csv"))
for (i in seq_len(nrow(cp))) {
  r <- cp[i]
  add("cognate", sprintf("%s with its target, pooled", r$anti),
      sprintf("OR %.2f, p_adj %.2g", r$OR, r$p_adj), "phase4_adf_pairing_bakta.csv",
      "descriptive; species not fixed")
}

## ------------------------------------------------------------- 7c. cargo ----
# What the elements carry, and whether each functional class is denser inside
# an element than in the rest of the same genome.
#
# The test is Mantel-Haenszel stratified on genome: every genome supplies its
# own 2x2 table of (class, other CDS) x (inside, outside). Stratifying on
# genome controls species, strain, genome size and annotation batch together,
# so the species structure that forced the Mundlak decomposition in section 4c
# does not arise here.
#
# Every value is read from the step 2 output. The only typed numbers are the
# four reference odds ratios in the check at the end, which are compared and
# not used, so that a change upstream is noticed here rather than in a figure.
hr("7c. element cargo (cargo_step1_membership.R, cargo_step2_composition.R)")
f_enr <- file.path(FUN, "cargo_step2_enrichment_by_class.tsv")
f_cnt <- file.path(FUN, "cargo_cds_counts.tsv")
f_adf <- file.path(FUN, "cargo_step2_adf_by_type.tsv")

if (!all(file.exists(f_enr, f_cnt, f_adf))) {
  say("  cargo outputs not found, section skipped")
  say("  run cargo_step1_membership.R then cargo_step2_composition.R")
} else {
  enr  <- fread(f_enr, sep = "\t")
  cnt  <- fread(f_cnt, sep = "\t", na.strings = c("", "NA"))
  adfc <- fread(f_adf, sep = "\t", na.strings = c("", "NA"))

  ## how much of the genome is element
  mm <- cnt[, .(n = sum(n_cds)), by = membership]
  tot_cds <- mm[, sum(n)]
  for (k in c("prophage", "ICE", "both")) {
    v <- mm[membership == k, sum(n)]
    add("cargo", sprintf("CDS inside %s (%% of all CDS)", k),
        round(100 * v / tot_cds, 2), "cargo_cds_counts.tsv")
    add("cargo", sprintf("CDS inside %s, exclusive count", k),
        v, "cargo_cds_counts.tsv",
        "membership is exclusive here: a CDS inside both element types is in the both row only")
  }
  add("cargo", "CDS total, analysis set", tot_cds, "cargo_cds_counts.tsv")

  # 2026-11-25. 같은 양에 두 값이 돌아다녔다. Methods 가 접합 내부 CDS 를 15,781 로
  # 적고 Results 초안이 16,463 으로 적었는데 **둘 다 맞다.** 차이 682 가 양쪽에 걸친
  # CDS 다. 위치 판정은 그것을 어느 쪽에도 안 세고(배타), 구성·농축은 양쪽에 다
  # 센다(포함). 각 요소를 같은 유전체의 나머지에 대고 검정하기 때문이다.
  # **두 셈법을 각각 등록해서 어느 쪽을 인용하는지가 이름에 드러나게 한다.**
  n_pro  <- mm[membership == "prophage", sum(n)]
  n_ice  <- mm[membership == "ICE", sum(n)]
  n_both <- mm[membership == "both", sum(n)]
  add("cargo", "CDS inside a prophage, composition convention (includes both)",
      n_pro + n_both, "cargo_cds_counts.tsv",
      "the count the enrichment analysis uses; a CDS inside both element types is counted for each")
  add("cargo", "CDS inside a conjugation system, composition convention (includes both)",
      n_ice + n_both, "cargo_cds_counts.tsv",
      "the count the enrichment analysis uses; a CDS inside both element types is counted for each")
  add("cargo", "CDS inside a conjugation system, exclusive of prophage interiors",
      n_ice, "cargo_cds_counts.tsv",
      paste("differs from the line above by the", n_both,
            "coding sequences inside both; cite the composition convention unless",
            "the sentence is about the localisation rule"))
  add("cargo", "CDS inside at least one element (union)",
      n_pro + n_ice + n_both, "cargo_cds_counts.tsv",
      paste("each coding sequence counted once; this is NOT the sum of the two",
            "composition counts, which exceeds it by", n_both))
  say("  CDS inside: prophage %s, ICE %s, both %s, union %s",
      format(n_pro + n_both, big.mark = ","), format(n_ice + n_both, big.mark = ","),
      format(n_both, big.mark = ","),
      format(n_pro + n_ice + n_both, big.mark = ","))
  add("cargo", "genomes with a paired prophage comparison",
      enr[element == "prophage", max(k_strata)],
      "cargo_step2_enrichment_by_class.tsv")
  add("cargo", "genomes with a paired ICE comparison",
      enr[element == "ICE", max(k_strata)],
      "cargo_step2_enrichment_by_class.tsv")

  ## the enrichment result
  # OR > 1 means the class is denser inside the element than in the rest of the
  # same genome. The keyword classes are defined in cargo_classes.R; the
  # resistance class in particular is a product-name match and stands in until
  # AMRFinderPlus has been run.
  want <- c("anti-defence (tool call)", "defence (tool call)",
            "acquired resistance determinant (keyword)",
            "phage structural", "conjugation related",
            "toxin, antitoxin or bacteriocin", "transposase or integrase",
            "hypothetical", "other, annotated",
            "antimicrobial efflux or export (keyword)",
            "carbohydrate active", "transport",
            "restriction or methylation")
  for (e in c("prophage", "ICE")) {
    for (w in want) {
      r <- enr[element == e & cargo_class == w]
      if (!nrow(r) || is.na(r$OR)) next
      add("cargo", sprintf("%s, %s: OR", e, w),
          sprintf("%.2f (%.2f to %.2f)", r$OR, r$lo, r$hi),
          "cargo_step2_enrichment_by_class.tsv",
          sprintf("p_adj %.2g, %d inside, %d outside",
                  r$p_adj, r$inside_gene, r$outside_gene))
    }
  }

  ## anti-defence composition by element class
  # ICE interiors are dominated by one system type, prophage interiors are
  # mixed. Recorded because the two element classes enter by different routes
  # and so meet different defences.
  for (e in c("prophage", "ICE")) {
    s <- adfc[membership == e][order(-n)]
    if (!nrow(s)) next
    add("cargo", sprintf("anti-defence systems inside %s, total", e),
        s[, sum(n)], "cargo_step2_adf_by_type.tsv")
    add("cargo", sprintf("anti-defence systems inside %s, types", e),
        paste(sprintf("%s %d", narp(s$adf_sys), s$n), collapse = "; "),
        "cargo_step2_adf_by_type.tsv")
  }

  ## printed summary
  pct_of_cds <- function(k) round(100 * mm[membership == k, sum(n)] / tot_cds, 2)
  say("  CDS inside prophage / ICE (%%)      %s / %s",
      pct_of_cds("prophage"), pct_of_cds("ICE"))
  for (e in c("prophage", "ICE"))
    for (w in c("anti-defence (tool call)", "defence (tool call)",
                "acquired resistance determinant (keyword)")) {
      r <- enr[element == e & cargo_class == w]
      if (nrow(r) && !is.na(r$OR))
        say("  %-9s %-42s OR %5.2f (%.2f to %.2f)  p_adj %.2g",
            e, w, r$OR, r$lo, r$hi, r$p_adj)
    }

  ## CHECK: the four reference odds ratios
  # These are what step 2 produced when the analysis was settled. If any has
  # moved, something upstream changed and anything written against these values
  # is stale.
  ref <- data.table(
    element     = c("prophage", "prophage", "ICE", "ICE"),
    cargo_class = c("anti-defence (tool call)", "defence (tool call)",
                    "anti-defence (tool call)", "defence (tool call)"),
    or_ref      = c(5.24, 1.12, 30.01, 0.81))
  cc <- merge(enr[, .(element, cargo_class, OR)], ref,
              by = c("element", "cargo_class"))
  drift <- cc[abs(OR - or_ref) / or_ref > 0.05]
  if (nrow(drift)) {
    say("  WARNING: reference odds ratios have moved")
    print(drift)
    say("  text and figures written against the old values are stale")
  } else {
    say("  reference odds ratios unchanged")
  }

  ## AMRFinderPlus, once phase2_amrfinder.sh and cargo_step3_amr.R have run
  f_amr <- file.path(FUN, "cargo_step3_amr_enrichment.tsv")
  f_ver <- file.path(P2, "amrfinder_versions.tsv")
  if (file.exists(f_amr)) {
    am <- fread(f_amr, sep = "\t")
    if (file.exists(f_ver)) {
      vr <- fread(f_ver, sep = "\t", header = FALSE)
      add("cargo", "AMRFinderPlus version", vr[V1 == "amrfinder", V2],
          "amrfinder_versions.tsv")
      add("cargo", "AMRFinderPlus database", vr[V1 == "database", V2],
          "amrfinder_versions.tsv",
          "the counts depend on this; it goes in Methods")
    }
    # 2026-11-23. 항목 이름에 denominator 를 넣는다. 전에는 element 와 subset 만
    # 써서 같은 이름이 두 번씩 나왔고, 분모가 다른 두 값(전체 CDS 대 주석된 CDS)을
    # 구별할 수 없었다. Fig 4c 가 그 둘을 채운 기호와 빈 기호로 그린다
    stopifnot("denominator" %in% names(am))
    for (i in seq_len(nrow(am))) {
      add("cargo", sprintf("%s, AMR (%s), denominator %s: OR",
                           am$element[i], am$subset[i], am$denominator[i]),
          sprintf("%.2f (%.2f to %.2f)", am$OR[i], am$lo[i], am$hi[i]),
          "cargo_step3_amr_enrichment.tsv",
          sprintf("p_adj %.2g, %d inside of %d, %d outside of %d",
                  am$p_adj[i], am$inside_gene[i], am$inside_cds[i],
                  am$outside_gene[i], am$outside_cds[i]))
      # 2026-11-25. 본문이 요소 내부의 AMR 밀도를 비율로 쓴다. 분자와 분모는 위
      # 주석에 있었지만 **비율 자체가 없어서** 재실행 때 본문 값이 따라 바뀌는지
      # 볼 수가 없었다. 파생값일수록 대조할 줄이 있어야 한다. 어느 부분집합을
      # 인용할지 모르므로 행마다 붙인다
      add("cargo", sprintf("%s, AMR (%s), denominator %s: density inside (%%)",
                           am$element[i], am$subset[i], am$denominator[i]),
          sprintf("%.4f", 100 * am$inside_gene[i] / am$inside_cds[i]),
          "cargo_step3_amr_enrichment.tsv",
          sprintf(paste("%d genes in %s coding sequences inside the element;",
                        "the denominator follows the composition convention, so a",
                        "coding sequence inside both element types is counted for each"),
                  am$inside_gene[i], format(am$inside_cds[i], big.mark = ",")))
    }
    say("  AMRFinderPlus rows added: %d", 2L * nrow(am))
  } else {
    say("  AMRFinderPlus not run yet; the keyword class stands in for it and")
    say("  must not be reported as a count of resistance determinants")
  }
}

## ------------------------------- 7c-1. 항생제 복용 민감도 (2026-12-08) ----
# 204 명 중 18 명이 등록 시점에 항생제를 복용 중이었고 유전체 152 개를 낸다.
# 접합성 요소 안의 획득 내성 농축이 그 유전체들에 기대고 있는지 묻는다.
#
# 개인별 투약 기록은 공개하지 않기로 했다(동의 범위 문제). 공개되는 것은 아래
# 추정치뿐이다. 보조표에 복용 여부 열을 넣지 않는 대신 이 arm 으로 답한다.
#
# 같은 코드에 유전체 집합만 바꿔 돌렸다. cargo_step2_composition.R 과
# cargo_step3_amr.R 에 선택적 필터를 달았고, 인자 없이 돌리면 기존과 같다.
#   Rscript cargo_step2_composition.R abx_keep_no_abx.txt no_abx
#   Rscript cargo_step3_amr.R         abx_keep_no_abx.txt no_abx
#
# 복용자 단독 적합은 돌리지 않는다. 유전체 152 개에 유전체 층화 MH 라 구간이
# 넓어 무엇도 가르지 못하고, 넓은 구간은 "차이가 있을 수도 있다" 로 잘못 읽힌다.
abx <- list(
  list(f_full = "cargo_step2_enrichment_by_class.tsv",
       f_sub  = "cargo_step2_enrichment_by_class_no_abx.tsv",
       key    = "cargo_class", val = "acquired resistance determinant (keyword)",
       lab    = "keyword class, the value the manuscript quotes"),
  list(f_full = "cargo_step3_amr_enrichment.tsv",
       f_sub  = "cargo_step3_amr_enrichment_no_abx.tsv",
       key    = "subset", val = "all",
       lab    = "AMRFinderPlus, all calls, every CDS in the denominator"))

for (a in abx) {
  p_full <- file.path(FUN, a$f_full); p_sub <- file.path(FUN, a$f_sub)
  if (!file.exists(p_sub)) {
    say("  %s 가 없다. 민감도를 건너뛴다", a$f_sub); next
  }
  x1 <- fread(p_full); x2 <- fread(p_sub)
  if ("denominator" %in% names(x1)) { x1 <- x1[denominator == "all"]; x2 <- x2[denominator == "all"] }
  for (el in c("ICE", "prophage")) {
    r1 <- x1[element == el & get(a$key) == a$val]
    r2 <- x2[element == el & get(a$key) == a$val]
    if (!nrow(r1) || !nrow(r2)) next
    add("sensitivity",
        sprintf("acquired resistance inside %s, participants on antibiotics removed (%s)",
                el, a$lab),
        sprintf("OR %.2f (%.2f to %.2f) over all genomes, %.2f (%.2f to %.2f) with the 152 genomes from the 18 participants removed",
                r1$OR, r1$lo, r1$hi, r2$OR, r2$lo, r2$hi),
        sprintf("%s + %s", a$f_full, a$f_sub),
        "same genome-stratified Mantel-Haenszel estimator, genome set changed only; the individual medication records are not published")
    say("  %-9s %-34s OR %.2f -> %.2f", el, substr(a$lab, 1, 34), r1$OR, r2$OR)
  }
}
add("sensitivity", "participants on antibiotics at enrolment",
    "18 of 204, contributing 152 of 1,909 genomes",
    "antibiotics_info.xlsx + phase5_analysis_table_bakta.csv",
    "the remaining 185 participants contribute 1,757 genomes; no participant is missing a record")

## ------------------------------------------------- 7d. 2026-11-23 추가 ----
# writing 채팅이 문서를 맞춰 보니 본문에 쓸 수 몇 개가 등록부에 없고 로그에서만
# 나왔다. 로그는 덮어쓰이고 스크립트가 바뀌면 재현되지 않는다. 여기에 모은다.
hr("7d. numbers the manuscript quotes that were only in logs")

## (1) R3 의 밀도. weekend_analyses.R 의 화면 출력에만 있었다
dz <- fread(file.path(FUN, "adf_density_by_region.csv"))
d_in  <- dz[, sum(n_in)  / sum(inside  / 1e6)]
d_out <- dz[, sum(n_out) / sum(outside / 1e6)]
okz   <- dz[inside > 0 & outside > 0]
cpz   <- wilcox.test(okz$dens_in, okz$dens_out, paired = TRUE)$p.value
add("localisation", "anti-defence density inside elements (per Mb)", round(d_in, 3),
    "adf_density_by_region.csv", "sum(n_in) / sum(inside length)")
add("localisation", "anti-defence density outside elements (per Mb)", round(d_out, 3),
    "adf_density_by_region.csv")
add("localisation", "density ratio, inside against outside", round(d_in / d_out, 2),
    "adf_density_by_region.csv",
    "pooled; this is the value Fig 3c labels, not a per-genome average")
add("localisation", "density, paired Wilcoxon P", signif(cpz, 3),
    "adf_density_by_region.csv",
    sprintf("%d genomes with length in both regions; only %d carry anti-defence in both, so most pairs have a zero on one side",
            nrow(okz), dz[dens_in > 0 & dens_out > 0, .N]))
say("  density inside %.2f /Mb, outside %.2f /Mb, ratio %.2f, P %.3g",
    d_in, d_out, d_in / d_out, cpz)

## (2) R3 의 우연 기대치. bakta_location_analysis.R 이 2026-11-23 부터 파일로 쓴다
f_ch <- file.path(FUN, "bakta_location_vs_chance.csv")
if (file.exists(f_ch)) {
  ch <- fread(f_ch)
  for (i in seq_len(nrow(ch))) {
    s <- ch$gene_set[i]
    add("localisation", sprintf("%s, judgeable genes", s), ch$genes_judgeable[i],
        "bakta_location_vs_chance.csv")
    add("localisation", sprintf("%s, inside an element", s),
        sprintf("%d (%.1f%%)", ch$genes_inside[i], ch$observed_pct[i]),
        "bakta_location_vs_chance.csv")
    add("localisation", sprintf("%s, expected by chance", s),
        sprintf("%.1f%%", ch$expected_pct[i]), "bakta_location_vs_chance.csv",
        "mean over genes of the share of that gene's contig covered by elements")
    add("localisation", sprintf("%s, observed over expected", s),
        sprintf("%.2f", ch$ratio[i]), "bakta_location_vs_chance.csv",
        "a lower bound: overlapping spans are summed and contig length is taken to the last CDS, both of which raise the expectation")
  }
  print(ch)
} else {
  say("*** bakta_location_vs_chance.csv 가 없다. bakta_location_analysis.R 을 먼저 돌릴 것 ***")
}

## (3) R4 의 anti-defence 오즈비. 계획서에만 있고 등록부에 행이 없었다
enz <- fread(file.path(FUN, "cargo_step2_enrichment_by_class.tsv"))
sub <- enz[grepl("anti-defence", cargo_class)]
sub[, el2 := fifelse(element == "ICE", "conjugation system", element)]
for (i in seq_len(nrow(sub)))
  add("cargo", sprintf("odds ratio, %s x %s", sub$el2[i], sub$cargo_class[i]),
      sprintf("%.2f [%.2f, %.2f], P_adj %.3g", sub$OR[i], sub$lo[i], sub$hi[i],
              sub$p_adj[i]),
      "cargo_step2_enrichment_by_class.tsv",
      sprintf("%d of %d coding sequences inside the element",
              sub$inside_gene[i], sub$inside_cds[i]))
print(sub[, .(el2, cargo_class, inside_gene, OR = round(OR, 2), p_adj = signif(p_adj, 3))])

## (4) R4 의 요소 안 anti-defence 개수. 247 / 253 / 249 가 어느 정의인지 함께 적는다
prz <- fread(file.path(FUN, "cargo_step2_products_all.tsv"))
for (k in c("ICE", "prophage")) {
  lab <- if (k == "ICE") "conjugation system" else k
  n_b <- prz[membership == k & cargo_class == "anti-defence (tool call)", sum(n)]
  n_a <- prz[membership %in% c(k, "both") & cargo_class == "anti-defence (tool call)", sum(n)]
  add("cargo", sprintf("anti-defence inside %s, Fig 4b basis", lab), n_b,
      "cargo_step2_products_all.tsv",
      "tool calls in this element type only; the genes inside both element types are left out, as panel b does")
  add("cargo", sprintf("anti-defence inside %s, Fig 4a basis", lab), n_a,
      "cargo_step2_products_all.tsv",
      "tool calls, with the genes inside both element types counted here as well, as the odds ratio does")
}
add("cargo", "anti-defence inside both element types", 6,
    "cargo_step2_products_all.tsv",
    "the only difference between the Fig 4a and Fig 4b counts; 254 appears in older drafts and no definition produces it")

## (4b) 층화가 결과를 바꾸는가. 2026-11-24
# Fig 4 의 오즈비는 유전체로 층화한 Mantel-Haenszel 값이다. 층화하지 않은 조야한
# 값과 얼마나 다른지가 "농축이 유전체 구성 때문인가" 에 답한다. 조야한 값은
# inside_gene, inside_cds, outside_gene, outside_cds 네 열에서 바로 나오고 그 넷이
# 이미 표에 있으므로, 열을 더하지 않고 여기서 계산해 요약만 등록한다.
crude_or <- function(ig, ic, og, oc) {
  a <- ig; b <- ic - ig; c <- og; d <- oc - og
  ifelse(a > 0 & b > 0 & c > 0 & d > 0, (a / b) / (c / d), NA_real_)
}
for (nm in c("cargo_step2_enrichment_by_class.tsv", "cargo_step3_amr_enrichment.tsv")) {
  f <- file.path(FUN, nm)
  if (!file.exists(f)) next
  z <- fread(f, sep = "\t")
  need <- c("inside_gene", "inside_cds", "outside_gene", "outside_cds", "OR")
  if (!all(need %in% names(z))) next
  z[, cr := crude_or(inside_gene, inside_cds, outside_gene, outside_cds)]
  z[, rr := cr / OR]
  lab <- if (grepl("by_class", nm)) "functional classes" else "resistance determinants"
  add("cargo", sprintf("unstratified over Mantel-Haenszel odds ratio, %s", lab),
      sprintf("median %.2f (%.2f to %.2f) over %d comparisons",
              median(z$rr, na.rm = TRUE), min(z$rr, na.rm = TRUE),
              max(z$rr, na.rm = TRUE), z[!is.na(rr), .N]),
      nm,
      "the crude odds ratio is computed here from the four count columns of the same table and is not a column of it; a ratio near one means stratifying on genome leaves the estimate where it was, so the enrichment is not a product of genome composition")
}

## (4c) 유형별 농축과 직접 비교. 2026-11-24 신설. Fig 4c 와 Supp Table S5
f4 <- file.path(FUN, "cargo_step4_adf_type_enrichment.tsv")
if (file.exists(f4)) {
  z4 <- fread(f4, sep = "\t")
  z4[, el := fifelse(element == "ICE", "conjugation system", "prophage")]
  for (i in which(z4$status == "estimated"))
    add("cargo", sprintf("odds ratio, %s x %s", z4$el[i], z4$adf_type[i]),
        sprintf("%.2f [%.2f, %.2f], P_adj %.3g", z4$OR[i], z4$lo[i], z4$hi[i],
                z4$p_adj[i]),
        basename(f4),
        sprintf("%d of %d coding sequences inside, %d of %d outside",
                z4$inside_gene[i], z4$inside_cds[i], z4$outside_gene[i],
                z4$outside_cds[i]))
  for (i in which(grepl("^every gene", z4$status)))
    add("cargo", sprintf("odds ratio, %s x %s", z4$el[i], z4$adf_type[i]),
        sprintf("unbounded, all %d inside", z4$inside_gene[i]), basename(f4),
        "every gene of this type lies inside the element, so the odds ratio has no upper value; this is the strongest case and not an absence of enrichment")
}
f5 <- file.path(FUN, "cargo_step4_adf_type_head_to_head.tsv")
if (file.exists(f5)) {
  z5 <- fread(f5, sep = "\t")
  add("cargo", "genomes carrying both a prophage and a conjugation system",
      format(max(z5$k_strata), big.mark = ","), basename(f5),
      "the strata of the direct comparison between the two element interiors")
  for (i in which(z5$status == "estimated"))
    add("cargo", sprintf("prophage against conjugation system, %s", z5$adf_type[i]),
        sprintf("%.2f [%.2f, %.2f], P_adj %.3g", z5$OR[i], z5$lo[i], z5$hi[i],
                z5$p_adj[i]),
        basename(f5),
        sprintf("%d inside prophages, %d inside conjugation systems; above one means more often in prophages. Genes inside both are set aside here, so the counts differ from the enrichment sheet by design",
                z5$prophage_gene[i], z5$ice_gene[i]))
  for (i in which(grepl("^found only inside prophages", z5$status)))
    add("cargo", sprintf("prophage against conjugation system, %s", z5$adf_type[i]),
        sprintf("found only inside prophages (%d against 0)", z5$prophage_gene[i]),
        basename(f5),
        "no gene of this type lies inside a conjugation system in the genomes carrying both, so no odds ratio exists")
}

## (5) 접합 쪽 anti-defence 의 구성. 틀을 정하는 수치다
# 2026-11-23. 분모가 위 오즈비 행들과 3 씩 다르다. `membership == "ICE"` 가 ICE 만
# 세고 양쪽 요소에 걸친 유전자를 빼기 때문이다. 위의 2x2 분자는 Fig 4a 규칙이라
# 그 유전자를 양쪽에 다 넣는다. 접합 415 = 도구호출 247 + 키워드 168 이고, 등록표의
# 키워드 행 171 은 걸친 3 개를 포함한다. 프로파지도 같다. 423 = 370 + 53 이고
# 키워드 행 56 이 같은 3 개를 포함한다.
# **도구호출과 키워드에 모두 걸려 두 번 세어진 것이 아니다.** 분류기가 CDS 하나에
# 한 범주만 주고 도구호출이 우선하므로 두 범주는 겹칠 수 없다.
ard <- prz[membership == "ICE" & grepl("anti-defence", cargo_class)]
ard_n <- ard[grepl("[Aa]ntirestriction|Ard|DUF1738|[Zz]incin|PcfK|SsDNA", product), sum(n)]
add("cargo", "anti-restriction share of anti-defence inside conjugation systems",
    sprintf("%d of %d (%.0f%%)", ard_n, ard[, sum(n)], 100 * ard_n / ard[, sum(n)]),
    "cargo_step2_products_all.tsv",
    "both anti-defence classes, tool call and keyword together; Ard family by name or by its domains. The denominator counts genes inside a conjugation system only, excluding those inside a prophage as well, so it is three lower than the sum of the two class rows above, which follow the Fig 4a convention and count such a gene on both sides. DISCUSSION_NOTES section 7 reports the same contrast on tool calls alone, 212 of 247 against 76 of 370, which is the like-for-like comparison. The two scopes agree")
php <- prz[membership == "prophage" & grepl("anti-defence", cargo_class)]
php_n <- php[grepl("[Aa]ntirestriction|Ard|DUF1738|[Zz]incin|PcfK|SsDNA", product), sum(n)]
add("cargo", "anti-restriction share of anti-defence inside prophages",
    sprintf("%d of %d (%.0f%%)", php_n, php[, sum(n)], 100 * php_n / php[, sum(n)]),
    "cargo_step2_products_all.tsv",
    "same scope as the conjugation row above: genes inside a prophage only, so the denominator is three lower than the sum of the two class rows, which count a gene inside both element types on both sides")
say("  anti-restriction share: conjugation %d/%d, prophage %d/%d",
    ard_n, ard[, sum(n)], php_n, php[, sum(n)])

## (6) R5 상호작용의 보정 P. 표에는 보정 전만 있었다
f_ia <- file.path(FUN, "mundlak_interaction_bakta.csv")
if (file.exists(f_ia)) {
  iaz <- unique(fread(f_ia)[, .(exposure, component, p_interaction, p_interaction_adj)])
  for (i in seq_len(nrow(iaz)))
    add("mundlak", sprintf("interaction internal against external, %s (%s)",
                           iaz$exposure[i], iaz$component[i]),
        sprintf("P %.3g, P_adj %.3g", iaz$p_interaction[i], iaz$p_interaction_adj[i]),
        "mundlak_interaction_bakta.csv",
        "internal is IS elements, external is prophages and conjugation systems")
  print(iaz)
}

## (7) anti-defence 유형별 전체 개수. 분모를 밝혀 쓰려면 필요하다
# 분모가 둘이다. 어감 규칙 10번이 **판정 가능한 유전자를 분모로 쓰고 밝히라**고
# 정했고 Fig 3d 와 본문이 그쪽이다. 전체 유전자를 분모로 쓰면 같은 유형이 다른
# 퍼센트가 되므로(Anti-CRISPR 14% 대 6%), 두 줄을 따로 등록하고 각각 분모를 적는다.
tz <- adl[, .(all = .N, judgeable = sum(ok == TRUE),
              inside = sum(inside == TRUE)), keyby = type][order(-all)]
for (i in seq_len(nrow(tz))) {
  nm <- narp(tz$type[i])
  add("localisation", sprintf("anti-defence type %s, total genes", nm), tz$all[i],
      "bakta_adf_location.csv",
      "every gene of this type, including those on contigs with no element")
  add("localisation", sprintf("anti-defence type %s, inside an element", nm),
      sprintf("%d of %d judgeable (%.1f%%)", tz$inside[i], tz$judgeable[i],
              100 * tz$inside[i] / tz$judgeable[i]),
      "bakta_adf_location.csv",
      "**this is the percentage Fig 3d draws and the text quotes.** The denominator is the judgeable genes, not all genes of the type (DECISION_RULES wording rule 10)")
}
print(tz)

## (8) 문턱별 잔존. 계획서와 민감도 표가 다른 값을 적고 있었다
dz2 <- fread(file.path(FUN, "phase5_analysis_table_bakta.csv"))
for (thr in c(7.5e5, 1e6)) {
  x <- dz2[N50 >= thr]
  keep <- x[, .N, by = species_cluster][N >= 5, species_cluster]
  y <- x[species_cluster %in% keep]
  lab <- sprintf("N50 >= %s", format(thr, big.mark = ",", scientific = FALSE))
  add("sensitivity", sprintf("%s, threshold only", lab),
      sprintf("%d strains, %d species", nrow(x), uniqueN(x$species_cluster)),
      "phase5_analysis_table_bakta.csv",
      "this is the set the sensitivity models are fitted on; the five-strain rule is not reapplied")
  add("sensitivity", sprintf("%s, five-strain rule reapplied", lab),
      sprintf("%d strains, %d species", nrow(y), uniqueN(y$species_cluster)),
      "phase5_analysis_table_bakta.csv",
      "the analysis set rebuilt at this threshold; the two differ and the text must say which it means")
  say("  %s: threshold only %d/%d, rule reapplied %d/%d", lab,
      nrow(x), uniqueN(x$species_cluster), nrow(y), uniqueN(y$species_cluster))
}

## (9) mock. 2026-12-06 에 통째로 뺐다.
#
# mock 벤치마크를 투고분에서 제외하기로 했다(은지님 결정). Results 의 문단,
# Methods 의 절차, 옛 보조표 S6 가 함께 빠졌다. 본문이 한 번도 가리키지 않는
# 수가 등록부에 남아 있으면, 다음에 보는 사람이 그것을 투고분의 일부로 읽는다.
# 등록부는 재실행을 위한 것이지 읽을거리가 아니라는 원칙을 따른다.
#
# 뺀 것은 두 묶음이다. tableS_mock_summary.csv 의 행 전부(benchmark 절 11 행)와,
# element_fp.csv 로 거짓 양성을 wholeness / 100 kb 길이 규칙 / 미해소로 가르던
# 블록(2 행)이다.
#
# 분석과 자료는 서버에 그대로 있다. tableS_mock.R, mock_bench*.sh, mock_truth.sh,
# check_mock_*.R 이 그대로 돌고, 150_collect_submission.R 의 EXCLUDE 에 사유가
# 적혀 있다. 심사에서 검출 성능을 물으면 이 블록을 되살려 먼저 등록한 뒤 쓴다.


## -------------------------------------------------------- 8. discarded ----
hr("8. analyses that did not yield")
add("discarded", "accessory-genome plasticity",
    "defence-IS coefficient fell only 12.6% after adjustment",
    "plasticity_analysis.R log",
    "133 species with a pangenome; plasticity relates to both sides but does not explain the association")
add("discarded", "defence island to ICE proximity",
    "0.79x at overlap, 1.02x within 10 kb, 0.74x within 50 kb",
    "weekend_analyses.R log",
    "only 59 islands share a contig with an ICE; not reportable; island set from the Prokka run (count also 663)")
add("discarded", "interaction sensitivity at N50 >= 1 Mb",
    "same sign, p 3.5e-07",
    "phase5_interaction.R log",
    "recompute on the Bakta table before citing: this was computed on the Prokka table and survives only in a log. Moved here from the interaction section on 2026-11-23")
say("  plasticity: does not explain the defence-IS association")
say("  island-ICE proximity: not measurable, 59 islands")
say("  interaction N50 sensitivity: Prokka 표 값, 재계산 전에는 인용 불가")
say("  island-ICE co-occurrence: moved to section 3b (Bakta)")

## ------------------------------------------------------------ 9. tools ----
hr("9. tools and versions")
add("tools", "annotation", "Bakta 1.12.1, DB v6.0 full", "phase2_bakta_cluster.sh",
    "--keep-contig-headers required; Prokka named a third as many transposases")
add("tools", "prophage", "geNomad, default score cutoff", "phase2_genomad.sh",
    "VirSorter2 agreed at rho 0.72 on 155 genomes; PhiSpy did not fit MAGs")
add("tools", "prophage quality", "CheckV", "phase2_genomad.sh",
    "reported, not used as a filter")
add("tools", "conjugation systems", "CONJScan 2.1.0, Chromosome models",
    "bakta_rerun_systems.sh",
    "no AICE models; Actinomycetota detection is 1%, results unchanged when excluded; the models were not filtered, so T4SS, MOB and dCONJ are all retained")
add("tools", "defence", "DefenseFinder, models 3.1.0", "bakta_rerun_systems.sh")
add("tools", "anti-defence", "AntiDefenseFinder via defense-finder -A",
    "bakta_rerun_systems.sh")
add("tools", "pangenome", "Panaroo, strict mode", "run_pangenome",
    "133 of 138 species; 5 rejected for invalid gene sequences")
add("tools", "prophage interval parsing", "corrected 2026-09-22",
    "fix_prophage_contigs.sh",
    "2,920 of 3,265 intervals carried a trailing pipe in the contig name and were dropped from every coordinate join; all localisation results predate the fix and were recomputed")

## ------------------------------------------------------------- write ----
out <- rbindlist(R)
fwrite(out, file.path(FUN, "FINAL_NUMBERS.csv"))
hr("done")
say("rows %d, sections %d", nrow(out), uniqueN(out$section))
print(out[, .N, by = section])
say("")
say("written: %s", file.path(FUN, "FINAL_NUMBERS.csv"))
say("")
say("every number in the manuscript should trace to a row here. if a figure")
say("needs a value that is not in this table, add it here first.")
