#!/usr/bin/env Rscript
# 140_source_data.R   (v2, 2026-10-12)
#
# v2 follows the renumbering. The cargo figure became Fig 4, so the relations
# figure is Fig 5 and the species figure is Fig 6. Reading the old names would have produced a Source Data file whose
# sheet labels pointed at the wrong figures, which is the kind of error nobody
# notices until a reviewer does.
#
# Source Data file for the main figures: one sheet per panel, holding the data
# each panel actually plots. The data are taken from the saved ggplot objects,
# so the file cannot drift from the figures.
#
# Panel objects come from the figure scripts:
#   Fig 1  figures_204/fig1a.rds ... fig1d.rds        26_fig1a_workflow.R, 27_fig1bcd_species.R
#   Fig 2  figures_204/panels/Fig2a.rds, Fig2b.rds    133_fig2_landscape.R
#   Fig 3  figures_204/panels/Fig3a.rds ... e         120_fig3_localisation.R
#   Fig 4  figures_204/panels/Fig4a.rds ... d         135_fig4_cargo.R
#   Fig 5  figures_204/panels/Fig5a.rds ... d         121_fig5_relations.R
#   Fig 6  figures_204/panels/Fig6a.rds ... e         130_fig6_species.R
# Run the figure scripts first; a missing panel stops the run.
#
# A panel whose layers carry their own data (medians, brackets, pooled estimates)
# gets one sheet per data frame: Fig3e, Fig3e_2, ... Decoration layers with at most
# two columns (reference lines, single labels) are left out.
# Each sheet keeps only the columns the plot uses (aesthetics and facets) plus
# identifiers; list columns are dropped and factors are written as text.
#
# 2026-10-26. Fig 2 lost two panels. The IS families panel went to the
# supplementary IS figure and the defense island panel to a supplementary figure
# of its own, so Fig 2 is now a and b and the variance panel is b. The island
# supplementary figure is listed by content and not by a number: supplementary
# figures that are added or moved from here on carry a working name, and the
# numbers are assigned in one pass at the end, as is already done for the
# supplementary tables (tableS_r5.R). Numbering early means that inserting one
# figure moves a script name, an output name, a legend title, a citation in the
# text and a sheet name here, and missing one of those is how the Fig 4 sheet
# came to hold another figure's data in October.
#
# output: source_data/Source_Data.xlsx
# usage:  conda activate R44_env ; Rscript 140_source_data.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(openxlsx)
})

ROOT <- path.expand("~/Analysis/CRISPRome")
FIG  <- file.path(ROOT, "figures_204")
OUT  <- file.path(ROOT, "source_data"); dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

panels <- c(
  setNames(file.path(FIG, sprintf("fig1%s.rds", letters[1:4])), sprintf("Fig1%s", letters[1:4])),
  setNames(file.path(FIG, "panels", sprintf("Fig2%s.rds", letters[1:2])), sprintf("Fig2%s", letters[1:2])),
  setNames(file.path(FIG, "panels", sprintf("Fig3%s.rds", letters[1:5])), sprintf("Fig3%s", letters[1:5])),
  # 2026-11-24. Fig 4 gained a fourth panel. The per-anti-defense-type odds
  # ratios went in as c and the AMR panel moved to d.
  setNames(file.path(FIG, "panels", sprintf("Fig4%s.rds", letters[1:4])), sprintf("Fig4%s", letters[1:4])),
  # 2026-11-19. 다섯에서 넷으로. 내부/외부 상호작용 패널을 뺐고 뒤 글자가 당겨졌다
  setNames(file.path(FIG, "panels", sprintf("Fig5%s.rds", letters[1:4])), sprintf("Fig5%s", letters[1:4])),
  setNames(file.path(FIG, "panels", sprintf("Fig6%s.rds", letters[1:5])), sprintf("Fig6%s", letters[1:5])),
  # 2026-10-20 신설. Supplementary Figure 여섯 개.
  #
  # 본 그림의 rds 는 ggplot 객체이고 Supp Fig 의 rds 는 data.table 이다. 본 그림은
  # 플롯 객체에서 변수를 뽑아내야 하지만, Supp Fig 은 저장할 때 이미 패널이 그리는
  # 열만 담았기 때문에 그 기계가 필요 없다. frames() 가 둘을 구분한다.
  # 2026-12-06. **시트 이름과 파일 이름이 다르다.** 왼쪽이 디스크의 패널 파일,
  # 오른쪽이 원고의 그림 번호다. 섬 그림이 S4 자리에 들어가면서 뒤가 한 칸씩
  # 밀렸는데 스크립트의 출력 이름은 따라가지 않았다. 심사자가 보는 것은 원고
  # 번호이므로 시트는 원고를 따른다.
  #
  #   원고 S1  <- FigS1a,b            catalog quality        (같음)
  #   원고 S2  <- FigS2a-d            N50 thresholds         (같음)
  #   원고 S3  <- FigS3a-c            IS families            (같음)
  #   원고 S4  <- FigS_islandsa-c     defense islands        S_islands.R
  #   원고 S5  <- FigS4a-c            element spans          S04_element_spans.R
  #   원고 S6  <- FigS5a,b            functional classes     S05_cargo_composition.R
  #
  # 여기서 조심할 것이 하나 있다. 원고 S6 의 자료는 파일 FigS5a,b 에서 오는데
  # 디스크에는 FigS6a,b 라는 파일이 따로 있다. 그것은 투고분에서 뺀 종별 이질성
  # 그림이다. 이름만 보고 집으면 **싣는 그림 대신 안 싣는 그림의 자료가 나간다.**
  # 아래 SKIP_FILES 가 그 두 파일을 파일 이름으로 건너뛴다.
  setNames(file.path(FIG, "panels", sprintf("FigS1%s.rds", letters[1:2])), sprintf("FigS1%s", letters[1:2])),
  setNames(file.path(FIG, "panels", sprintf("FigS2%s.rds", letters[1:4])), sprintf("FigS2%s", letters[1:4])),
  setNames(file.path(FIG, "panels", sprintf("FigS3%s.rds", letters[1:3])), sprintf("FigS3%s", letters[1:3])),
  setNames(file.path(FIG, "panels", sprintf("FigS_islands%s.rds", letters[1:3])), sprintf("FigS4%s", letters[1:3])),
  setNames(file.path(FIG, "panels", sprintf("FigS4%s.rds", letters[1:3])), sprintf("FigS5%s", letters[1:3])),
  setNames(file.path(FIG, "panels", sprintf("FigS5%s.rds", letters[1:2])), sprintf("FigS6%s", letters[1:2])))
miss <- panels[!file.exists(panels)]
if (length(miss)) stop("missing panel objects:\n  ", paste(miss, collapse = "\n  "),
                       "\nrun the figure scripts first")

# 2026-11-24. The list above is written by hand, so a panel added to a figure
# script is simply not read and nothing fails: Fig 4d sat on disk unused for a
# run. Stop when a saved panel is not listed. A panel left out on purpose goes
# in SKIP_PANELS with the reason.
# 2026-12-06. 점검을 **파일 이름** 기준으로 바꿨다. 시트 이름이 파일 이름과 달라진
# 뒤로는 names(panels) 와 디스크를 맞대면 모든 파일이 "목록에 없음" 으로 걸린다.
SKIP_FILES <- c(
  # 2026-11-22. 종별 이질성 그림을 투고분에서 뺐다. 싣지 않는 그림의 Source Data 를
  # 만들면 심사자가 본문에 없는 그림을 찾게 된다. 사유는 150_collect_submission.R 의
  # EXCLUDE 에 있다. 파일은 심사 답변용으로 남겨 둔다.
  #
  # **이 두 이름이 원고의 S6 가 아니다.** 원고 S6 는 FigS5a,b 에서 온다. 위 표를 볼 것.
  "FigS6a", "FigS6b")
.on_disk <- list.files(file.path(FIG, "panels"), pattern = "\\.rds$")
.on_disk <- sub("\\.rds$", "", .on_disk)
.listed  <- sub("\\.rds$", "", basename(panels))
.extra   <- setdiff(.on_disk, c(.listed, SKIP_FILES))
if (length(.extra)) stop("panel objects on disk but not listed above:\n  ",
                         paste(.extra, collapse = "\n  "),
                         "\n패널을 추가했으면 panels 목록에 넣을 것")
# 시트 이름이 겹치면 한쪽이 조용히 덮인다. 매핑을 손으로 쓰므로 반드시 본다
if (anyDuplicated(names(panels)))
  stop("시트 이름이 겹친다: ",
       paste(unique(names(panels)[duplicated(names(panels))]), collapse = ", "))
say("패널 %d 개, 시트 이름 %d 개. 건너뛴 파일: %s",
    length(panels), uniqueN(names(panels)), paste(SKIP_FILES, collapse = ", "))

# columns used by the plot: every variable named in the plot or layer aesthetics,
# facet variables, and identifiers that let a row be traced back
ID_COLS <- c("genome_id", "species_cluster", "species", "species_name", "order_grp",
             "cell", "outcome", "exposure", "anti", "family", "cat", "set",
             # Fig 4 (cargo) carries its own identifiers: the functional class,
             # the element, the AMRFinderPlus subset and denominator, and the
             # anti-defence system type.
             "element", "cargo_class", "comparison", "subset", "denominator",
             "type", "adf_sys", "lab", "lab_t", "sub_lab", "den_lab")
used_vars <- function(p, l = NULL) {
  maps <- c(as.list(p$mapping), if (!is.null(l)) as.list(l$mapping))
  v <- unlist(lapply(maps, function(q) {
    if (rlang::is_quosure(q)) all.vars(rlang::quo_get_expr(q))
    else if (is.language(q)) all.vars(q)
    else character(0)
  }))
  fv <- tryCatch(c(names(p$facet$params$facets), names(p$facet$params$rows),
                   names(p$facet$params$cols)), error = function(e) character(0))
  unique(c(v, fv))
}
clean <- function(x, vars) {
  x <- as.data.table(x)
  keep <- names(x)[!vapply(x, is.list, logical(1))]
  sel <- intersect(keep, unique(c(vars, ID_COLS)))
  if (length(sel)) keep <- sel
  x <- x[, ..keep]
  for (k in names(x)) if (is.factor(x[[k]])) set(x, j = k, value = as.character(x[[k]]))
  x
}
# decoration layers (reference lines, single labels) carry at most two columns and
# are left out
frames <- function(p) {
  # Supp Fig 의 rds 는 data.table 이다. 저장할 때 이미 걸렀으므로 그대로 쓴다.
  if (is.data.frame(p)) {
    x <- as.data.table(p)
    for (k in names(x)) if (is.factor(x[[k]])) set(x, j = k, value = as.character(x[[k]]))
    return(list(x))
  }
  out <- list()
  if (is.data.frame(p$data) && nrow(p$data) > 0) {
    # the main data serve the plot mapping and every layer that has no data of its
    # own (error bars, value labels), so all of their variables are kept
    inherit <- Filter(function(l) !is.data.frame(l$data), p$layers)
    v <- unique(c(used_vars(p, NULL), unlist(lapply(inherit, function(l) used_vars(p, l)))))
    out[[1]] <- clean(p$data, v)
  }
  base <- if (is.data.frame(p$data)) p$data else NULL
  for (l in p$layers) {
    ld <- l$data
    if (!is.data.frame(ld) || nrow(ld) == 0 || ncol(ld) <= 2) next
    if (!is.null(base) && identical(ld, base)) next
    out[[length(out) + 1]] <- clean(ld, used_vars(p, l))
  }
  out
}

wb <- createWorkbook()
readme <- list()
hs <- createStyle(textDecoration = "bold")
for (nm in names(panels)) {
  fs <- frames(readRDS(panels[[nm]]))
  if (!length(fs)) { say("%-6s no data frame (skipped)", nm); next }
  for (i in seq_along(fs)) {
    sh <- if (i == 1) nm else sprintf("%s_%d", nm, i)
    addWorksheet(wb, sh)
    writeData(wb, sh, fs[[i]], headerStyle = hs)
    readme[[length(readme) + 1]] <- data.table(sheet = sh, figure_panel = nm,
                                               rows = nrow(fs[[i]]), columns = ncol(fs[[i]]))
    say("%-8s %6d rows  %3d columns", sh, nrow(fs[[i]]), ncol(fs[[i]]))
  }
}

rd <- rbindlist(readme)
addWorksheet(wb, "README")
writeData(wb, "README", data.table(note = c(
  "Source Data for the figures of the mobilome x defensome manuscript.",
  "Sheets named Fig1a to Fig6e are the main figures; the rest are supplementary.",
  "A supplementary sheet whose name carries no number (FigS_islands) belongs to a",
  "figure whose number is assigned at submission; the figure legend names it.",
  "Each sheet holds the data plotted in one figure panel.",
  "Sheets with a suffix (_2, _3) hold data of additional layers of the same panel,",
  "such as medians, pooled estimates or significance brackets.",
  "Only the columns used in the plot, and identifiers, are kept.",
  sprintf("Generated %s by 140_source_data.R.", format(Sys.Date())))), colNames = FALSE)
writeData(wb, "README", rd, startRow = 8, headerStyle = hs)
worksheetOrder(wb) <- c(length(sheets(wb)), seq_len(length(sheets(wb)) - 1))

f <- file.path(OUT, "Source_Data.xlsx")
saveWorkbook(wb, f, overwrite = TRUE)
say("")
say("written: %s (%d panel sheets)", f, nrow(rd))
