#!/usr/bin/env Rscript
# cargo_step1_membership.R   v6
#
# Step 1 of the cargo annotation: decide, for every CDS in the 1,909 analysis
# strains, whether it lies inside a prophage, inside an ICE, or outside both.
#
# Nothing is interpreted here. This step builds the membership table and prints
# enough diagnostics to see whether each join worked. Step 2 is written after
# this output has been read.
#
# v2 fixes three things found in the v1 run.
#
#   The Bakta tsv has five one-column comment lines before a nine-column
#   header. Reading it with header=FALSE makes fread decide the file has one
#   column and fail on the first data row; fill=TRUE pads short rows but
#   cannot widen the table. v2 starts reading at the header line. v1 also
#   swallowed the error in tryCatch and labelled every genome "no bakta tsv",
#   which hid the cause. The real message is now printed.
#
#   Bakta did not rename contigs in this run: the tsv already carries
#   opera_contig_90. The contig_1 renaming seen in the mock benchmark belongs
#   to that run, not this one. v2 therefore uses the names as they are and
#   only consults the json map if the Bakta and geNomad contig names turn out
#   not to overlap.
#
#   COG entries look like "COG:COG1940, COG:GK": a numbered orthologous group
#   and a one or two letter functional category. v1's pattern matched the
#   wrong substring of the numbered form. v2 keeps the two apart.
#
# v6 builds ICE spans the way weekend_analyses.R does, because that is where
# bakta_ice_intervals.csv comes from and Fig 3 reads it. Two differences from
# v5, both of which made this analysis disagree with Fig 3 about what an ICE
# is: a system on several contigs now yields a span on each rather than only on
# the contig carrying most of its genes, and a span over 100 kb is dropped.
# The system count, which FINAL_NUMBERS reports and the cross-check compares,
# is kept separately from the span count, which decides membership.
#
# v5 assigns a cargo class to every CDS rather than only to element interiors,
# so step 2 can test each class inside against outside within the same genome.
# The class definitions and the ICE threshold moved to cargo_classes.R, which
# both steps source.
#
# v4 applies the manuscript's ICE definition, wholeness >= 0.7. v3 spanned
# every system in best_solution.tsv, reproducing the collected CONJScan table
# exactly but giving 87% ICE carriage against the 26% in FINAL_NUMBERS. The
# threshold lives in bakta_recompute_all.R line 60 and the cross-check below
# now applies it on both sides.
#
# v3 fixes the same reading problem in the CONJScan output, which v2 left in
# place: best_solution.tsv has four one-field comment lines before a 22-field
# header, so inferring its shape gave a one-column table, no error, and zero
# ICEs for all 1,909 genomes. Reading now starts at the located header line,
# and a genome with no system is recognised by that line being absent. The ICE
# spans are also cross-checked against conjscan_bakta_systems.tsv per genome,
# so a silent shortfall cannot pass again.
#
# usage:  Rscript cargo_step1_membership.R
#   environment: R44_env
#   runtime: a few minutes

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

ROOT <- Sys.getenv("MAG_ROOT", unset = path.expand("~/Analysis/CRISPRome"))
WORK <- file.path(ROOT, "phase2")
BAK  <- "/kcgmSTO/userdata/bakta_run/bakta"
OUT  <- file.path(ROOT, "analysis/rework/function_204")
LIST <- file.path(OUT, "phase6_candidate_strains.csv")

# The ICE definition and the cargo classes live in cargo_classes.R, which both
# steps source, so the two cannot drift apart.
source(file.path(ROOT, "cargo_classes.R"))
stopifnot(exists("ICE_WHOLENESS"), exists("cargo_class"))

stopifnot(dir.exists(BAK), dir.exists(WORK), file.exists(LIST))

strains <- fread(LIST)
stopifnot("genome_id" %in% names(strains))
gl <- strains$genome_id
cat(sprintf("strains in the analysis set: %d\n", length(gl)))

first_err <- new.env(parent = emptyenv())
note_err <- function(where, g, e) {
  key <- paste0("e_", where)
  if (is.null(first_err[[key]])) {
    first_err[[key]] <- TRUE
    cat(sprintf("\n  first failure in %s, genome %s:\n    %s\n",
                where, g, conditionMessage(e)))
  }
  NULL
}

## ------------------------------------------------------------ bakta CDS ----
# Columns are read by position. The header line is itself a comment line and
# make.names would mangle "#Sequence Id", so the names it carries are replaced.
BK_COLS <- c("contig", "type", "start", "stop", "strand",
             "locus_tag", "gene", "product", "dbxrefs")

cds_table <- function(g) {
  f <- file.path(BAK, g, paste0(g, ".tsv"))
  if (!file.exists(f)) return("no tsv file")
  x <- tryCatch(
    fread(f, sep = "\t", skip = "#Sequence Id", header = TRUE,
          quote = "", colClasses = "character", showProgress = FALSE,
          blank.lines.skip = TRUE),
    error = function(e) { note_err("cds_table", g, e); NULL })
  if (is.null(x)) return("fread failed")
  if (!nrow(x)) return("empty tsv")
  nc <- min(ncol(x), length(BK_COLS))
  x <- x[, 1:nc, with = FALSE]
  setnames(x, BK_COLS[1:nc])
  for (cn in setdiff(BK_COLS, names(x))) x[, (cn) := NA_character_]
  x <- x[!is.na(contig) & !startsWith(contig, "#")]
  x <- x[tolower(type) == "cds"]
  if (!nrow(x)) return("no cds rows")
  x[, start := as.integer(start)]
  x[, stop  := as.integer(stop)]
  x <- x[!is.na(start) & !is.na(stop)]
  if (!nrow(x)) return("no usable coordinates")
  x[, genome_id := g]
  x[, c("genome_id", BK_COLS), with = FALSE]
}

## ------------------------------------- contig name map, used only if needed --
name_map <- function(g) {
  f <- file.path(BAK, g, paste0(g, ".json"))
  if (!file.exists(f)) return(NULL)
  j <- tryCatch(fromJSON(f, simplifyVector = FALSE),
                error = function(e) { note_err("name_map", g, e); NULL })
  if (is.null(j) || is.null(j$sequences)) return(NULL)
  rows <- lapply(j$sequences, function(z) {
    bk <- if (!is.null(z$id)) z$id else z$simple_id
    og <- z$orig_id
    if (is.null(bk) || is.null(og)) return(NULL)
    data.table(bakta = as.character(bk), orig = as.character(og))
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) return(NULL)
  unique(rbindlist(rows))
}

## -------------------------------------------------------- prophage spans ----
# seq_name is <contig> for a whole viral contig and <contig>|provirus_<a>_<b>
# for an integrated region. The coordinates column carries "a-b" for
# proviruses and is empty for whole contigs, where the extent is `length`.
prophage_spans <- function(g) {
  f <- file.path(WORK, "genomad", g, paste0(g, "_summary"),
                 paste0(g, "_virus_summary.tsv"))
  if (!file.exists(f)) return(NULL)
  v <- tryCatch(fread(f, sep = "\t", colClasses = "character",
                      showProgress = FALSE),
                error = function(e) { note_err("prophage_spans", g, e); NULL })
  if (is.null(v) || !nrow(v)) return(NULL)
  nm <- names(v)
  sn <- if ("seq_name" %in% nm) v$seq_name else v[[1]]
  ln <- if ("length" %in% nm) suppressWarnings(as.numeric(v$length)) else
          rep(NA_real_, nrow(v))
  co <- if ("coordinates" %in% nm) v$coordinates else rep(NA_character_, nrow(v))
  co[co %in% c("", "NA", "N/A")] <- NA_character_
  contig <- sub("[|].*$", "", sn)
  a <- suppressWarnings(as.integer(sub("-.*$", "", co)))
  b <- suppressWarnings(as.integer(sub("^.*-", "", co)))
  whole <- is.na(a) | is.na(b)
  a[whole] <- 1L
  b[whole] <- as.integer(ln[whole])
  ok <- !is.na(a) & !is.na(b) & b > a
  if (!any(ok)) return(NULL)
  data.table(genome_id = g, kind = "prophage",
             element_id = sn[ok], contig = contig[ok],
             estart = a[ok], estop = b[ok])
}

## ------------------------------------------------------------- ICE spans ----
# One row per CONJScan system. best_solution.tsv columns by position:
#   2 hit_id (locus tag)   3 gene_name   5 model_fqn   6 sys_id
# A system occasionally has hits on more than one contig in a fragmented
# assembly; the contig carrying most of its genes is the one spanned, and the
# number of systems affected is reported.
ice_spans <- function(g, cds) {
  empty <- list(spans = NULL, split = 0L, genes = NULL, unmatched = 0L,
                n_sys = 0L, n_long = 0L)
  f <- file.path(WORK, "conjscan_bakta", g, "best_solution.tsv")
  if (!file.exists(f)) return(empty)

  # Four one-field comment lines precede a 22-field header. Letting fread
  # infer the shape of that gives a one-column table and no error, which is
  # how v2 reported zero ICEs for every genome. The header line is located
  # first and reading starts there. A genome with no system has no header
  # line at all, which is how the two cases are told apart.
  ln <- tryCatch(readLines(f, warn = FALSE),
                 error = function(e) { note_err("ice_spans read", g, e); NULL })
  if (is.null(ln) || !length(ln)) return(empty)
  h <- grep("^replicon\thit_id", ln)
  if (!length(h)) return(empty)
  if (h[1] >= length(ln)) return(empty)

  t <- tryCatch(fread(text = ln[h[1]:length(ln)], sep = "\t", header = TRUE,
                      quote = "", colClasses = "character", fill = TRUE,
                      blank.lines.skip = TRUE, showProgress = FALSE),
                error = function(e) { note_err("ice_spans parse", g, e); NULL })
  if (is.null(t) || !nrow(t)) return(empty)
  need <- c("hit_id", "gene_name", "model_fqn", "sys_id", "sys_wholeness")
  if (!all(need %in% names(t))) {
    if (ncol(t) < 9) return(empty)
    setnames(t, c(2, 3, 5, 6, 9), need, skip_absent = TRUE)
  }
  t <- t[, .(locus_tag = hit_id, gene_name, model_fqn, sys_id,
             wholeness = suppressWarnings(as.numeric(sys_wholeness)))]
  t <- t[!is.na(locus_tag) & locus_tag != "" & !startsWith(locus_tag, "#")]
  if (!nrow(t)) return(empty)

  # The manuscript counts a system as an ICE only at wholeness >= 0.7
  # (bakta_recompute_all.R line 60, which builds ice_sys and external_ICE).
  # Without this the spans cover every conjugation-related signal, including
  # relaxase-only and decayed systems, and carriage comes out at 87% against
  # the 26% in FINAL_NUMBERS. The cargo analysis has to describe the same
  # elements as Fig 4 and Fig 5, so the same threshold is applied here.
  t <- t[!is.na(wholeness) & wholeness >= ICE_WHOLENESS]
  if (!nrow(t)) return(empty)

  j <- merge(t, cds[, .(locus_tag, contig, start, stop)],
             by = "locus_tag", all.x = TRUE)
  unmatched <- j[is.na(contig), .N]
  j <- j[!is.na(contig)]
  if (!nrow(j)) { empty$unmatched <- unmatched
                  empty$genes <- NULL
                  return(empty) }

  # One span per system per contig, following weekend_analyses.R, which built
  # the intervals Fig 3 uses. v5 kept only the contig carrying most of a
  # system's genes, which put genes on the secondary contigs outside the
  # element they belong to.
  split_n <- j[, uniqueN(contig), by = sys_id][V1 > 1, .N]
  sp <- j[, .(estart = min(start), estop = max(stop), n_sys_genes = .N,
              has_t4ss = any(grepl("T4SS", gene_name, fixed = TRUE))),
          by = .(sys_id, contig)]

  # Spans longer than 100 kb are dropped whole, not truncated, again following
  # weekend_analyses.R. The genes of a dropped span stay flagged as conjugation
  # machinery, because they are, but they define no element interior.
  n_long <- sp[(estop - estart) > ICE_MAX_SPAN, .N]
  sp <- sp[(estop - estart) <= ICE_MAX_SPAN]
  if (!nrow(sp)) return(list(spans = NULL, split = split_n,
                             genes = j[, .(genome_id = g, locus_tag, sys_id)],
                             unmatched = unmatched, n_sys = uniqueN(j$sys_id),
                             n_long = n_long))

  sp[, `:=`(genome_id = g, kind = "ICE",
            element_id = paste0(sys_id, "@", contig))]
  list(spans = sp[, .(genome_id, kind, element_id, contig, estart, estop,
                      n_sys_genes, has_t4ss)],
       split = split_n,
       genes = j[, .(genome_id = g, locus_tag, sys_id)],
       unmatched = unmatched,
       n_sys = uniqueN(j$sys_id),
       n_long = n_long)
}

## ------------------------------------------- defence and anti-defence sets ---
# protein_in_syst is a comma-separated list of locus tags. Used only to flag
# which CDS belong to a called system, so step 2 need not re-derive them from
# product names.
sys_locus <- function(path, label) {
  if (!file.exists(path)) {
    cat(sprintf("  WARNING: %s not found, %s flags will be empty\n",
                path, label))
    return(data.table(genome_id = character(), locus_tag = character(),
                      sys_type = character()))
  }
  s <- fread(path, sep = "\t", colClasses = "character", showProgress = FALSE)
  gcol <- names(s)[1]
  pc <- if ("protein_in_syst" %in% names(s)) "protein_in_syst" else names(s)[6]
  tc <- if ("type" %in% names(s)) "type" else names(s)[3]
  s <- s[, .(genome_id = get(gcol), prot = get(pc), sys_type = get(tc))]
  s <- s[!is.na(prot) & prot != ""]
  out <- s[, .(locus_tag = trimws(unlist(strsplit(prot, "[,; ]+")))),
           by = .(genome_id, sys_type)][locus_tag != ""]
  unique(out, by = c("genome_id", "locus_tag"))
}

cat("\n== reading system tables\n")
def_lt <- sys_locus(file.path(WORK, "defence_bakta_systems.tsv"), "defence")
adf_lt <- sys_locus(file.path(WORK, "anti_bakta_systems.tsv"), "anti-defence")
cat(sprintf("  defence genes      %d, %d genomes\n",
            nrow(def_lt), uniqueN(def_lt$genome_id)))
cat(sprintf("  anti-defence genes %d, %d genomes\n",
            nrow(adf_lt), uniqueN(adf_lt$genome_id)))
setkey(def_lt, genome_id)
setkey(adf_lt, genome_id)

## ---------------------------------------------------------- COG parsing ----
# "COG:COG1940, COG:GK" holds a numbered group and a functional category.
# The lookahead keeps the numbered form out of the category match.
cog_category <- function(dbx) {
  out <- rep(NA_character_, length(dbx))
  m <- regexpr("COG:(?!COG[0-9])[A-Z]+", dbx, perl = TRUE)
  hit <- m > 0
  if (any(hit)) out[hit] <- sub("^COG:", "", regmatches(dbx, m))
  out
}
cog_id <- function(dbx) {
  out <- rep(NA_character_, length(dbx))
  m <- regexpr("COG:COG[0-9]+", dbx, perl = TRUE)
  hit <- m > 0
  if (any(hit)) out[hit] <- sub("^COG:", "", regmatches(dbx, m))
  out
}

## ----------------------------------------------------------------- main ----
inside_rows <- vector("list", length(gl))
count_rows  <- vector("list", length(gl))
# n_ice_sys counts systems, which is what FINAL_NUMBERS reports and what the
# cross-check below compares. n_ice_span counts the spans actually used to
# decide membership, which differ: one per contig, and none over 100 kb.
diag <- data.table(genome_id = gl, n_cds = 0L, n_contig_bk = 0L,
                   n_prophage = 0L, n_ice_sys = 0L, n_ice_span = 0L,
                   ice_split = 0L, ice_long = 0L,
                   ice_unmatched = 0L, n_cog = 0L,
                   pv_contig_hit = NA_real_, used_map = FALSE,
                   status = NA_character_)

cat("\n== per genome\n")
t0 <- Sys.time()
for (i in seq_along(gl)) {
  g <- gl[i]
  if (i %% 200 == 0)
    cat(sprintf("  %d / %d  (%.1f min)\n", i, length(gl),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  cds <- cds_table(g)
  if (is.character(cds)) { diag[i, status := cds]; next }
  diag[i, `:=`(n_cds = nrow(cds), n_contig_bk = uniqueN(cds$contig))]

  pv <- prophage_spans(g)

  # Do the Bakta and geNomad contig names refer to the same things? If not,
  # try the json map once. Recorded per genome so the run can be checked.
  if (!is.null(pv)) {
    hit <- mean(pv$contig %in% unique(cds$contig))
    diag[i, pv_contig_hit := hit]
    if (hit < 0.5) {
      nm <- name_map(g)
      if (!is.null(nm)) {
        cds2 <- merge(cds, nm, by.x = "contig", by.y = "bakta", all.x = TRUE)
        if (cds2[is.na(orig), .N] == 0) {
          cds2[, contig := orig][, orig := NULL]
          hit2 <- mean(pv$contig %in% unique(cds2$contig))
          if (hit2 > hit) {
            cds <- cds2
            diag[i, `:=`(used_map = TRUE, pv_contig_hit = hit2)]
          }
        }
      }
    }
  }

  ic <- ice_spans(g, cds)
  diag[i, `:=`(n_prophage = if (is.null(pv)) 0L else nrow(pv),
               n_ice_span = if (is.null(ic$spans)) 0L else nrow(ic$spans),
               n_ice_sys = ic$n_sys, ice_long = ic$n_long,
               ice_split = ic$split, ice_unmatched = ic$unmatched)]

  spans <- rbindlist(list(
    if (!is.null(pv)) pv[, .(kind, element_id, contig, estart, estop)],
    if (!is.null(ic$spans)) ic$spans[, .(kind, element_id, contig,
                                         estart, estop)]
  ), use.names = TRUE, fill = TRUE)

  cds[, `:=`(in_prophage = FALSE, in_ice = FALSE,
             prophage_id = NA_character_, ice_id = NA_character_)]

  if (nrow(spans)) {
    # A CDS counts as inside if its midpoint falls in the span. Midpoint
    # rather than full containment, because element boundaries are called
    # from sequence features and clip the terminal genes.
    cds[, mid := (start + stop) %/% 2L]
    for (k in seq_len(nrow(spans))) {
      s <- spans[k]
      idx <- cds[contig == s$contig & mid >= s$estart & mid <= s$estop,
                 which = TRUE]
      if (!length(idx)) next
      if (s$kind == "prophage")
        cds[idx, `:=`(in_prophage = TRUE, prophage_id = s$element_id)]
      else
        cds[idx, `:=`(in_ice = TRUE, ice_id = s$element_id)]
    }
    cds[, mid := NULL]
  }

  # the CONJScan system genes are machinery, not cargo
  cds[, is_conj_machinery := FALSE]
  if (!is.null(ic$genes) && nrow(ic$genes))
    cds[locus_tag %in% ic$genes$locus_tag, is_conj_machinery := TRUE]

  cds[, `:=`(def_sys = NA_character_, adf_sys = NA_character_)]
  dg <- def_lt[.(g), nomatch = 0L]
  ag <- adf_lt[.(g), nomatch = 0L]
  if (nrow(dg)) cds[dg, def_sys := i.sys_type, on = "locus_tag"]
  if (nrow(ag)) cds[ag, adf_sys := i.sys_type, on = "locus_tag"]

  cds[, `:=`(cog_cat = cog_category(dbxrefs), cog = cog_id(dbxrefs))]
  diag[i, n_cog := cds[!is.na(cog_cat), .N]]

  # The class is assigned for every CDS, not only element interiors, so step 2
  # can test each class inside against outside within the same genome. v4 kept
  # product strings only for the interiors, which left the composition table
  # descriptive with nothing to compare it against.
  cds[, cargo_class := cargo_class(product, adf_sys, def_sys,
                                   is_conj_machinery)]

  cds[, membership := fifelse(in_prophage & in_ice, "both",
                       fifelse(in_prophage, "prophage",
                        fifelse(in_ice, "ICE", "outside")))]

  inside_rows[[i]] <- cds[membership != "outside",
    .(genome_id, locus_tag, contig, start, stop, strand, gene, product,
      cog, cog_cat, cargo_class, membership, prophage_id, ice_id,
      is_conj_machinery, def_sys, adf_sys)]

  count_rows[[i]] <- cds[, .(n_cds = .N,
                             n_cog = sum(!is.na(cog_cat)),
                             n_def = sum(!is.na(def_sys)),
                             n_adf = sum(!is.na(adf_sys)),
                             n_conj_machinery = sum(is_conj_machinery)),
                         by = .(genome_id, membership, cargo_class)]

  diag[i, status := "ok"]
}

cat(sprintf("  done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

cat("\n===== status =====\n")
print(diag[, .N, by = status][order(-N)])

ok <- diag[status == "ok"]
cat(sprintf("\ngenomes usable: %d of %d\n", nrow(ok), nrow(diag)))
if (!nrow(ok)) {
  fwrite(diag, file.path(OUT, "cargo_step1_diag.tsv"), sep = "\t")
  stop("no usable genomes; the status table and the first failure message ",
       "above say why. Nothing was written except the diagnostics.")
}

inside <- rbindlist(inside_rows, use.names = TRUE, fill = TRUE)
counts <- rbindlist(count_rows,  use.names = TRUE, fill = TRUE)

## ---------------------------------------------------------- diagnostics ----
cat(sprintf("CDS total: %s\n", format(sum(ok$n_cds), big.mark = ",")))
cat(sprintf("COG category assigned to %.1f%% of CDS\n",
            100 * sum(ok$n_cog) / sum(ok$n_cds)))

cat("\n===== contig names: do Bakta and geNomad agree? =====\n")
h <- ok[!is.na(pv_contig_hit)]
if (nrow(h)) {
  cat(sprintf("genomes with prophage calls: %d\n", nrow(h)))
  cat(sprintf("  all geNomad contigs found in Bakta: %d\n",
              h[pv_contig_hit >= 0.999, .N]))
  cat(sprintf("  partial: %d    none: %d\n",
              h[pv_contig_hit < 0.999 & pv_contig_hit > 0, .N],
              h[pv_contig_hit == 0, .N]))
  cat(sprintf("  json name map needed: %d genomes\n", ok[used_map == TRUE, .N]))
  if (h[pv_contig_hit < 0.999, .N] > 0)
    cat("  NOTE: any genome below 1.0 loses prophage spans silently.\n")
}

cat("\n===== elements per genome =====\n")
cat(sprintf("prophage: mean %.2f, carriage %.0f%%\n",
            mean(ok$n_prophage), 100 * mean(ok$n_prophage > 0)))
cat(sprintf("ICE systems: mean %.2f, carriage %.0f%%\n",
            mean(ok$n_ice_sys), 100 * mean(ok$n_ice_sys > 0)))
cat("  must match FINAL_NUMBERS section 2: prophage mean 1.71, ICE\n")
cat("  carriage 26%. A mismatch means these spans were built differently\n")
cat("  from the counts the manuscript uses, and step 2 must not proceed.\n")
cat(sprintf("ICE spans used for membership: %d in %d genomes (carriage %.0f%%)\n",
            sum(ok$n_ice_span), ok[n_ice_span > 0, .N],
            100 * mean(ok$n_ice_span > 0)))
cat("  fewer genomes than carry a system, because a span over 100 kb is\n")
cat("  dropped whole. bakta_ice_intervals.csv holds 850 such spans.\n")

cat(sprintf("\nICE systems on more than one contig: %d genomes affected\n",
            ok[ice_split > 0, .N]))
cat(sprintf("ICE spans dropped for exceeding %.0f kb: %d\n",
            ICE_MAX_SPAN / 1e3, sum(ok$ice_long)))
cat(sprintf("CONJScan hits with no matching Bakta locus tag: %d\n",
            sum(ok$ice_unmatched)))

# The ICE spans must reproduce, genome by genome, the system counts in the
# table the manuscript's ICE numbers come from. v2 returned zero for every
# genome without raising anything, so this is checked rather than assumed.
cat("\n===== ICE spans against conjscan_bakta_systems.tsv =====\n")
fcs <- file.path(WORK, "conjscan_bakta_systems.tsv")
if (!file.exists(fcs)) {
  cat("  conjscan_bakta_systems.tsv not found, cannot cross-check\n")
} else {
  cs <- fread(fcs, sep = "\t", showProgress = FALSE)
  gcol <- names(cs)[1]
  wcol <- if ("wholeness" %in% names(cs)) "wholeness" else names(cs)[5]
  cs[, w := suppressWarnings(as.numeric(get(wcol)))]
  cat(sprintf("  systems in the table: %d, at wholeness >= %.2f: %d\n",
              nrow(cs), ICE_WHOLENESS, cs[w >= ICE_WHOLENESS, .N]))
  ref <- cs[w >= ICE_WHOLENESS, .(n_ref = uniqueN(sys_id)), by = c(gcol)]
  setnames(ref, gcol, "genome_id")
  cmp <- merge(ok[, .(genome_id, n_ice_sys)], ref, by = "genome_id",
               all.x = TRUE)
  cmp[is.na(n_ref), n_ref := 0L]
  cat(sprintf("  genomes agreeing exactly: %d of %d\n",
              cmp[n_ice_sys == n_ref, .N], nrow(cmp)))
  cat(sprintf("  fewer than the table: %d    more: %d\n",
              cmp[n_ice_sys < n_ref, .N], cmp[n_ice_sys > n_ref, .N]))
  if (cmp[n_ice_sys != n_ref, .N]) {
    cat("  first disagreements:\n")
    print(head(cmp[n_ice_sys != n_ref][order(-abs(n_ref - n_ice_sys))], 8))
    cat("  a shortfall means systems were lost when their genes were placed\n")
    cat("  on a contig; step 2 must not proceed on a large shortfall.\n")
  }
}

cat("\n===== CDS by membership =====\n")
m <- counts[, .(n_cds = sum(n_cds)), by = membership][order(-n_cds)]
m[, pct := round(100 * n_cds / sum(n_cds), 2)]
print(m)

cat("\n===== defence and anti-defence by membership =====\n")
print(counts[, .(def = sum(n_def), adf = sum(n_adf)),
             by = membership][order(-def)])

cat("\n===== genomes giving a paired inside-outside comparison =====\n")
w <- dcast(counts[, .(n = sum(n_cds)), by = .(genome_id, membership)],
           genome_id ~ membership, value.var = "n", fill = 0)
for (k in intersect(c("prophage", "ICE"), names(w)))
  cat(sprintf("both inside %s and outside: %d genomes\n",
              k, w[get(k) > 0 & outside > 0, .N]))

cat("\n===== most frequent products inside elements =====\n")
cat("descriptive only, to see whether the spans contain plausible content\n")
for (k in c("prophage", "ICE")) {
  cat(sprintf("\n-- %s, machinery excluded\n", k))
  p <- inside[membership == k & !is_conj_machinery,
              .N, by = product][order(-N)][1:12]
  print(p)
}

## ---------------------------------------------------------------- write ----
f1 <- file.path(OUT, "cargo_cds_inside.tsv.gz")
f2 <- file.path(OUT, "cargo_cds_counts.tsv")
f3 <- file.path(OUT, "cargo_step1_diag.tsv")
fwrite(inside, f1, sep = "\t")
fwrite(counts, f2, sep = "\t")
fwrite(diag,   f3, sep = "\t")
cat(sprintf("\nwritten:\n  %s  (%d rows)\n  %s  (%d rows)\n  %s\n",
            f1, nrow(inside), f2, nrow(counts), f3))

cat("\nDo not interpret the membership percentages yet. The element counts\n")
cat("above have to agree with FINAL_NUMBERS first.\n")
