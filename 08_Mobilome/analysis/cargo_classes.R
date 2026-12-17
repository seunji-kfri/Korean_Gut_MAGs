# cargo_classes.R
#
# Shared definitions for the cargo annotation, sourced by step 1 and step 2 so
# the two cannot drift apart. Nothing here reads or writes files.
#
# The classes are an audited keyword scheme over Bakta product strings, not a
# controlled vocabulary. Two consequences to carry into the manuscript:
#
#   The antimicrobial resistance class is a keyword match. It says where to
#   look. A count of resistance determinants needs AMRFinderPlus and must not
#   be taken from here.
#
#   "other, annotated" is kept as its own class so the coverage of the scheme
#   is visible. If a result rests on a class, check what fell into "other"
#   first.
#
# Calls from the detection tools take precedence over any product string, so a
# system that DefenseFinder, AntiDefenseFinder or CONJScan called is never
# reclassified by what Bakta happened to name it.

# ICE definition, from bakta_recompute_all.R line 60, where ice_sys and
# external_ICE are built. This is the manuscript's definition of an ICE, not a
# tuning knob: changing it changes which elements Fig 4 and Fig 5 describe.
ICE_WHOLENESS <- 0.7

# An ICE span runs from the first to the last CONJScan gene of a system on one
# contig. Two conventions come with that, both taken from weekend_analyses.R,
# which built bakta_ice_intervals.csv for the Fig 3 localisation analysis.
#
#   A system whose genes fall on more than one contig yields one span per
#   contig, not one span on the contig carrying most of them. A gene on the
#   secondary contig is inside the element and has to be counted that way.
#
#   A span longer than 100 kb is DROPPED, not truncated. The comment in
#   weekend_analyses.R says "capped", but the code filters on length, so the
#   whole span goes. An ICE is 20 to 100 kb, and spans run far longer when a
#   system's genes are scattered, swallowing chromosome. Dropping loses real
#   element content; it is kept because Fig 3 and the localisation numbers in
#   the manuscript were built this way, and one definition of an ICE span
#   across the paper matters more than the better of two choices.
ICE_MAX_SPAN <- 100000

# 2026-10-16. An eighteenth class was added and one pattern was corrected.
#
# Anti-restriction proteins were landing in "restriction or methylation". The
# pattern for that class matched "restriction" inside "Antirestriction protein
# ArdA", so genes that block a restriction system were counted with the
# restriction systems they block. The direction was inverted, not merely
# approximate, and the class involved is one the manuscript rests on.
#
# 157 coding sequences inside conjugative elements were affected, against 173
# that AntiDefenseFinder had called, so roughly half of the anti-restriction
# genes inside those elements were in the wrong class. Inside prophages it was
# 26 against 26.
#
# Two changes. The restriction pattern now refuses a preceding "anti", and the
# anti-restriction families get a keyword class of their own. They are not
# merged into "anti-defence (tool call)": that class is what the tool called,
# the odds ratio the manuscript reports rests on it, and a keyword match is a
# weaker claim. Keeping them apart lets a reader see both without either being
# silently widened.
#
# The four reference odds ratios are unaffected. Moving genes between two
# keyword classes leaves the tool-call tables untouched, so 1.12, 5.24, 0.81 and
# 30.01 still hold and the checks that guard them still guard them.
CARGO_CLASS_LEVELS <- c(
  "anti-defence (tool call)",
  "anti-defence (keyword)",
  "defence (tool call)",
  "conjugation machinery (tool call)",
  "conjugation related",
  "phage structural",
  "transposase or integrase",
  "acquired resistance determinant (keyword)",
  "antimicrobial efflux or export (keyword)",
  "metal or metalloid resistance (keyword)",
  "carbohydrate active",
  "restriction or methylation",
  "toxin, antitoxin or bacteriocin",
  "regulation and signalling",
  "transport",
  "hypothetical",
  "domain assignment only",
  "other, annotated"
)

# product, adf_sys, def_sys and is_conj_machinery are vectors of equal length.
# adf_sys and def_sys are NA where no system was called. Order of assignment
# is the order of CARGO_CLASS_LEVELS and the first match wins.
cargo_class <- function(product, adf_sys, def_sys, is_conj_machinery) {
  n <- length(product)
  p <- ifelse(is.na(product), "", product)
  cl <- rep(NA_character_, n)
  put <- function(sel, lab) {
    sel <- sel & is.na(cl)
    sel[is.na(sel)] <- FALSE
    cl[sel] <<- lab
  }

  put(!is.na(adf_sys), "anti-defence (tool call)")
  put(!is.na(def_sys), "defence (tool call)")
  put(isTRUE_vec(is_conj_machinery), "conjugation machinery (tool call)")

  # Named anti-defense families that AntiDefenseFinder did not call. This runs
  # before every keyword class so that an anti-restriction protein cannot be
  # taken by the restriction pattern below.
  #
  # The families are named conservatively. Ard and KlcA are anti-restriction;
  # anti-CRISPR proteins follow the AcrIIA1, AcrIF1 form, so Roman numerals are
  # required after Acr. A bare "Acr" would match AcrA and AcrB, which are
  # multidrug efflux pump subunits and the opposite of what is wanted here.
  put(grepl(paste0(
        "[Aa]nti-?restriction",
        "|\\bArd[ABC]\\b",
        "|\\bKlcA\\b",
        "|[Aa]nti-?CRISPR",
        "|\\bAcr[IVX]+[A-Z]"),
        p),
      "anti-defence (keyword)")

  put(grepl("[Cc]onjug|relaxase|Mob[A-Z]|T4SS|Tra[BGMEL] ", p),
      "conjugation related")
  put(grepl("[Pp]hage|capsid|portal|baseplate|terminase|[Hh]olin|endolysin|HK97|tail",
            p), "phage structural")
  put(grepl("[Tt]ransposase|[Ii]ntegrase|[Rr]ecombinase|Tnp|IS[0-9]{2,}", p),
      "transposase or integrase")
  # Resistance is split in three, because a single keyword class mixed things
  # that behave nothing alike. Multidrug efflux pumps are near-universal
  # chromosomal genes, so including them made the class look depleted inside
  # elements and that depletion was about pumps, not about resistance.
  #
  # The determinant class matches named gene families only. Three product
  # strings are deliberately excluded because they are not resistance genes:
  # "Metallo-beta-lactamase domain-containing protein", a domain family full of
  # unrelated hydrolases; "beta-lactamase-inhibitor-like"; and "Negative
  # regulator of beta-lactamase expression". They fall through to the domain or
  # other classes, which is where they belong.
  #
  # Even so this remains a keyword match. It establishes that genuine
  # determinants are present and worth counting; AMRFinderPlus does the
  # counting.
  put(grepl(paste0(
        "Tet\\([A-Z]+\\)|[Tt]etracycline resistance|[Tt]etracycline efflux",
        # adenylyltransferase must never appear on its own. As a bare pattern
        # it matched glucose-1-phosphate, pantetheine-phosphate and nicotinate
        # nucleotide adenylyltransferase, ThiF and Fic, all core metabolism,
        # which filled the outside denominator with chromosomal housekeeping
        # genes and turned the class into a measure of where metabolism lives.
        "|[Aa]minoglycoside[- ](nucleotidyl|phospho|acetyl|adenylyl|[0-9])",
        "|[Cc]hloramphenicol acetyltransferase|[Cc]hloramphenicol resistance",
        "|class [A-D] beta-lactamase|CfxA|CblA|ACI-1|OXA-|TEM-|SHV-|CTX-M",
        "|extended-spectrum",
        "|Erm\\(|[Ee]rm [A-Z]|[Ll]incosamide nucleotidyltransferase",
        "|van[ABCDGHRSXZ] |[Vv]ancomycin resistance",
        "|[Qq]uinolone resistance|[Ss]ulfonamide resistance|[Tt]rimethoprim"),
        p),
      "acquired resistance determinant (keyword)")
  put(grepl("[Mm]ultidrug|efflux|NorM|MepA|MacB|export ATP-binding|export protein",
            p), "antimicrobial efflux or export (keyword)")
  put(grepl("[Tt]ellur|[Cc]opper resistance|[Aa]rsenic|[Aa]rsenate|[Mm]ercur|[Cc]admium|[Zz]inc resistance",
            p), "metal or metalloid resistance (keyword)")
  put(grepl("[Gg]lycosyl|[Gg]lycoside hydrolase|polysaccharide|[Aa]mylase|[Xx]ylanase|[Ss]ialidase|[Pp]ectate",
            p), "carbohydrate active")
  # "restriction" must not match inside "antirestriction" or "anti-restriction".
  # The anti-defence keyword class above already takes those products, and this
  # guard is kept as well so that a spelling the class above misses still cannot
  # be filed as a restriction system.
  put(grepl("(?<![Aa]nti)(?<![Aa]nti-)[Rr]estriction|[Mm]ethyltransferase|[Mm]ethylase",
            p, perl = TRUE),
      "restriction or methylation")
  put(grepl("[Tt]oxin|[Aa]ntitoxin|[Bb]acteriocin|[Ii]mmunity protein", p),
      "toxin, antitoxin or bacteriocin")
  put(grepl("transcriptional regulator|[Hh]elix-turn-helix|HTH|sigma factor|response regulator|histidine kinase|two-component|sporulation A",
            p), "regulation and signalling")
  put(grepl("ABC transporter|permease|transporter|efflux|MFS|[Cc]hannel", p),
      "transport")
  put(grepl("hypothetical|[Uu]ncharacteri", p), "hypothetical")
  put(grepl("^DUF[0-9]|DUF[0-9]+ domain|domain-containing protein", p),
      "domain assignment only")

  cl[is.na(cl)] <- "other, annotated"
  factor(cl, levels = CARGO_CLASS_LEVELS)
}

# is_conj_machinery arrives as logical from memory and as logical or character
# after a round trip through a file, so it is normalised here rather than at
# each call site.
isTRUE_vec <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  v <- tolower(as.character(x))
  !is.na(v) & v %in% c("true", "t", "1", "yes")
}

## ---------------------------------------------------- Mantel-Haenszel ----
# a of interest and inside, b other and inside, c of interest and outside,
# d other and outside, one entry per stratum. Strata are genomes, which
# controls species, strain, genome size and annotation batch together.
# Variance of the log odds ratio follows Robins, Breslow and Greenland.
mh_or <- function(a, b, c, d, label = NA_character_) {
  keep <- (a + b) > 0 & (c + d) > 0
  a <- a[keep]; b <- b[keep]; c <- c[keep]; d <- d[keep]
  out <- data.table::data.table(
    comparison = label, k_strata = length(a),
    inside_gene = sum(a), inside_cds = sum(a + b),
    outside_gene = sum(c), outside_cds = sum(c + d),
    OR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
  if (!length(a)) return(out)
  n <- a + b + c + d
  R <- sum(a * d / n); S <- sum(b * c / n)
  if (R == 0 || S == 0) return(out)
  or <- R / S
  P <- (a + d) / n; Q <- (b + c) / n
  v <- sum(P * a * d / n) / (2 * R^2) +
       sum((P * b * c + Q * a * d) / n) / (2 * R * S) +
       sum(Q * b * c / n) / (2 * S^2)
  se <- sqrt(v)
  out[, `:=`(OR = or, lo = exp(log(or) - 1.96 * se),
             hi = exp(log(or) + 1.96 * se),
             p = 2 * pnorm(-abs(log(or) / se)))]
  out
}
