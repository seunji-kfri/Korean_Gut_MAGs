# Mobile elements and defense systems in 1,909 gut bacterial strains

Analysis code for the manuscript on where anti-defense genes sit, what mobile
elements carry, and which of those relations survive once differences between
species are taken out.

## Where to start

`RUNNING.md` gives the order these scripts were run in, what each stage
writes, and the places where running them out of order leaves a figure or a
table carrying values from an earlier run. Read it before running anything.

## Which catalogue this is

The catalogue used here was built from 204 subjects, with genome quality from
CheckM2 and annotation from Bakta. `pipeline/` holds the rebuild and the tool
runs; `01_QC` and `02_Assembly` upstream are shared with the other analysis in
this repository.

## What transfers and what does not

`analysis/` is the part that transfers. It starts from one table with a row
per genome and the columns the manuscript describes, and produces the
estimates. To run the method on your own genomes, start there and read
`analysis/cargo_classes.R` first: it holds the element definitions, and
changing a threshold there changes it everywhere.

`pipeline/` and `checks/` are as-run. Paths point at our
cluster and they will not execute elsewhere without editing. They are here
because the options they carry are more specific than Methods prose can be,
and because a reader checking what was done should not have to take our word
for it.

Raw reads, assemblies and intermediate tables are not in this repository.
They are in ENA under BioProject PRJEB93893 and in the paper's Source Data,
which keeps this folder small and keeps the two from disagreeing.
`FINAL_NUMBERS.csv` is here: every number the manuscript cites, so you can
check your own run against ours.

## Software

R 4.4.3 with `data.table` 1.17.8, `lme4` 1.1-38, `ggplot2` 4.0.2 and
`patchwork` 1.3.2. The mixed models use `lme4`; the meta-analysis and
meta-regression are DerSimonian-Laird, implemented directly rather than
through a package.

External tools: Bakta 1.12.1 (database 6.0), geNomad 1.12.0, CheckV 1.1.1,
CONJScan models 2.1.0 through MacSyFinder 2.1.6, defense-finder 3.0.0 with
models 3.1.0 on MacSyFinder 2.1.4, AMRFinderPlus 4.2.7, CheckM2 1.1.0,
GTDB-Tk 2.4.1 against r226, skani 0.3.2, dRep 3.4.0.

## Files

### `analysis/`

Estimates from a per-genome table. This is the part that runs on other data.

| file | what it does |
|---|---|
| `cargo_classes.R` | Element definitions. Conjugation system wholeness 0.7 and span cap 100 kb, and the functional classes. Every other script reads this one |
| `cargo_step0_spans.R` | Builds the conjugation system spans that every downstream step uses. The set includes systems with a complete secretion machinery, relaxase-only mobilizable systems and decayed ones, and the script reports the three counts |
| `cargo_step1_membership.R` | Assigns each CDS to a prophage span, a conjugative element span, or neither |
| `cargo_step2_composition.R` | Functional composition of element cargo. Mantel-Haenszel odds ratios stratified on genome |
| `cargo_step3_amr.R` | Acquired resistance determinants in element cargo, AMRFinderPlus strict tier |
| `cargo_step4_adf_types.R` | Anti-defense types inside elements: enrichment against the rest of the genome, and the head-to-head contrast between element classes |
| `bakta_location_analysis.R` | Position of each anti-defense and defense gene relative to element spans. Midpoint rule, with genes inside both element classes kept as their own category |
| `120_fig3_localisation.R` | Where anti-defense and defense genes sit relative to element spans, against the gene-weighted expectation |
| `122_fig4_inputs.R` | Standardised coefficients for the nine element-by-defense cells, and the interaction test |
| `123_mundlak.R` | Mundlak decomposition, the primary estimator. Splits each relation into within-species and between-species parts |
| `124_mundlak_sensitivity.R` | Sensitivity of the Mundlak estimates to N50 threshold, cargo counting, and phylum exclusion |
| `125_fig5_inputs.R` | Per-species slopes and the pooled estimates behind the species-level figure |
| `132_fig2_inputs.R` | Landscape inputs. IS families, integrase classes, and the between-species variance share of each measure |
| `phase3_defence_islands_bakta.R` | Defense islands, defined as three or more systems on one contig, and their association with elements |
| `phase4_adf_pairing_bakta.R` | Cognate pairing. Whether an anti-defense gene co-occurs with the system it counters |
| `meta_islands.R` | Species-level meta-analysis of the island-to-element relations |
| `meta_regression.R` | Meta-regression of the species-level slopes on the number of strains, asking whether the larger slopes in strain-poor species are a sampling artefact. Moment-based estimator implemented here, with a restricted maximum likelihood sensitivity |
| `tautology_check.R` | Removes anti-defense genes that sit inside a conjugative element and refits, so the relation is not cargo counting |
| `check_t4ss_sensitivity.R` | The conjugation estimate with systems restricted to a complete type IV secretion machinery |
| `fe_check.R` | Random intercept, fixed effects and Mundlak side by side. Why the primary estimator was changed |
| `check_span_models.R` | Classifies each conjugation span by CONJScan model family into self-transmissible, mobilizable and decayed. Supplies check_span_models.csv, which the T4SS sensitivity and the registry both read |
| `check_prophage_spans.R` | Length and coding density of the prophage spans, which carry no length rule unlike the conjugation spans. Supplies check_prophage_spans.csv, which the registry reads when it reports that asymmetry |
| `bakta_is_family_analysis.R` | Insertion sequence families from the Bakta product names, with the genes, carrying strains and copies per carrier of each. Supplies the two tables behind the landscape figure and the supplementary family figure |
| `weekend_analyses.R` | An early script retained for one of its outputs: the anti-defense gene density inside and outside elements, which the localisation figure and the registry quote. Its other two outputs are not used. The island-to-element distance was dropped as not measurable, and the pooled meta-analysis summary has been superseded by the Mundlak output, which every current script reads instead |
| `strategy_analysis_set.R` | Applies the analysis-set rule to all three assembly strategies, so the catalogue and the analysis set can be compared between them. Reproduces the published hybrid counts as its own check |
| `collect_final_numbers.R` | Recomputes every number the manuscript cites into one table and stops if a value disagrees with its figure |

### `figures/`

Every figure in the paper and the Source Data workbook.

| file | what it does |
|---|---|
| `26_fig1a_workflow.R` | Fig 1a, the workflow panel |
| `27_fig1bcd_species.R` | Fig 1b-d, catalogue quality and the analysis set |
| `28_fig1_master_v2.R` | Fig 1, assembly of the panels |
| `133_fig2_landscape.R` | Fig 2, mobilome and defensome landscape |
| `135_fig4_cargo.R` | Fig 4, what the elements carry |
| `121_fig5_relations.R` | Fig 5, the three within-species relations |
| `130_fig6_species.R` | Fig 6, which relations hold at species level |
| `S01_catalog_quality.R` | Supp Fig S1, catalogue quality |
| `S02_n50_thresholds.R` | Supp Fig S2, what the analysis set costs |
| `S03_is_families.R` | Supp Fig S3, IS families |
| `S_islands.R` | Supp Fig S4, defense islands and their size |
| `S04_element_spans.R` | Supp Fig S5, element span lengths and the 100 kb rule |
| `S05_cargo_composition.R` | Supp Fig S6, functional composition of element cargo |
| `S06_heterogeneity.R` | Between-species heterogeneity (held, not in the submitted supplement) |
| `140_source_data.R` | Source Data workbook, one sheet per plotted panel |

### `tables/`

The supplementary tables.

| file | what it does |
|---|---|
| `92_catalog_table_and_ena.R` | Supp Table S1, all 9,999 strain-level genomes with their ENA accessions |
| `19_assembly_table_v2.R` | Supp Table S2, hybrid against long-read-only and short-read-only assembly across 24 measures |
| `tableS_defence_types.R` | Supp Table S3, defense system counts by type and subtype |
| `tableS_r5.R` | Supp Table S6, species-level models and their sensitivity |
| `tableS_species_index.R` | Supp Table S7, sheet species_index: one row per species joining location and slope |
| `tableS_species_slopes.R` | Supp Table S7, sheet species_slopes: per-species slopes for the three relations with their intervals |
| `tableS_heterogeneity.R` | Between-species heterogeneity and meta-regression (held, not in the submitted supplement) |
| `150_collect_submission.R` | Gathers the supplementary tables and Source Data into the submission folder |

### `pipeline/`

Catalogue rebuild, annotation and tool runs for this paper, as executed here.

| file | what it does |
|---|---|
| `15b_catalog_rebuild.R` | Bins to catalogue. Quality filter and the two dereplication levels |
| `97_rebuild_representatives_1383.R` | Species representatives |
| `62_checkm2_run.sh` | CheckM2 over all bins |
| `63_checkm2_validate.R` | CheckM2 output checks |
| `30_uhgg_download_compare.sh` | UHGG download and first comparison |
| `31_hrgm2_download_compare.sh` | HRGM2 download and first comparison |
| `66_skani_rerun.sh` | skani against UHGG and HRGM2 for the rebuilt catalogue. Screening thresholds |
| `32_catalog_overlap.R` | The match call. ANI 95 with aligned fraction 30 in either direction |
| `phase2_genomad.sh` | geNomad prophage calling |
| `phase2_conjscan.sh` | CONJScan conjugation systems |
| `phase2_amrfinder.sh` | AMRFinderPlus |
| `phase2_bakta_cluster.sh` | Bakta annotation of all genomes. Run with --keep-contig-headers, which the coordinate joins depend on |
| `bakta_vs_prokka.R` | Bakta against Prokka on the same genomes. Why Prokka was not used |
| `70_checkm2_longshort.sh` | CheckM2 across assembly strategies, and the dRep parameters |
| `bakta_rerun_systems.sh` | DefenseFinder, AntiDefenseFinder and CONJScan on the Bakta proteins |
| `bakta_recompute_all.R` | Rebuilds the per-genome measures from the Bakta annotation |
| `bakta_extract_counts.sh` | Per-genome CDS, transposase and integrase counts from Bakta |
| `fix_prophage_contigs.sh` | Corrects contig names carrying a trailing pipe. Every coordinate join predates this |
| `fix_defence_dups.R` | Removes duplicated DefenseFinder rows. No published number changed |

### `checks/`

Robustness checks that did not become a figure.

| file | what it does |
|---|---|
| `check_het_collinear.R` | Collinearity among the heterogeneity moderators |
| `check_het_loo.R` | Leave-one-species-out for the pooled estimates |
| `check_het_room.R` | How much heterogeneity the moderators can explain |
| `check_tn_overlap.R` | Overlap between transposase calls and element spans. 0.4% of IS genes fall inside a conjugative element, which is why the internal measure is not contaminated by the external one |
| `masld_power_check.R` | Power of the group comparison that was not made |

## Citation

[TO FILL: citation once the paper has one]

