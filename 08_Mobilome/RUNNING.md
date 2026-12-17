# Running the analysis

The scripts in this folder were run in the order below. Each stage reads what
the stage above it wrote, so running them out of order leaves a figure or a
table carrying values from an earlier run. Most scripts guard their own inputs
and stop when a count disagrees with the value the manuscript reports, so an
ordering mistake usually fails loudly rather than quietly. The exceptions are
named in "Where this goes wrong" at the end.

Paths are set at the top of each script and point at the cluster this was run
on. `analysis/` is the part that transfers to other data; `pipeline/` is
as-run and will not execute elsewhere without editing.

## Before anything else

`analysis/cargo_classes.R` holds the element definitions: the conjugation
system wholeness threshold of 0.7, the 100 kb span cap, and the functional
classes. It writes nothing. Every cargo script sources it, and changing a
threshold there changes it everywhere.

## Stage 1. Catalogue and annotation (`pipeline/`)

This stage produces the per-genome table that nearly everything else reads. It
runs on the cluster and takes days.

```
62_checkm2_run.sh            genome quality
63_checkm2_validate.R        checks on that output
15b_catalog_rebuild.R        dereplication bookkeeping
97_rebuild_representatives_1383.R   species representatives
phase2_bakta_cluster.sh      Bakta annotation of every genome
                             (--keep-contig-headers; the coordinate joins
                             depend on it)
bakta_extract_counts.sh      per-genome CDS, transposase and integrase counts
bakta_rerun_systems.sh       DefenseFinder, AntiDefenseFinder and CONJScan
fix_defence_dups.R           removes duplicated DefenseFinder rows
phase2_genomad.sh            prophage calling
fix_prophage_contigs.sh      corrects contig names carrying a trailing pipe
phase2_amrfinder.sh          acquired resistance determinants
bakta_recompute_all.R        builds phase5_analysis_table_bakta.csv
```

`fix_prophage_contigs.sh` matters more than its size suggests. Before it, most
prophage intervals carried a trailing pipe in the contig name and were silently
dropped from every coordinate join. Any result computed before that fix is
wrong and was recomputed.

The catalogue table that the supplementary material reports,
`tableS_catalog_9999.csv`, is written by `tables/92_catalog_table_and_ena.R`
once the representatives exist. Much of stage 3 reads it.
`97_rebuild_representatives_1383.R` also names that file, but only to report
how many representatives changed, and it skips that section when the file is
absent, so it does not have to run after `92`.

## Stage 2. Elements, position and composition (`analysis/`)

```
cargo_step0_spans.R          conjugation spans      -> bakta_ice_intervals.csv
cargo_step1_membership.R     CDS to element         -> cargo_cds_counts.tsv
                             (builds its own membership from the tool tables;
                             it does not read what step0 wrote)
cargo_step2_composition.R    functional composition -> cargo_step2_*.tsv
cargo_step3_amr.R            resistance determinants
cargo_step4_adf_types.R      anti-defense types by element class
bakta_location_analysis.R    gene position          -> bakta_adf_location.csv,
                                                      bakta_defence_location.csv
check_span_models.R          span composition       -> check_span_models.csv
check_prophage_spans.R       prophage span lengths  -> check_prophage_spans.csv
bakta_is_family_analysis.R   insertion sequence families
weekend_analyses.R           anti-defense density inside and outside elements
```

`bakta_location_analysis.R` is where the position convention is fixed: a gene
belongs to the element containing its midpoint, and a gene inside both a
prophage and a conjugation system is kept as its own category rather than being
assigned to either. Changing that convention means rerunning this whole stage
and the two stages below it.

Two counting conventions coexist and are not interchangeable. Position calls
are exclusive, so a coding sequence inside both element types is counted once.
Composition and enrichment are inclusive, so such a sequence is counted for each
element. The two give different totals for the same quantity by design, and the
column names in the supplementary tables say which convention each follows.

## Stage 3. Models (`analysis/`)

```
phase3_defence_islands_bakta.R    defense islands, and the island counts that
                                  several scripts below read
phase4_adf_pairing_bakta.R        cognate pairing
122_fig4_inputs.R                 standardised coefficients, interaction test
123_mundlak.R                     the primary estimator
124_mundlak_sensitivity.R         sensitivity of those estimates
check_t4ss_sensitivity.R          the conjugation result on complete secretion
                                  machineries only
tautology_check.R                 the relation with element-internal genes
                                  removed
125_fig5_inputs.R                 per-species slopes and pooled estimates
meta_regression.R                 those slopes against the strain count
meta_islands.R                    species-level meta-analysis of the islands
fe_check.R                        random intercept against fixed effects
132_fig2_inputs.R                 landscape inputs and the variance shares
strategy_analysis_set.R           the analysis set under all three assembly
                                  strategies (independent of everything above)
```

`phase3_defence_islands_bakta.R` comes first in this stage because
`122`, `123`, `124`, `132`, `meta_islands.R` and `fe_check.R` all read the
island counts it writes.

`124` reads what `123` wrote. `125` reads what `tautology_check.R` wrote and
compares the two with a guard. `meta_regression.R` reads what `125` wrote, and
its intercept-only fits must reproduce the pooled estimates from `125` exactly.
`check_t4ss_sensitivity.R` reads `check_span_models.csv` from stage 2.

One rule governs a phylum exclusion and is easy to apply in the wrong place.
Pooled estimates keep the whole analysis set. Species-level fits whose outcome
is the conjugation measure exclude Actinomycetota before fitting, because no
complete secretion machinery is detected anywhere in that phylum. The exclusion
applies in `123` (only in the species-level cells with that outcome), `124`,
section 5 of `tautology_check.R`, `125`, and the one island relation in
`meta_islands.R`. It does not apply to the pooled mixed models.

## Stage 4. Figures and tables

Figures:

```
26_fig1a_workflow.R, 27_fig1bcd_species.R, 28_fig1_master_v2.R
133_fig2_landscape.R        reads what 132 wrote
120_fig3_localisation.R     reads what bakta_location_analysis.R wrote
135_fig4_cargo.R            reads the cargo_step2 to step4 output
121_fig5_relations.R        reads what 123 and 124 wrote, both of them
130_fig6_species.R          reads what 125 wrote
S01 to S06, S_islands       supplementary figures
140_source_data.R           one workbook sheet per plotted panel
```

`121_fig5_relations.R` reads `123` and `124` together. Running only one of them
and then plotting leaves the panels mixed.

Supplementary tables:

```
tableS_defence_types.R      defense system counts
tableS_r5.R                 the species-level models and their sensitivity
tableS_species_slopes.R     per-species slopes
tableS_species_index.R      one row per species, reads the slopes table
tableS_heterogeneity.R      between-species heterogeneity (held, not submitted)
```

## Stage 5. Registry and assembly

```
collect_final_numbers.R     recomputes every number the manuscript cites
140_source_data.R           Source Data workbook
150_collect_submission.R    gathers the tables and Source Data for submission
```

`collect_final_numbers.R` is the check on everything above it. It recomputes
each reported value from the files the analysis wrote and stops when one
disagrees with the figure it belongs to.

One pair of scripts cannot be ordered, and a first run has to break the loop by
hand. `132_fig2_inputs.R` reads `FINAL_NUMBERS.csv` to check its transposase
density against the registered value, and stops when the two differ.
`collect_final_numbers.R` reads `fig2_summary.csv`, which `132` writes. Neither
can go first on a machine where neither file exists yet. To start from nothing,
run `132` once with its registry check commented out, then
`collect_final_numbers.R`, then `132` again with the check restored. On any
later run both files already exist and the order in this document holds. The
loop is deliberate in the sense that each script guards the other; it is simply
not documented anywhere in the code, which is why it is written down here.

## Where this goes wrong

Four stale-value incidents on one day prompted this document. All four had the
same shape: a file sits between the computation and the output, and rerunning
the computation without rebuilding that file leaves the figure or the table
carrying the earlier values. Nothing failed, and the numbers were close enough
not to catch the eye.

- A script reported writing a file it did not write. The reported row count now
  comes from the object actually written, so the message cannot drift from the
  fact.
- A table was read from a file that no current script writes. Every such orphan
  now either has a producer in this folder or raises a warning when its values
  disagree with the current ones.
- An expected value in a guard predated a convention change, so the guard fired
  on the coefficient rather than on the cause. Guards now check the cause first,
  such as the number of element-external genes, and report that.
- A supplementary table was not rebuilt after the model it reports changed.
  Running `123_mundlak.R` does not change the supplementary table; `tableS_r5.R`
  has to run as well, because the file names differ and nothing links them by
  eye.

The last one is the easiest to repeat. The rule is that stage 5 runs after any
change anywhere above it, and the manifest written by the submission script
reports the modification time of every file it gathered, so a copy older than
its source is visible there.
