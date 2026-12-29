# 37 · Do developing regulatory sites and large enhancer neighborhoods tell the same story?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/37_nuclear/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the contact figure](figures/lab100.pdf), [the core DNA trajectories](figures/core_trajectories.pdf) and [the comparison of normal histories](figures/history.pdf). They use three different measurements. One tests which regions contact each other across chromosomes. Another measures DNA at individual regulatory centers. A third compares developmental rankings obtained from different normal preparations. Each uses lab samples already studied elsewhere.

The twelve 25 kb laboratory Coolers were temporary. To repeat a calculation that reads their pixels, regenerate them on EC2 with [37c](section_37c_coarsen.R) from the twelve 5 kb maps. Recreate the [independent-map comparison](section_37c2_independent_maps.R) and [support](section_37d2_masks.R) if changing the maps or their normalization. The stored [masks and weights · EC2 preview](../index.html#file/37_nuclear/tables/lab25_grid.rds), [contact matrices by library](../index.html#dir/37_nuclear/tables/network/lab25) and [estimates · EC2 preview](../index.html#file/37_nuclear/tables/lab25_effects.tsv.gz) remain available for downstream analysis.

## Follow one locus

Run this block from `research/R` with the saved tables and data.table. The full contact files are needed only to follow the final line.

```r
library(data.table)
out <- "37_nuclear/tables"
locations <- fread(file.path(out, "enh_loci.tsv.gz"))
one <- locations[locus == "enh001"]
one[, .(chrom, start, end, source_row, row5j, d8, d8_ctrl5j, alternative_gap, group)]
scores <- fread(file.path(out, "public_by_locus.tsv.gz"))
scores[locus == "enh001", .(sample, support, balanced_oe_enh)]
lab <- readRDS(file.path(out, "network/lab100/adult_ctrl_M1.rds"))
lab[chrom == one$chrom & start < one$end & end > one$start,
    .(chrom, start, end, enh, raw_observed_enh, raw_conditional_enh)]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/19_37_nuclear_README.log)

In the source workbook this enhancer is row 4 of Fig. 4e. Its control score at day 8 matches row 35 of the weak group in Fig. 5j. [37b](section_37b_reference_regions.R) shows why that score identifies exactly one row. The 195 windows in this figure differ from the variable-width H3K27ac sites and from the lab's 171 stitched enhancer domains. Of the 195 windows, 78 touch a lab domain. See [all six sets](tables/panel_overlap.tsv). The labels are independent of the Bap1 responses. The lab-domain set itself was defined using this lab's control chromatin.

## Which contact comparison answers the question?

A source bin can lose contacts with enhancer partners because it has fewer contacts with their chromosomes overall. [37e](section_37e_partner_counts.R) counts contacts in both orientations. [37f](section_37f_preferences.R) separately computes the uniform expectation and the expectation conditional on each bin's contact totals with the partner chromosome. A fully covered bin has weight 1. A partially covered bin contributes its covered fraction, using the union of all intervals in the panel.

In adult control M1 at 100 kb the raw weighted count is about 46,010. The uniform expectation is 7,192 and the conditional expectation about 19,732. Preference uses the latter, giving 2.33-fold. Find the exact numerator and denominator in [the enrichment table · EC2 preview](../index.html#file/37_nuclear/tables/lab100_enrichment.tsv.gz) for `source = target = enh`, `scale = raw` and `omit = none`. The balanced estimates use the same support but genome-wide balancing factors.

At 100 kb the balanced preference decreases by **6.42% at P13 and 6.62% in adults**. It rises about 54% with age in either genotype. The [interaction · EC2 preview](../index.html#file/37_nuclear/tables/lab100_effects.tsv.gz) is −0.22% with a 95% model interval of −6.05% to +5.98%. Three independent libraries per genotype and stage give only twenty label allocations at each age. The Hi-C cohorts differ with age and processing. A small estimated interaction cannot establish exact equality of developmental changes.

At [25 kb](figures/lab25.pdf) 941 of the 975 enhancer-overlapping bins pass every mask. The [balanced preference effects · EC2 preview](../index.html#file/37_nuclear/tables/lab25_effects.tsv.gz) are −7.58% at P13 and −7.61% in adults. The interaction is −0.04% [−7.19%, +7.67%]. The [raw estimates · EC2 preview](../index.html#file/37_nuclear/tables/lab25_contrasts.tsv.gz) have the same direction but intervals include zero. The two resolutions use the same libraries.

The comparison with the four Etv1 maps checks correspondence in the source study. The day-14 log2 response rank correlation is 0.841. The strong Etv1 group contains 41 of 41 decreases in these same selected observations. The lab contrast of strong relative to NC windows is much smaller. [37i](section_37i_seven_maps.R) broadens the test to Brd4 and Top1/2b. The public maps are aggregates. The day-14 Brd4 numerator and control carry different sequencing-set labels. The Etv1 gain panel has no day-8 reference score. [19](../19_long_genes/README.md) evaluates each long gene separately, which changes how strongly long spans contribute.

## A regulatory site's history

[37k1](section_37k1_measurement_windows.R) defines the original intervals and the distinct 1,001 bp developmental windows. [37l1](section_37l1_locus_effects.R) compares the 1,055 eligible H3K27ac sites selected in the published Etv1 perturbation. The pooled public signal gives the same sign as the published coefficient at 1,054 sites. In our Bap1 samples, the adult 5mCG increases are 5.88 and 3.84 percentage points in the two groups. Their direct difference is +2.04 [1.82, 2.26]. These are whole-interval estimates using at least three common CpGs, reported in [the library effects · EC2 preview](../index.html#file/37_nuclear/tables/phenotype_effects.tsv.gz).

For the separate timing analysis, inspect an atlas row and its group before interpreting a Bap1 effect.

```r
sites <- readRDS("37_nuclear/tables/lineage_timing_support.rds")
labels <- readRDS("37_nuclear/tables/lineage_timing_groups.rds")
primary <- labels[score == "timing" & stratified_by == "ctrl8"]
table(primary$stratum, primary$group)
selected <- primary[group == 1][1]
sites$eligible[source_index == selected$source_index,
               .(chrom, center, d4, d8, d14, paired, distal_eligible)]
library_table <- fread("37_nuclear/tables/lineage_timing_libraries.tsv.gz")
library_table[score == "timing" & stratified_by == "ctrl8" & mark == "core_sum",
              .(track, stage, condition, avg_high, avg_low, contrast)]
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/19_37_nuclear_README.log)

The atlas population requires the [all-gene distance rule](../42_lineage/section_42b_state_markers.R) and at least one CpG measured in every pool at both the center and flanks. [37m1](section_37m1_timing_groups.R) selects 36,419 sites with day-8 signal ≥0.15, then forms deciles of this signal. Within each decile, ranks above 80% select 7,290 later-active sites in all, and ranks at or below 20% select 7,280 earlier-active sites. This score compares day 14 and day 4 after labeling at P6, corresponding to nominal ages P20 and P10.

[37m2](section_37m2_timing_effects.R) first subtracts earlier from later inside each pool. In adults the mutant effect on the central sum is 3.30 points higher at the later-active sites. In P12 it is 1.17 points lower. The difference of those effects is +4.47 [3.73, 5.22]. [37m3](section_37m3_absolute_levels.R) shows that the [underlying levels](tables/timing_absolute.tsv) take different paths. Earlier-active centers gain both modifications with age. Later-active centers lose 5mCG and gain 5hmCG. Each dot on [the plot](figures/core_trajectories.pdf) is one pool of three mice. Lines join means from different cohorts.

The adult acetylation contrast changes from +0.197 for a log ratio of mean signals to −0.054 for a difference of mean log signals. The first gives greater influence to strong sites. [37n](section_37n_activity.R) and [the timing panels](figures/timing.pdf) show this sensitivity. [37o](section_37o_midpoint.R) withholds five comparisons for poor overlap under endpoint matching, retaining the [diagnostics · plain TSV](../reading/tables/37_nuclear/tables/midpoint_support.tsv). Comparing activity halves instead of extreme tails leaves enough support. The combined DNA contrast then changes from −3.60 to +0.86 points after matching P10 and P20. P14 alone is difficult to isolate.

## Why compare a second history?

The [Frank study](../41_development/README.md) used a wider age range, whole cerebellum and binary peak calls. [37q2](section_37q2_normal_endpoints.R) counts shifted, strand-specific endpoints from the retained single-end alignments instead. The 75 bp inward shift is a working assumption. Shifts of 0 and 125 bp, repeated endpoints and an unfiltered analysis accompany it. [37r1](section_37r1_activation_scores.R) adds the [Laas IP and input profiles](../47_progression/section_47c_independent_acetylation.R).

Frank and Zhao normal changes have rank correlation 0.838 in the primary atlas population. Only 12 and 2 sites fall in opposing extreme groups. [37r2](section_37r2_compare_histories.R) therefore also ranks one history at similar values of the other. These are separate sets of sites. The direct conditional comparison in [37u3](section_37u3_direct_comparisons.R) is **Frank minus Zhao**. In adults the H3K27ac difference is −0.633 log2 units and the central classified DNA difference is +6.12 points. Matching observed external activity, sequence and reference cell profiles gives −0.490 and +3.20. In [four overlapping control splits](tables/history_direct_splits.tsv) the ranges are −0.301 to −0.206 and +1.96 to +2.43. The [withheld normal pairs](tables/history_repeated_balance.tsv) retain some difference in the nominally matched history. Tissue composition, preparation and measurement error remain plausible explanations.

## Rebuild or inspect one branch

Run each linked file with the plain `Rscript` command in its header. Begin at `research/R`. [Environment and data](../documentation/execution.md) · [Numerical checks and limitations](../verification/contacts/37.md) · [Original methods](../../investigations/nuclear/reproduction.md) · [Normal history methods](../../investigations/nuclear/history_methods.md)

| Question | Dependencies and order | Inspect |
| --- | --- | --- |
| Which sources and labels? | Cached public files on EC2 → [37a](section_37a_sources.R), [37a2](section_37a2_inventory.R) → [37b](section_37b_reference_regions.R) | [Run keys · plain TSV](../reading/tables/37_nuclear/tables/external_runs.tsv), [link assignments · plain TSV](../reading/tables/37_nuclear/tables/enh_loci.tsv), [source digests](tables/panel_inputs.tsv) |
| Which physical contacts? | [32b](../32_promoters/section_32b_maps.R) → [37c](section_37c_coarsen.R), [37c2](section_37c2_independent_maps.R). [37d1](section_37d1_public_maps.R) and [14a](../14_perturbations/section_14a_panels.R) → [37d2](section_37d2_masks.R) → [37e](section_37e_partner_counts.R) → [37f](section_37f_preferences.R), [37g](section_37g_genotype.R) | [Masks](tables/lab100_support.tsv), [sample data](../index.html#dir/37_nuclear/tables/network), [effect sizes · EC2 preview](../index.html#file/37_nuclear/tables/lab100_effects.tsv.gz) |
| Can public scores be recovered? | [37h](section_37h_validate_etv1.R), [37h2](section_37h2_tied_scores.R), [37i](section_37i_seven_maps.R), [37j](section_37j_contact_figures.R) | [Direction counts](tables/public_directions.tsv), [all map changes · EC2 preview](../index.html#file/37_nuclear/tables/public_seven.tsv.gz), [transcript use · plain TSV](../reading/tables/37_nuclear/tables/transcript_eligibility.tsv) |
| Which loci differ? | 01–03, [20a](../20_fragments/section_20a_libraries.R), 41 and 42 → [37k1](section_37k1_measurement_windows.R) → [37k2](section_37k2_lab_profiles.R), [37k3](section_37k3_public_profiles.R) → [37l1](section_37l1_locus_effects.R), [37l2](section_37l2_panel_effects.R) | [Lab values · EC2 preview](../index.html#file/37_nuclear/tables/site_values.tsv.gz), [external values · plain TSV](../reading/tables/37_nuclear/tables/zhao_signal.tsv), [group measurements · plain TSV](../reading/tables/37_nuclear/tables/phenotype_libraries.tsv) |
| What about the middle age? | [37m1](section_37m1_timing_groups.R) → [37m2](section_37m2_timing_effects.R), [37m3](section_37m3_absolute_levels.R), [37n](section_37n_activity.R), [37o](section_37o_midpoint.R) → [37p1](section_37p1_trajectories.R), [37p2](section_37p2_timing.R) | [Timing effects · EC2 preview](../index.html#file/37_nuclear/tables/lineage_timing.tsv.gz), [Frank alternatives · EC2 preview](../index.html#file/37_nuclear/tables/frank_timing.tsv.gz), [strength · EC2 preview](../index.html#file/37_nuclear/tables/strength_effects.tsv.gz), [matching · EC2 preview](../index.html#file/37_nuclear/tables/midpoint_effects.tsv.gz) |
| Which developmental window? | [41a](../41_development/section_41a_public_samples.R) → [37q1](section_37q1_normal_chip.R), [37q2](section_37q2_normal_endpoints.R), [37r1](section_37r1_activation_scores.R), [37r2](section_37r2_compare_histories.R) | [Read totals](tables/frank_valid_reads.tsv), [omitted comparisons](tables/normal_exclusions.tsv), [normal rankings · EC2 preview](../index.html#file/37_nuclear/tables/normal_lineage_scores.tsv.gz) |
| Which alternatives remain? | [37s1](section_37s1_cell_state.R), [37s2](section_37s2_conditional_history.R), [24a0](../24_scale/section_24a0_identity.R) → [37t1](section_37t1_control_splits.R), [37t2](section_37t2_withhold_controls.R), [37u1](section_37u1_chromosomes.R), [37u2](section_37u2_separate_replicates.R), [37u3](section_37u3_direct_comparisons.R) → [37v](section_37v_history_figure.R) | [Balance · plain TSV](../reading/tables/37_nuclear/tables/history_balances.tsv), [matched results · plain TSV](../reading/tables/37_nuclear/tables/history_matched.tsv), [direct contrasts · plain TSV](../reading/tables/37_nuclear/tables/history_direct.tsv), [figure estimates](tables/history_figure.tsv) |

The plotting scripts and opening examples can use saved files on a Mac with the documented R packages. The last plot uses the historical text decoder through reticulate. Rebuilding the measurements requires EC2 or an equivalent copy of the authorized input files. Use a fresh output location for the 25 kb coarsening. The chapter keeps each branch independent of the original results. The [aborted day-8 comparison](historical/section_37i1_missing_day.R) and [broad cell-label diagnostic](historical/section_37s3_broad_labels.R) are for understanding the corrections, outside the recommended sequence.

## Does early H2A.Z identity affect these results?

The [two uncertain early antibody assignments](../02_chromatin_signals/identity/assignments.tsv) do not enter the contact maps, network ratios or the later six-mark activity histories. They do enter secondary local H2A.Zac and H2A.Zub comparisons in 37l–o. [37w1](section_37w1_early_library_means.R) keeps the physical files and measured regions fixed. [37w2](section_37w2_early_effects.R) tests the original grouping, label exchange and exclusion separately, retaining all four early controls and either four or three mutants. This gives 70 or 35 fixed-size label allocations. [37x](section_37x_recalibrated_profiles.R) uses the [recalibrated 02f windows](../02_chromatin_signals/section_02f_rescaled_sites.R) and [wider averages](../34_regional/section_34j1_recalibrated_heights.R) for a second comparison in which normalization can change.

At the primary lineage timing comparison, the early mutant effect on H2A.Zac log₂(later / earlier) is +0.182 [−0.919, 1.284] as recorded. With exchange it is −0.177 [−0.424, 0.071] and with omission −0.171 [−0.431, 0.088]. After recalibration it is −0.176 and −0.171, respectively. The adult estimate is −0.218 [−0.306, −0.130] throughout. None of these three direct age intervals excludes zero.

[All fixed-scale effects · EC2 preview](../index.html#file/37_nuclear/identity/effects.tsv.gz) · [Individual changes · EC2 preview](../index.html#file/37_nuclear/identity/comparisons.tsv.gz) · [Recalibration by method](identity/rescaled/summary.tsv) · [Comparison checks](../verification/contacts/identity.md).

## Independent review of the same libraries

[37y1](section_37y1_selected_contrasts.R) takes only one orientation of each chromosome pair. Dividing the observed enhancer contacts by the sum of their 171 marginal expectations recovers [the adult effect of −6.62%](tables/review/trans.tsv), versus −6.42% at P13. The age interaction is −0.22% with an interval from −6.05% to +5.98%. Compare [one chromosome pair](tables/review/blocks.tsv) with [the aggregate for that sample](tables/review/trans_samples.tsv).

The same section returns to [213 matched regions](../36_architecture/section_36h2_matched_effects.R) and [98 weighted genes](../19_long_genes/section_19f_matched_responses.R). The [gain-minus-loss comparisons](tables/review/matched.tsv) measure age and genotype in normal developmental strata. The [long-gene comparison](tables/review/long.tsv) contrasts Brd4 and Etv1 panels within adult libraries. These are different populations and units. Reusing the data gives no further biological replication.

[37y2](section_37y2_direct_ridge.R) independently fits five [34r1 models](../34_regional/section_34r1_rna_design.R) in each of 19 training sets. It reads all training rows directly. Adding adult PC1 to the 5hmCG share model raises Q² by 0.0500 before RNA enters, then by 0.00894 with RNA included. [All increments](tables/review/ridge_gains.tsv) · [training coefficients](tables/review/ridge_terms.tsv) · [predictions · EC2 preview](../index.html#file/37_nuclear/tables/review/ridge_forecasts.rds).

Both sections run with saved chapter tables and data.table. For a new analysis repeat 37y1 after changing any 37e block, 36h2 mean or 19f gene definition. Repeat 37y2 after changes to the regional DNA, nuclear RNA or predictor lists. [Verification and original audit](../verification/contacts/37y.md).
