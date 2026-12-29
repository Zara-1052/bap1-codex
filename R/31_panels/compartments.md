# 31a–b · From six Hi-C measurements to an inclusion or compartment call

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/31_panels/compartments.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Start with the three-page figure](figures/compartments_and_loops.pdf) · [Return to overlap questions](README.md) · [Numerical verification](../verification/contacts/31_models.md)

A positive PC1 means the bin lies on the A side in this analysis. A positive change means movement toward A. In the P13 display, **33,181 bins change significantly**, but **only 2,965 of them change sign**. A domain inclusion ratio measures a different feature. Which positions enter each analysis, and when multiple testing occurs, determine what appears in the figure.

## Find the measurement behind a call

[31a1](section_31a1_adult_tracks.R) starts with 104,386 positions in the first adult control. Its [six source tracks](tables/homer/track_files.tsv) cover 104,071 positions in common. Inspect [one entry for each absent library score](tables/homer/missing_tracks.tsv) before excluding 315 incomplete positions. [The measured matrix · EC2 preview](../index.html#file/31_panels/tables/homer/adult_tracks.rds) records both the original and alternative interval conventions.

[31a2](section_31a2_homer_models.R) fits a genotype term to the six scores in each interval, in four distinct families for PC1 and domain inclusion at P13 and in adults. The [design](tables/homer/design.tsv) has an intercept and mutant indicator. The [moderated fits](tables/homer/models.tsv) use every row of each family, including nonautosomes, before applying the display mask. PC1 has 101,685 P13 and 104,071 adult rows. The paper and earlier mariner sets are separate releases. Of 101,684 shared P13 PC1 positions, 100,971 differ in at least one score. Even among 713 unchanged rows, 25 adjusted decisions change with the rest of the model input. Use the paper release for the manuscript. [Version comparison](tables/homer/source_changes.tsv) · [Every match and loss · EC2 preview](../index.html#file/31_panels/tables/homer/source_rows.tsv.gz).

The following example inspects a call that depends on how the track was summarized. Run it from `research/R`.

```r
library(data.table)
folder <- "31_panels/tables/homer"
fixed <- readRDS(file.path(folder,"paper_adult_PC1.rds"))
bed <- readRDS(file.path(folder,"bed_adult_PC1.rds"))
one <- "chr8-108200000"
fixed[id==one,.(ctrl_M1,ctrl_M2,ctrl_M3,mut_M1,mut_M2,mut_M3,shift,q,call)]
bed[id==one,.(ctrl_M1,ctrl_M2,ctrl_M3,mut_M1,mut_M2,mut_M3,shift,q,call)]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/13_31_panels_compartments.log)

The original adjusted P is 0.050046 and becomes 0.049785 with a full BED-width denominator. The genotype difference becomes slightly smaller in magnitude, from −0.058 to −0.05767. The test changes because the within-group variation and the entire fit also change.

## Why 4,709 domains?

The adult inclusion test has 5,105 rows. Removing nonautosomes leaves 4,819. The [archived account](../../paper/sources/1C_README.txt) describes the 4,709 plotted domains. [31a3](section_31a3_domain_population.R) recovers the exact set by removing an additional **110 nonsignificant domains** that overlap a changed domain over at least half of each interval. This rule is inferred. Several cutoffs between 48.74% and 50.60% recover the same set. The original program specifying this eligibility decision is missing.

For example, chr14 85,977,000–86,840,998 overlaps a changed domain on 830,998 bases, 96.2% and 98.2% of their respective lengths. Inspect [every overlapping pair](tables/homer/domain_pairs.tsv) and [all autosomal assignments](tables/homer/domain_labels.tsv). The displayed set keeps 955 increases, 182 decreases and 3,572 remaining domains. The inclusion cutoff requires adjusted P below .05 and absolute change of at least .1. A domain in the remaining group may still have an effect.

[31a4](section_31a4_domain_sensitivity.R) adds all 110 comparison domains to the label tests. With individual-bin masking, 678 of 955 inclusion gains meet a PC1 increase under both choices. The comparison count changes from 1,165/3,754 to 1,240/3,864 and the log₂ odds ratio declines from +2.442 to +2.371. Across **276 family cells per choice**, no adjusted test decision changes. One invisible RNA-up versus remaining-domain comparison changes from −0.023 to +0.018 and stays nonsignificant. The three later peak-width analyses include those hidden targets in the adjustment family. [All labels](tables/homer/domain_labels_full.tsv) · [Differences](tables/homer/domain_label_changes.tsv) · [Visible and hidden summaries](tables/homer/domain_display_changes.tsv) · [Two target masks and chromosome intervals](tables/homer/domain_effects.tsv) · [Interval changes](tables/homer/domain_effect_changes.tsv).

## What does one base change?

HOMER's fixed-window tool reads a floating score at single precision, multiplies by the 25,000 bases in the bedGraph interval, then divides by the 25,001 bases in its inclusively interpreted query. It prints three decimal places. [One bin](tables/homer/example_widths.tsv) and [all six counts](tables/homer/track_precision.tsv) show why replacing the denominator with 25,000 changes 22,797 printed measurements despite a common underlying scale factor.

[31a5](section_31a5_pc1_width.R) refits the model and traces [all changed observations · EC2 preview](../index.html#file/31_panels/tables/homer/width_records.tsv.gz). Forty-four calls cross .05, of which 42 are autosomal. After individual-bin masking, [four new and one removed increase, 16 new and 20 removed decreases](tables/homer/width_targets.tsv) remain. The 95,394 common positions in [33a](../33_compartments/section_33a_joint_pc1.R) retain every observed sign-switch, positive mutant and change-above-0.2 decision. [Paired records · EC2 preview](../index.html#file/31_panels/tables/homer/width_switches.tsv.gz) · [Unfiltered changes](tables/homer/width_impact.tsv).

[31a6](section_31a6_width_effects.R) propagates the adult-only sensitivity through [300 permutation comparisons](tables/homer/width_tests.tsv) and [236 related effect estimates](tables/homer/width_effects.tsv). The largest difference is 0.04745 log₂ units. No adjusted test, interval or sign decision changes. [Test changes](tables/homer/width_test_changes.tsv) · [Effect changes](tables/homer/width_effect_changes.tsv). The P13 tracks behind the paper release were unavailable. This is a sensitivity to the adult annotation step, not a replacement for the supplied PC1 definition in other studies.

## From the model to the figure

1. [31b](section_31b_compartments.R) builds the [target sets · EC2 preview](../index.html#file/31_panels/tables/panel_regions.rds) from the refits. [31b2](section_31b2_compartment_tests.R) distinguishes the earlier equal-variance t tests adjusted only within assessed map bins from the later full-family moderated results. The [exclusion table](tables/homer/test_masks.tsv) and [paired call counts](tables/homer/pc1_methods.tsv) show what survives each restriction. The 250123 blacklist is applied after testing in the companion panels.
2. [31b3](section_31b3_trans_affinity.R) takes control PC1 as the reference in both contact maps and averages it over partner bins using balanced trans contacts divided by their chromosome-pair expectation. The Pearson correlation of the change in this mean with the cis PC1 change is [0.717 at P13 and 0.835 in adults](tables/homer/partner_correlations.tsv). Mutant trans support is unavailable for 56 and 129 bins respectively. The use of control PC1 and shared maps makes this a descriptive association.
3. [31b4](section_31b4_mark_profiles.R) integrates [twelve ChIP tracks](tables/homer/mark_profiles.tsv) over 25, 100 and 250 kb bins. A second transfer drops [191 blacklist bins · EC2 preview](../index.html#file/31_panels/tables/homer/adult_K27ac_ctrl.rds) from each 25 kb histone track used in [39t](../39_trans/marks.md). [31b4b](section_31b4b_ranked_contacts.R) separately decodes [the three original BigWig summary layers](tables/homer/summary_sources.tsv) for ranked anchors. [The complete scores · EC2 preview](../index.html#file/31_panels/tables/homer/summary_windows.tsv.gz) preserve gaps and terminal bins. RING1B was stored in the same blacklist folder, but all 98,520 bins have values, with missing summaries set to zero.
4. [31b5](section_31b5_partner_change.R) joins changes by chromosome and interval in [P13 · EC2 preview](../index.html#file/31_panels/tables/homer/P13_compartment_tests.tsv.gz) and [adult · EC2 preview](../index.html#file/31_panels/tables/homer/adult_compartment_tests.tsv.gz). The original `dir` field describes the direction of a shift, even assigning B→A to ties. Use `transition` to distinguish actual reversals from movement on the same side. [Counts](tables/homer/direction_counts.tsv) · [highest ranks](tables/homer/top_positions.tsv) · [after text transfer](tables/homer/top_after_transfer.tsv) · [chr10 illustration](tables/homer/flagged_region.tsv). The chr10 original label is that of the first bin, even though the adult average is negative.
5. [31l2](section_31l2_volcanoes.R) and [31l3](section_31l3_companion_figures.R) recover the original [bin coordinates and ordinates · EC2 preview](../index.html#file/31_panels/tables/homer/display_bins.tsv.gz), [domain points](tables/homer/display_domains.tsv), [earlier and later adult loop populations · EC2 preview](../index.html#file/31_panels/tables/homer/display_loops.tsv.gz) and [80-bin histogram](tables/homer/earlier_histogram.tsv). The [P13 coefficient](tables/homer/plotted_counts.tsv) is r = 0.98937, giving R² = 0.97884. The [earlier written value](../../paper/sources/S1F_README.txt) 0.99 matches r rounded, while the PDF correctly labels R² as 0.98. The adult values are r = 0.98520 and R² = 0.97063. Adult PCA variance is 89.4892%. The notebook rounds it twice, to 89.5% and then 90%. [Both labels](tables/homer/display_variance.tsv) are preserved.

## Execution prerequisites

Use mariner R from `research/R`. **The first path to the overlap panels** is 31a1, 31a2, 31a3 and 31b. The independent mark workbooks in 31a are needed for 31c onward. Run 31a4 after 31e, and 31a5–6 after 31h and 33a. On EC2, 31b4 reads the Cooler index and BigWigs directly. For Chapter 39 run it before 39t1 and run 31b4b before 39p1 and 39v1. For the PC1 figure branch run 39t1, 39t2, 31b2, 31b3 and 31b5. The 39t1 and 39t2 scripts have no dependency on the PC1 branch. The [map prerequisites](../39_trans/execution.md) and [figure-table branch](historical/manuscript.md) describe the shared steps.

31l needs 31b and 31b2 together with the laboratory Hox records. Follow with 31q2, 31l2 and 31l3. The final drawing can run on a Mac with the saved tables and data.table, ggplot2, ggrepel, patchwork and Cairo. 31l2 uses the [study decimal reader](../shared/decimal_input.R) for the tie-sensitive histogram, which needs pandas. The HDF5 and BigWig readers require the [documented EC2 setup](../documentation/execution.md).
