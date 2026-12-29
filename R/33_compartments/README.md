# 33 · Do marked loci complete the developmental compartment transition?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/33_compartments/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Open the figure](figures/development.pdf) · [Review one gene](section_33k1_marked_genes.R) · [Original questions](../../investigations/contacts/development.md) · [Agreement, variants and missing evidence](../verification/contacts/33.md)

In controls, 1,414 bins with H3K27me3 peaks at both ages change from positive PC1 at P13 to negative PC1 in adults. In 430 of those bins the average adult mutant PC1 is positive. In 604 the average mutant value exceeds the control value by more than 0.2. Those two definitions overlap at only 373 bins. The first asks **which side of zero**, the second **how far from control**. PC1 is a bulk Hi-C measurement. A positive value does not tell us how many individual nuclei occupy a compartment.

The early H3K27me3 measurement is P12, early Hi-C is P13 and early RNA is P11–P12. Positive PC1 denotes the active A compartment in this analysis, supported by the consistently positive correlations with control acetylation. At chr7 the three P13 mutant tracks have small negative correlations with gene-start density. [Every chromosome and library](tables/pc1_orientation.tsv)

## From a bin to one gene

1. [33a](section_33a_joint_pc1.R) joins the two PC1 grids, measures actual peak overlap and keeps separate flags for both definitions. [33b](section_33b_switches.R) recovers the 816 distinct 100 kb parent loci and their link to the earlier figure. The [trajectory table](tables/original_trajectories.tsv) separates unmasked and masked sets. Exactly 1,376 marked switches survive the masks.
2. [33f](section_33f_held_subsets.R) asks whether the subgroups persist when a different library supplies each measurement. Selecting with two libraries per group and evaluating the third gives 81 possible assignments. The [adult minus early change in genotype effect](tables/held_summary.tsv) is −0.010 for all marked switches, +0.207 for those selected for a shift above 0.2 and −0.171 for the rest. Their chromosome intervals describe variability across genomic regions. The same twelve libraries recur in these assignments.
3. [33j1](section_33j1_locus_rna.R) starts from the labels attached to those 816 parents. Only 472 rows have RNA, and those rows describe 325 different genes. [33j2](section_33j2_coding_starts.R) begins again from the complete coding set using the first transcribed base. Inspect the [exclusion reason · EC2 preview](../index.html#file/33_compartments/tables/switch_genes_selection.tsv.gz), [distances to the earlier parent](tables/switch_genes_annotation.tsv), [summaries](tables/switch_genes_summary.tsv) and [35 control splits](tables/switch_genes_splits.tsv).
4. [33k1](section_33k1_marked_genes.R) connects measured adult and early RNA, per-library PC1, trans contacts and chemical changes at each eligible start. Among 12,100 coding genes with suitable measurements, 164 start inside a marked transition. Of those, 93 show a significant control RNA decline. In 26 of the 93, mutant PC1 is positive in adulthood. Seven of these 26 show increased adult mutant RNA, versus one of the other 67. [33k2](section_33k2_rna_intervals.R) gives a 25.4 percentage point difference with a [chromosome interval of 5.7 to 47.8 points](tables/switch_atlas_intervals.tsv). Both RNA tests use the same adult controls. The age comparison also changes cohort and batch.

From `research/R`, follow Pmepa1 through [the measured table](tables/switch_atlas.tsv) and [the RNA values](tables/switch_RNA_sample_log2.tsv). Change `symbol` to Ntn1 for a borderline PC1 assignment with weaker support in the alternate RNA analysis.

```r
library(data.table)
symbol <- "Pmepa1"
folder <- "33_compartments/tables"
atlas <- fread(file.path(folder, "switch_atlas.tsv"))
row <- atlas[gene == symbol]
row[, .(gene, chrom, strand, tss, tss_bin, b100, P13_ctrl, adult_ctrl, adult_mut)]
row[, .(control_age, control_age_padj, adult, adult_padj, interaction, te_lfc, te_q)]
samples <- fread(file.path(folder, "switch_RNA_sample_log2.tsv"))
samples[gene == symbol]
bins <- readRDS(file.path(folder, "pc1_bins.rds"))
bins[chrom == row$chrom & start == row$tss_bin,
     .(P13_me3_bp, adult_me3_bp, me3_shared_bp, adult_ctrl_M1, adult_mut_M1)]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/15_33_compartments_README.log)

Pmepa1 declines by 1.66 log₂ units during control development and rises by 1.35 in adult mutants versus adult controls. For Ntn1 the adult control PC1 is near zero and the adjusted adult RNA P changes from 0.041 to 0.745 with the TEtranscripts fit. The seven displayed genes were chosen after looking at these results. [Eight observed reversals including Pced1b](tables/switch_reversal.tsv) · [Seven with positive mutant PC1](tables/switch_plot_adult_rna.tsv) · [33l figure calculation](section_33l_development_figure.R)

## Alternative explanations and earlier analyses

| Question | Calculation | What to inspect |
|---|---|---|
| Which direction did the histone signal change? | [33c1](section_33c1_fold_direction.R), [33c2](section_33c2_compartment_bins.R), [33c3](section_33c3_gain_loss_figure.R), [33c4](section_33c4_manuscript_halves.R) | The initial 4G labels were reversed. [Split figure before and after correction](figures/4G_split.pdf) · [Corrected figure](figures/4G_corrected.pdf) · [Historical reconstruction](figures/4G_historical.pdf) · [Per-sample check](tables/direction_P12_replicates.tsv) · [Boundary cases](tables/direction_edge_cases.tsv) |
| How does the earlier adult-only mark criterion change eligibility? | [33d](section_33d_earlier_controls.R) | The [earlier table](tables/prior_pc1_interaction.tsv) uses 1,859 switches. The scatter and group contrast use different adult control baselines. [Independent rotations](tables/prior_switch_rotations.tsv) |
| Is a differential shift specific to marked chromatin? | [33e1](section_33e1_select_controls.R), [33e2](section_33e2_library_rotation.R) | Match within chromosome and selecting PC1 values. [All pairs · EC2 preview](../index.html#file/33_compartments/tables/crossfit_pairs.tsv.gz) · [All classes](tables/crossfit_trajectory.tsv) · [Genotype-blind alternative](tables/blind_trajectory.tsv) |
| Do the same loci change contacts with independent chromosomes? | [33g1](section_33g1_trans_reference.R), [33g2](section_33g2_partner_counts.R), [33g3](section_33g3_trans_profiles.R), [33h](section_33h_trans_holdout.R) | [A and B targets · EC2 preview](../index.html#file/33_compartments/tables/trans_reference.tsv.gz), [early-only target definitions · EC2 preview](../index.html#file/33_compartments/tables/early_partner_reference.tsv.gz) and [held-out trans contrasts](tables/trans_held_summary.tsv). The shift-selected group's adult minus early difference in log₂(A/B) is +0.296, positive in all 81 assignments. |
| Can early marks predict the mature response? | [33i1](section_33i1_early_chromatin.R), [33i2](section_33i2_pc1_prediction.R) | Within 1,376 selected bins, [ridge Q²](tables/pc_model_ridge.tsv) goes from 0.074 for early control features to 0.152 with early genotype changes and 0.249 including neighbors. [Tree estimates](tables/pc_model_tree.tsv) and [intervals](tables/pc_delta_switch_ridge.tsv). The early-only population avoids conditioning on adult sign. |
| Does the unit of counting matter for Figure 4F? | [33m](section_33m_costates.R) | [Peak-weighted and one-bin estimates](tables/costate_summary.tsv) · [Whole-peak sensitivity](tables/costate_sensitivity.tsv). A class depends on a peak midpoint falling inside another mark in the figure. |

Matching allows the same never-marked comparator for several cases. After matching, the excess PC1 interaction in marked bins is +0.064 with chromosome range +0.034 to +0.093. Under an exchangeable, sharp no-effect null, 24 of 400 genotype assignments have an absolute interaction at least as large. The [permutation table · EC2 preview](../index.html#file/33_compartments/tables/crossfit_permutations.tsv.gz) shows which assignments contribute. The pooled analysis uses every library to define membership and answers a different question. These are exploratory comparisons.

## Execution and dependencies

Use the plain commands in the script headers with the mariner R environment from `research/R`. The BigWig and Cooler readers use the study's Python decoder environment in [shared/formats.R](../shared/formats.R). The original PCG64 generator supplies the ordered resampling draws. The histogram tree estimator and the order of a few elementary arithmetic operations are retained for tie-sensitive calculations.

- On EC2 run [31a](../31_panels/section_31a_peak_sets.R) and [31b](../31_panels/section_31b_compartments.R), [32b](../32_promoters/section_32b_maps.R) and [32e](../32_promoters/section_32e_peak_windows.R) before 33a–c. The live 4H file and the [archived 4I parent table](../../investigations/contacts/source/panel_I_original.csv) are inputs to 33b. The parent labels and original mark annotations are supplied. All PC1 and trans measurements have separate reconstructions.
- The saved [joint bins · EC2 preview](../index.html#file/33_compartments/tables/pc1_bins.rds) support 33d–f and 33i without raw maps. Run 33g1–3 on EC2 to rebuild contacts from individual Coolers. With the [replicate scores · EC2 preview](../index.html#file/33_compartments/tables/trans/replicates.rds) available, 33h can start independently.
- For 33j–k use the [03 coding annotation · EC2 preview](../index.html#file/03_regions/tables/genes.tsv.gz), [10 genomic counts](../10_rna/README.md), [11a](../11_workbooks/section_11a_releases.R) and [11e](../11_workbooks/section_11e_visible_genes.R). Generate [34d](../34_regional/section_34d_tile_means.R) and [34e](../34_regional/section_34e_region_contrasts.R) after 33a and before 33k1. The optional 33m class reconstruction reads the laboratory BEDs on EC2.
- On a Mac, 33c3–4 and 33l need only the saved chapter tables and the stated R plotting packages. The worked example above uses data.table alone. The original [study methods](../../investigations/contacts/hic_methods.md) and [chronology](../../investigations/contacts/plan.md) distinguish planned tests and follow-up observations.
