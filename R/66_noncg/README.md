# 66 · Do non-CG measurements add information about GST binding?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/66_noncg/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Original questions](../../investigations/noncg/README.md) · [Run order and software](execution.md) · [Real-data checks](../verification/contacts/66.md)

**Start with the [peak and developmental comparison](figures/readout.pdf), [the matched sequence pairs](figures/motif.pdf) and [the center and flanks of closing ATAC sites](figures/spatial.pdf).** The adult assay measures recombinant MeCP2–GST signal by CUT&RUN. All three analyses ask where this reagent changes. They cannot show which modification or protein recruits it.

1. **How much does modified CAC add?** In 196,641 tested GST windows, the updated sequence, CG and chromatin model predicted 28.1% of held-out variation in GST Fold. Adding CAC change raised this to 52.1%. Refitting on 187,997 windows below the significance threshold gave 9.8% and 19.6%. [66l6](section_66l6_low_GST_changes.R) defines the common predictors, population filters and [sensitivity table](tables/GST401_sensitivity.tsv). The signal extends below threshold, with much stronger association among the larger effects.
2. **Is this a sequence preference within the same genomic neighborhood?** [66k4](section_66k4_match_sequence.R) chooses two 200 bp segments per eligible 10 kb region by sequence alone. They exchange CAC and CTC counts while holding their sum and CpG count constant. When the regional CA selector omits CAC, the adult GST difference between high- and low-change regions is +0.138 log₂ units [0.109, 0.168] for the ratio of CAC-rich to CTC-rich signal. [66k5](section_66k5_paired_signal.R) shows the individual libraries and [alternative selections](tables/motif_matched_contrasts.tsv). An independent count of unique fragment midpoints gives +0.122 [0.089, 0.155]. The pilot EM-seq and WGBS tracks share four mice.
3. **Can DNA alone explain the spatial result?** Among 3,782 adult ATAC losses, center 5hmCG rises 5.15 percentage points while flank 5hmCG falls 2.34 points. Modified CAC rises 1.40 and 4.13 points, respectively, with one unmeasured center. GST rises more outside the center. The average within-library change in log₂(center / flank), relative to nonsignificant ATAC sites, is −0.439 [−0.478, −0.399]. It is −0.155 [−0.195, −0.115] after balancing chemical measurements and −0.027 [−0.073, 0.020] when ATAC change itself enters the balance. [66o3](section_66o3_overlap_regressions.R) shows the [weighting and uncertainty](tables/calibration_matched.tsv). That last comparison changes both the populations and the question. Holding measured accessibility change fixed can remove part of the association being investigated.

The [earlier gene figure with the contributing gene counts](figures/gene_comparisons.pdf) addresses a different question. Its three GST group definitions and its separate Fisher cohort are reconstructed [below](#the-earlier-gene-level-gst-figure). The [earlier gene-DMR direction error](figures/56e_dmr_direction.pdf) affects a separate cross-tabulation.

## A measured gain and an overlapping gene can have different directions

The historical Section 56 compared **a ratio to zero** when labeling gene-body changes in 5mCG. A mutant-to-control ratio of 0.98 means a loss. The old rule counted it as a gain. [66q1](section_66q1_legacy_dmr_direction.R) compares both group means, the ratio and the signed difference at all significant genes selected by [06e](../06_reported_regions/historical/section_06e_gene_labels.R). It then intersects exactly the same tested GST peaks using each rule.

| GST fold at adjusted P below 0.05 | Historical higher 5mCG | Corrected higher 5mCG | Corrected lower 5mCG | No significant overlap |
|---|---:|---:|---:|---:|
| Gain, 7,686 peaks | 2,687 (35.0%) | 2,286 (29.7%) | 401 (5.2%) | 4,999 |
| Loss, 1,200 peaks | 755 (62.9%) | 208 (17.3%) | 547 (45.6%) | 445 |

The ordering reverses for **higher** gene-body 5mCG. The fraction touching *any* significant region remains the same. Both versions retain the original priority for a gain when both signs overlap. One significant peak in each GST direction touches both. [Every group](tables/legacy56/dmr_table.tsv) · [Changed intervals and overlaps of both signs · EC2 preview](../index.html#file/66_noncg/tables/legacy56/dmr_change.tsv.gz) · [Nominal Fisher comparisons](tables/legacy56/dmr_fisher.tsv). Neighboring intervals can share a gene body, so the nominal intervals ignore important dependence.

The earlier candidate screen used a different quantity, the change in CG signal **inside the GST interval**. All 2,726 candidates remain selected. Of these, 256 have a corrected gene-body label. [66q2](section_66q2_legacy_tracks.R) measures the original merged tracks on EC2. [66q3](section_66q3_legacy_response.R) shows their offsets, regression and [candidate table · EC2 preview](../index.html#file/66_noncg/tables/legacy56/candidates.tsv.gz). [66q4](section_66q4_gst_chromatin.R) checks chromatin states, and [66q5](section_66q5_legacy_figures.R) draws the [signal and residual figures](figures/56a_b_d_gst.pdf) and [class distributions](figures/56c_f_chromatin.pdf). All nine annotation fields used for pilot models and every derived model input are unchanged by the DMR correction. [66q6](section_66q6_merged_regressions.R) returns to the original independently integrated tracks for six linear comparisons.

## What was measured

1. [66a0](section_66a0_raw_CH.R) identifies all 32 upstream CHG/CHH extracts and calculates the remaining [gene and control summaries](tables/deep_source_summary.tsv). The original extract files are absent. [Raw operations](raw_CH.R) preserve strand orientation, depth, rounding and the distinction between a per-read and a per-site call. The deep comparison begins with retained laboratory gene counts. The pilot comparison begins with released BigWigs. [66a1](section_66a1_assay_controls.R) assigns sample identities and external controls. [66a2](section_66a2_gene_counts.R) starts with deep EM-seq gene aggregates. It subtracts CA counts and depth from CH before dividing to form CY, the sum of CC and CT contexts. The joint comparison requires at least 100 sites and 2,500 observations in each context and library. It retains 19,600 non-Cre autosomal genes.
2. [66b1](section_66b1_laboratory_models.R) reconstructs the old laboratory fits, separately by context and before the autosomal restriction. [66b2](section_66b2_technical_covariates.R) tests seven designs in each of two edgeR environments. [66c](section_66c_equal_library_rates.R) keeps percentages, adjusted differences, shifted or rescaled values and ranks distinct. In [66f4](section_66f4_library_tests.R), the mean all-CH change moves from +0.034 to −0.161 percentage points after lambda adjustment. These controls affect the interpretation of average change.
3. [66d1](section_66d1_pilot_headers.R), [66d2](section_66d2_pilot_sites.R) and [66d3](section_66d3_site_support.R) recover the four pilot mice under both chemistries. An observed zero contributes one site. Missing calls do not enter the denominator. The tracks report fractions, so read-depth weighting cannot be recovered from them.
4. [66e1](section_66e1_pilot_regions.R) assigns intervals and masks, retaining [the rejected P12 rows](tables/pilot_p12_exclusions.tsv). [66e2](section_66e2_measure_windows.R) aggregates the original interval, flanking rings and center and summit windows. [66e3](section_66e3_core_counts.R) assembles the [measured core · EC2 preview](../index.html#file/66_noncg/tables/pilot_core.h5). For an individual region, use its zero-based row number, with the chromosome as an additional key for tiles.

### How much usable sequence did each pilot contribute?

The [four-mouse QC comparison](figures/pilot_quality.pdf) uses [sample-level totals](tables/pilot_quality/comparison.tsv). Mouse 3201 has 2,303,072 unique WGBS pairs and 11,299,878 unique EM pairs. [66a1b](section_66a1b_pilot_WGBS.R) traces raw mate counts through trimming, alignment and deduplication. [66a1c](section_66a1c_pilot_EM.R) distinguishes EM read counts from Picard pair counts. The WGBS Q30 unit is a read, whereas the EM value is a percentage of bases. The WGBS depth comes from mapped bases. Estimated EM depth assumes 100 bp per retained primary read and 2.73 billion bases.

[66a1d](section_66a1d_pilot_comparison.R) shows the [eight measured rows](tables/pilot_quality/displayed.tsv) alongside [the earlier values](tables/pilot_quality/earlier.tsv). Two WGBS labels change. For control 3139 the direct Q30 rate is 95.0498%, or 95.0% at one decimal. Rounding twice could give the reported 95.1%. The full Qualimap median for mutant 3201 is 158 bp. The [displayed histogram](tables/pilot_quality/wgbs_insert_sizes.tsv) omitted 21,514 pairs and gives the reported 157 bp. Neither correction changes the cytosine counts or sample assignments. Compare [the per-mouse differences](tables/pilot_quality/mouse_differences.tsv).

The pilot note includes the sex chromosomes in the EM percentages, in contrast to the autosomal summary in 66a1. Their inclusion lowers the combined CH percentage by 0.0108–0.0112 points. The [full context table](tables/pilot_quality/context_differences.tsv) distinguishes observed fractions from conversion efficiency. CH can include true modification. The WGBS mapping reference lacked the intended bacterial control.

[66a1e](section_66a1e_control_precision.R) returns to the eight deep EM pools. The [two-decimal CH summaries](tables/control_rate_precision.tsv) permit three to eight different whole-read numerators for each pUC19 rate. All eight sample-sheet values correspond to the nearest integer calculated from their printed rates and coverage. This does not recover the actual reads. The [measured pUC19 CpG strands](tables/control_CpG_recount.tsv) validate the weighting operation in a different context. The [unavailable CH recount](tables/control_CH_recount.tsv) remains explicitly missing.

From `research/R` inspect a gene or replace the symbol with its versioned ID.

```r
library(data.table)
source("66_noncg/pilot_measurements.R")
gene <- fread("66_noncg/tables/pilot_genes.tsv.gz")[gene_name == "Xkr4"]
x <- read_pilot_core(gene$row)
n <- sum_context(x$n, "CA")
m <- sum_context(x$m, "CA")
protected_percent(n,m)
gene[, .(gene_id, analysis, CA_d_raw, emseq_CA_delta, wgbs_CA_delta)]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/42_66_noncg_README.log)

## Other evidence and limits

[66f1](section_66f1_pilot_genes.R), [66f2](section_66f2_comparison_groups.R) and [66f3](section_66f3_window_rates.R) compare genes, regions, overlap sets and windows, including the [one-base sensitivity](tables/pilot_left_edge.tsv). All four male pilot donors also contributed to deep EM-seq and evoC. The [donor update](tables/donor_update.tsv) shows why two appeared missing in the early sheet. [66f5](section_66f5_independent_selectors.R) ranks genes using female deep samples. At 3,245 clean genes at least 50 kb long, the pilot CAC contrast differs by +4.25 points between the extreme sets in EM-seq and +4.56 in WGBS. This supports a spatial pattern, with separate uncertainty about the genome-wide shift.

[66g1](section_66g1_reference_context.R) measures sequence, shared CGs and chromatin on the same regions and 10 kb tiles. [66g2](section_66g2_panel_features.R) combines them with the rebuilt Section 56 annotation. [66h1](section_66h1_matching_positions.R) and [66h2](section_66h2_pair_comparisons.R) compare common sites between mice. [66h3](section_66h3_gst_libraries.R) tests individual library ratios and preparation-specific labels. [The earlier width rule](historical/section_66h4_previous_width.R) included wider GST intervals in nominally fixed-width categories. [66i1](section_66i1_linear_predictions.R) and [66i2](section_66i2_nonlinear_predictions.R) test prediction on held-out chromosomes.

[66p1](section_66p1_word_scan.R) and [66p2](section_66p2_junction_support.R) compare exact word matches with the [50b](../50_assay_controls/section_50b_junction_reads.R) flank calls. Among 367,092,497 ATAC pairs, 38 junction pairs were found in mutant and none in control libraries. In early H3K27ac, the original candidate files contain 108 such pairs in mutants and none in controls. **The eight early FASTQ pairs are unavailable.** All 608 retained candidate pairs were rechecked. Their discovery sensitivity and the initial total of 206,472,624 screened pairs cannot be independently verified. [66p3](section_66p3_marker_check.R) finds no unique location from the candidate reads. [66p4](section_66p4_coverage_scenarios.R) estimates hypothetical depth-related bias. The actual CH status of that extra DNA remains unknown.

## From a position to the paired comparisons

[66j1](section_66j1_position_signal.R) starts at shared positions, without selecting peaks. Positive and negative changes receive weights equal to their absolute sizes. [66j2](section_66j2_focal_contrasts.R) compares GST in the first 100 bp with four positions 500–1,000 bp away. In the primary adult profile the CAC-versus-CTC difference is +0.00616 [0.00341, 0.00892] in EM-seq and +0.00277 [−0.00514, 0.01068] in WGBS. These [intervals](tables/position_local_difference.tsv) omit chromosomes, holding the measured mice fixed.

[66k1](section_66k1_extreme_tiles.R) compares the upper and lower deciles of pilot CA change. Two selectors omit CAC from the change estimate and retain a total-CA coverage threshold. [66k2](section_66k2_motif_moments.R) assigns counts by the cytosine and centers each library within each tile. [66k3](section_66k3_tile_regressions.R) estimates the slope for one CAC in place of one CTC. The primary adult high-minus-low slope change is +0.00609 [0.00531, 0.00688] in units of tile-mean signal per substitution. [Full slope results · EC2 preview](../index.html#file/66_noncg/tables/intratile_contrasts.tsv.gz).

The paired-sequence analysis instead counts whole words inside each segment. [66k4a](section_66k4a_repeat_masks.R) defines the alternative masks. [66k4](section_66k4_match_sequence.R) minimizes GC disparity first, then distance, then favors the larger motif difference. To inspect an actual winning pair, run this from `research/R`.

```r
library(data.table)
pairs <- readRDS("66_noncg/motifs/chr19_pairs.rds")
p <- pairs[subset == "main" & emseq_CAother == 1][1]
signal <- readRDS("66_noncg/motifs/chr19_observations.rds")
p[, .(tile_start, n_candidate_pairs, CAC_start, CTC_start, CAC_CAC, CTC_CAC)]
signal[c(p$CAC_id, p$CTC_id) + 1L,
       .(start, adult_gst_ctrl_250724_1, adult_gst_mut_250724_1, n_sites)]
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/42_66_noncg_README.log)

[66k5](section_66k5_paired_signal.R) first averages raw signal over intervals for each library, then takes the ratio. A separate [locus summary](tables/motif_matched_loci.tsv) uses a pseudocount within each pair. [66k6](section_66k6_GST_age.R) compares the independently estimated adult and younger effects [directly](tables/GST_age_contrasts.tsv).

## A second EM-seq measurement

[66l1](section_66l1_combined_sites.R) returns to transferred group-average EM tracks, keeping only positions observed in both conditions. [66l2](section_66l2_combined_intervals.R) recovers [the common denominators](tables/combined_qc.tsv) and checks the same 19,600 genes against [equal-library estimates](tables/combined_identity.tsv). The CA change correlation is 0.972 and the mean change differs, −0.126 versus −0.094 points. Pooling sites and weighting libraries equally answer different questions.

[66l3](section_66l3_combined_effects.R) shows [site and interval weighting](tables/combined_contrasts.tsv) and the [earlier peak-width error](historical/combined_width_effects.tsv). [66l4](section_66l4_GST_prevalence.R) asks how often a change exceeds 0, 0.5, 2, 5 or 10 points in each [subgroup](tables/combined_prevalence.tsv). [66l5](section_66l5_combined_holdouts.R) measures the added prediction in the same 198,599 complete windows. [The earlier merged model](tables/combined_heldout.tsv) scores 0.172 versus 0.502 after adding CAC. The [unexecuted 401 bp formula](historical/combined_fixed_width.tsv) is quantified separately. The first original program stopped at a failed width assertion. [66l6](section_66l6_low_GST_changes.R) changes the predictors, cohort and outcome.

## Which parts of a closing ATAC peak change?

Start with [40a](../40_spatial/section_40a_nested_windows.R) and its [paired support](../40_spatial/tables/paired_support.tsv). [66m1](section_66m1_element_populations.R) retains the 401 bp core, an inner band 201–500 bp away, and the pooled 501–2,000 bp flanks. [66m2](section_66m2_element_sites.R) also examines CH out to 5 kb. [66m3](section_66m3_element_contrasts.R) compares available and shared sites. [66m4](section_66m4_element_GST.R) returns to individual libraries with and without reference subtraction. [66m5](section_66m5_density.R) compares simple proportional models. Their [density shifts](tables/spatial_density_scenarios.tsv) cannot by themselves determine a binding mechanism.

The [earlier release · EC2 preview](../index.html#file/66_noncg/spatial/intervals.rds) used floating subtraction in 40a. The [later single-precision handoff](../index.html#dir/66_noncg/spatial/packed) and [exact integer signs](../index.html#dir/66_noncg/spatial/exact) are preserved separately. [66m6](section_66m6_spatial_versions.R) tracks [every changed membership](tables/spatial_membership_changes.tsv) and its [effect](tables/spatial_impact.tsv). The exact repair removes 42 conditional memberships in 36 elements. One upper confidence limit crosses zero for the primary adult GST center at H3K27ac gains selected on decreases in both central CG marks. Neither ATAC loss membership nor the main center–flank estimates change.

[66n1](section_66n1_GST_fragments.R) independently decodes all 30 aligned GST libraries. [66n2](section_66n2_fragment_regions.R) allows a fragment to count in each overlapping interval. [66n3](section_66n3_count_fragments.R) distinguishes one midpoint from two cleavage ends. [66n4](section_66n4_fragment_effects.R) checks the [full length and read filters](tables/fragment_contrasts.tsv). All 144 sign-conditioned fragment estimates retain their signs and interval decisions under both alternative DNA versions.

[66o1](section_66o1_ATAC_inputs.R) combines repaired CG, shared-site CH and measured chromatin. [66o2](section_66o2_density_prediction.R) keeps all four observations from a locus in one fold. Using other ATAC sites for training, a monotone two-density model predicts −0.171 against an observed −0.615 log₂ change in the ratio of average center and flank signal. The larger DNA and zone model predicts −0.507. [66o3](section_66o3_overlap_regressions.R) addresses [common support](tables/calibration_balance.tsv). [66o4](section_66o4_calibration_limits.R) evaluates [relative errors](tables/calibration_relative.tsv) and a separate [mean-density scan](tables/calibration_hill_summary.tsv). Some steep responses approach the observed change while requiring a large multiplier to match the control center-to-flank ratio. The scan measures sensitivity to response shape. It cannot identify a cellular affinity.

## The earlier gene-level GST figure

Open [the reconstructed gene panels and comparisons](figures/gene_comparisons.pdf). These use laboratory gene definitions that differ from the main non-CG analysis.

- [66q7](section_66q7_merged_holdout.R) tests pilot CH at several distances from the original peaks. [66r1](section_66r1_reference_CH.R) and [66r2](section_66r2_CH_groups.R) remeasure reference cerebellar CH and CG tracks and reconstruct the earlier pooled test. [66r3](section_66r3_residual_models.R) refits ordinary and median regressions. [66r4](section_66r4_CH_quartiles.R) and [66r5](section_66r5_reference_figures.R) give the [quartiles and plots](figures/reference_CH.pdf). The association remains negative among gains alone (ρ = −0.068 versus −0.176 pooled). The older description of a sign reversal is unsupported. The reference values are integrated signal per base. Merged evoC CHG and CHH include small negative values, so these cannot be interpreted as site-level fractions.
- [66s1](section_66s1_laboratory_signal.R) shows how positive values outside chromosomes 1–19, X and Y influenced signal offsets. [66s2](section_66s2_laboratory_models.R) restores all six laboratory fits. Its historical differential CG baseline used only 5mCG, while the full model included 5hmCG. The reported 16.043% unique chromatin fraction becomes 16.026% with both CG marks or 16.025% with 5mCG alone throughout. [Both alternatives](tables/legacy62/partition.tsv) remain separate. [66s3](section_66s3_GST_lasso.R) uses random peak folds. [66s4](section_66s4_regressions_by_state.R) fits each chromatin class. [66s5](section_66s5_regression_figures.R) draws [the laboratory regression panels](figures/merged_regressions.pdf).
- [66t0](section_66t0_symbol_versions.R) and [66t1](section_66t1_gene_body_ub.R) identify the historical symbol mappings and the February gene-body signal. [66t2](section_66t2_gene_assignments.R) shows how the earlier table required a significant gene-level 5mCG change before reporting a GST peak. [66t3](section_66t3_gene_marks.R) assigns the four DiffBind summits. [66t4](section_66t4_gene_GST_profiles.R) restores the [simple and concentration-weighted definitions](tables/legacy86/version_changes.tsv). Grip2 changes sign. This explains 78 gains and 35 losses in the profile versus 79 and 34 in the violin. The original third group pooled genuinely nonsignificant genes with genes lacking a retained test. Including all available GST tests gives 159 gains and 66 losses among genes with finite H2AK119ub.
- [66t5](section_66t5_GST_any_peak.R) recovers the reported odds ratio of 3.15. Its 356 genes had **any** significant GST gain and **no significant** 5mCG change. All 356 were in the violin's third group. The odds ratio for the plotted 79 gains against all remaining finite genes would be 12.00. [Distinct populations](tables/legacy86/cohort_sensitivity.tsv). Absence of significance cannot establish absence of a methylation change.
- [66t6](section_66t6_GST_ratio.R) reassembles [the ratio comparison](tables/legacy86/ratio_partition.tsv). Its positive change ratio includes 8,991 genes with increased and 3,158 with decreased 5mCG. The ratio's unique share was 0.01735%, rounded to 0.0% in the earlier display. [66t7](section_66t7_GST_gene_figure.R) separates the definitions and scales.

## Redrawing and rerunning

[66u1](section_66u1_figure_values.R) saves the data underlying each panel. [66u2](section_66u2_GST_figures.R) draws all three from [readout · EC2 preview](../index.html#file/66_noncg/tables/plot_readout.rds), [motif · EC2 preview](../index.html#file/66_noncg/tables/plot_motif.rds) and [spatial · EC2 preview](../index.html#file/66_noncg/tables/plot_spatial.rds) alone. See the [execution guide](execution.md) for the EC2-only measurements and the separate [verification record](../verification/contacts/66.md) for differences and missing inputs.
