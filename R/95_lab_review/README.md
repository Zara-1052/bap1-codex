# 95 · How do the measurements lead to the two-page lab review?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/95_lab_review/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Open the five comparisons](figures/adult_effects.pdf). They all use the same four adult pairs of DNA pools. The first row shows why the [original review](../../Review.pdf) described opposite changes. The third row switches to the sampled CpGs seen on both strands in two assays. This population retains 63–66% of each assignment's original weight. The last two rows compare models on common support.

| Adult evoC, mutant minus control in percentage points | H3K4me3 and RING1B gains (KR) | H3K27ac loss (Ac) | KR minus Ac |
|---|---:|---:|---:|
| Primary windows | −8.76 | +4.46 | −13.22 |
| Positive H2AK119ub read changes matched | −7.46 | +7.36 | −14.82 |
| Sampled CpGs shared by both assays | −9.29 | +4.11 | −13.40 |
| Primary model with common coverage | −8.76 | +4.46 | −13.22 |
| Additional matching on mutant chromatin | −5.15 | −0.41 | −4.73 |

The two −13.22 values differ before rounding. Matching more features reduces the separation. The Ac estimate of −0.41 has a chromosome interval from −1.27 to +0.44 points. A response to the mutation may be part of the process under study. Conditioning on it cannot identify a direct causal contribution of any one mark.

## Rebuild the two pages

Run the plain commands in the headers from `research/R`. Sections 01–04 can run separately on a laptop with the saved tables. Use the linked upstream studies for regeneration, including the larger EC2 inputs. The [evidence](../verification/external/README.md#two-page-review) checks the actual PDF.

1. [95lr01](section_95lr01_window_and_strand.R) follows female pair 1 across two early screening assignments. Start with [55b](../55_regulatory/section_55b_disjoint_groups.R), the [65ge14 raw-read match](../65_gst_exposure/section_65ge14_read_matched_windows.R) and [79g common sites](../79_same_sites/section_79g_transferred_effects.R). Inspect [levels](tables/window_levels.tsv), [all pair contrasts](tables/window_pairs.tsv), [common support](tables/site_coverage.tsv) and [strand slopes](tables/strand_effects.tsv). The [79j figure](../79_same_sites/figures/same_sites.pdf) also shows the genomic intervals. Averaging over genomic locations can give consistent slopes despite weak [individual site agreement](../79_same_sites/section_79c_agreement.R).
2. [95lr02](section_95lr02_peak_populations.R) checks [adult losses](tables/loss_rates.tsv) at normal developmental peaks from [65y4](../65_histones/06_development/section_65y4_adult_effects.R). At full spans 31.46% of developmental losses recur versus 20.36% of other tested regions. At summits the rates are 8.18% and 8.38%. The [compartment recount](tables/compartment_rates.tsv) distinguishes the [31g 10 kb cap](../31_panels/section_31g_adult.R) from the [31h uncapped version](../31_panels/section_31h_full_peaks.R). Both give −0.53 log₂ odds despite different denominators. For the DNA results compare the [11 classification switches at nine regions](tables/changed_decisions.tsv) to [09a](../09_endpoint_effects/section_09a_retest.R). Two regions change two decisions each.
3. [95lr03](section_95lr03_gene_populations.R) recovers the [three GST comparisons](tables/gst_versions.tsv) from the [selected list](../65_gst_exposure/section_65ge02_selected_master.R), [joint symbols](../65_gst_exposure/section_65ge03_nearest_ties.R) and [local genes](../65_gst_exposure/section_65ge09_restore_gene_end.R). The reported 5.16 includes genes for which the GST table had no measurement. The nearest-peak odds ratio is 1.79. The local comparison with pool-level DNA calls gives 2.36 [1.93, 2.88]. GST measures recombinant probe binding.
4. [95lr04](section_95lr04_rna_claims.R) links the [Tet workbook estimates](tables/tet_workbook.tsv) to [11a](../11_workbooks/section_11a_releases.R). The [21 adult subsets](tables/equal_sizes.tsv) from [10f](../10_rna/section_10f_equal_samples.R) reuse the same mice. At five mice per genotype the adjusted model uses age and sex for the young group and matched strata for adults. Which age has more discoveries depends on the cutoff. In the [10d interaction model](../10_rna/section_10d_genotype.R), [119 of 398 genes](tables/interaction_hits.tsv) have a larger absolute effect early.
5. [95lr05](section_95lr05_contrast_figure.R) draws the new comparison from 01. Use [the 40 points](figures/positions.tsv), [ten means](figures/means.tsv) and [signed differences](figures/gaps.tsv) to inspect one row or redraw the figure independently.
