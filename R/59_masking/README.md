# 59 · Do different mm10 masks change the cross-assay result?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/59_masking/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the restricted DNA estimates](tables/alignment_effects.tsv). About 42.53% of autosomal bases were additional Ns in the historical laboratory reference. The [sequence check](../04_reference/README.md) found no other base discrepancies where both genomes specified a base. A masked position can still fall inside a mapped fragment. Three distinct comparisons test the consequences.

## Keep chromatin peaks fixed and change eligible DNA bases

[59a](section_59a_visible_sequence.R) joins the five lab panels in [40](../40_spatial/README.md), [Frank sites](../41_development/README.md), [lineage anchors](../42_lineage/README.md) and [RING1B and H2AK119ub overlap](../46_ring_dna/section_46a_peak_panels.R). [The 433,116 selected anchors](tables/source_counts.tsv) keep their own assay and original zero-based row index. A missing cell-type assignment does not enter an individual granule class.

[59b](section_59b_masked_DNA.R) uses the original lab [raw numerator and denominator rules](../shared/dyad_counts.R) on each of four grids. The [18,698,728 measured dyads](tables/dna_mask.tsv) partition into 11,996,824 with C and G both visible and 6,701,904 with at least one masked base. Of the visible group, 9,446,470 also have 75 flanking bases of uninterrupted sequence on both sides. [The partition check](tables/partition.tsv) reconstructs each total from the two disjoint subsets.

```r
source("59_masking/mask_inputs.R")
x <- masked_loci()
a <- masked_regions("chr1")
i <- a$id + 1L
j <- which(x$source[i] == "atac" & x$direction[i] == "loss" &
           x$core_masked[i] > 0 & x$core_unmasked[i] > 0)[1]
x[i[j], c("source","row","chrom","center","core_all","core_unmasked","core_masked")]
a$estimates$all[j, "core", 1:6]
a$estimates$unmasked[j, "core", 1:6]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/34_59_masking_README.log)

[59c](section_59c_restricted_estimates.R) keeps an anchor only when both center and flanks have a measurement. The [comparison table · EC2 preview](../index.html#file/59_masking/tables/cg_effects.tsv.gz) distinguishes the summit `selection` from the CpG `grid`. Hold `selection` fixed to compare DNA positions within the same anchors. The [coverage table](tables/coverage.tsv) also shows why dropping an entire peak for one N would select an unusual population.

| Adult mutant minus control, points | All CpGs | Both bases visible | Also visible ±75 bp |
| --- | ---: | ---: | ---: |
| 5hmCG, center minus flanks at ATAC loss | +7.49 | +7.35 | +7.22 |
| 5hmCG, center minus flanks at ATAC gain | −2.00 | −2.03 | −2.03 |
| Total modified CG at H2AK119ub gain centers | +3.09 | +3.08 | +3.07 |
| Total modified CG at RING1B gain centers | −4.52 | −4.50 | −4.46 |
| Total modified CG at H2AK119ub gains inside RING1B gains | −2.14 | −2.16 | −2.25 |

Values above round the unrounded estimates directly. The first two wide-grid values are +7.215012 and −2.034764. The [earlier prose](../../investigations/masking/README.md) printed +7.21 and −2.04. The numerical output itself agrees. At ATAC loss, 3,782 anchors support the all-site estimate and 3,642 the wide-grid one. Just 37 have a completely clear 4,001 bp span. Compare [which anchors dropped out](tables/dropouts.tsv) and [their IDs · EC2 preview](../index.html#file/59_masking/tables/selected_loci.rds).

## Keep library and treatment fixed and change mapping reference

[59d](section_59d_matched_libraries.R) reads [the study roster](tables/library_inputs.tsv), sequences, [trim receipts](tables/mate_identity.tsv) and [chunk counts · plain TSV](../reading/tables/59_masking/tables/chunk_totals.tsv). The original [plan](../../investigations/masking/plan.md) narrowed the acetylation comparison to two complete pairs. The unpaired third mutant mapping remains visible in the roster. Two further trim records have no full-reference product. Check the [status per specimen](tables/remap_status.tsv). The [same-mate check](section_59d2_same_mates.R) identifies 26 additional worker chunks and verifies that the stored acquisitions used them. The paired FASTQs are gone. The checks of the two alignment products begin at the supplied fragments.

[59e](section_59e_count_fragments.R) counts events independently in each of the 34 mapping products. The lower midpoint of an even-length fragment receives the count. Both mates must have MAPQ at least 30 for the standard high-quality measurement. The last event at a repeated left coordinate and span is used in the grid method. The first qualifying one gives identical positions for landmarks. See [how the sums are built](fragment_positions.R), [the denominators](tables/library_depth.tsv) and [direct interval checks](tables/midpoint_recounts.tsv).

[59f](section_59f_landmark_contrasts.R) uses a 1,001 bp center and 3,000 flank bases at independent landmarks. For example, the difference in log₂ central H3K27ac between late and early Frank sites falls by 0.446 in adult mutants on the lab reference and 0.470 on full mm10. This uses two male pairs. Read [the 96 original means](tables/acetylation_check.tsv) and [per-library ratios · plain TSV](../reading/tables/59_masking/tables/landmarks_ac_2_libraries.tsv). The [normal H3K4me3 comparison · plain TSV](../reading/tables/59_masking/tables/landmarks_normal_effects.tsv) uses P94 minus P12. Age and collection vary together. [59g](section_59g_ub_identity.R) checks [all 12 numbered H2AK119ub profiles](tables/read_identity.tsv) against their expected normalized tracks within genotype.

## Keep the original DNA windows and weights

[59h](section_59h_fixed_windows.R) uses the 131,550 [500 bp DNA windows](../45_acquisition/section_45a_windows.R) and four original screening assignments. KR means both H3K4me3 and RING1B are higher in the adult mutant. Ac means H3K27ac is lower. The groups exclude their overlap. The balanced selection carries forward [55b2](../55_regulatory/section_55b2_export_weights.R) with its original local H2AK119ub condition. The regions were partly selected using these assays. A shift between references tests sensitivity to mapping at fixed sites.

The [three summary formulas](paired_signals.R) give different roles to low-signal windows. For normal H3K4me3, `log_ratio` averages the log₂ change within each window and `aggregate` applies the log after averaging signals. The KR estimate on the lab reference changes from −0.347 to +0.006 across those choices, and Ac from −0.462 to +0.130. Inspect the [per-assignment support · plain TSV](../reading/tables/59_masking/tables/paired_normal_counts.tsv), [per-library values · plain TSV](../reading/tables/59_masking/tables/paired_normal_samples.tsv) and [all normal contrasts · plain TSV](../reading/tables/59_masking/tables/paired_normal_effects.tsv). The other studies have files with prefixes `paired_ac_2`, `paired_ub_3` and `paired_ub_6`. Only the first two allow a comparison between mappings.

## Select matched H2AK119ub increases using the reads

[The figure](figures/matched_reads.pdf) compares two sets of normally gaining DNA windows. The H2AK119ub shifts look similar by design. Their 5mCG responses have opposite signs. The smaller difference in 5hmCG has a genomic interval that includes zero. This analysis was [planned after seeing](../../investigations/masking/plan.md) the [peak and track results](../55_regulatory/README.md). It reuses the same animals.

[59i](section_59i_raw_exposure.R) computes each library's CPM in a central 1 kb from the 59e counts. Screen for log₂[(mean mutant CPM + 0.25)/(mean control CPM + 0.25)] > 0.5 with at least three pooled fragments per pair on average. [Six pairs](tables/raw_libraries.tsv) require 18 fragments. The three-pair comparison requires nine on **each** reference with matching run IDs. [59j](section_59j_matched_ub.R) uses the two disjoint arms in 55 and [compares seven choices](rematching.R). The raw-only screen uses no H2AK119ub peak or plotting track. The matched terms include the predicted normal DNA state at both ages, sequence and annotation, control H2AK119ub, its change and their quadratic terms.

| Adult mutant minus control | KR | Ac | KR minus Ac, 95% chromosome interval |
| --- | ---: | ---: | ---: |
| H2AK119ub, log₂ | +0.754 | +0.754 | 0.000 [−0.022, +0.022] |
| Total modified CG, points | −7.46 | +7.36 | −14.82 [−16.06, −13.58] |
| 5mCG, points | −5.21 | +8.78 | −13.98 [−15.16, −12.81] |
| 5hmCG, points | −2.22 | −1.42 | −0.80 [−1.62, +0.01] |

The total includes an untyped fraction. [Six-pair results · plain TSV](../reading/tables/59_masking/tables/rematch_ub_6_estimates.tsv) use eight assignments of control pools. The assignments reuse genomic regions and animals. Compare [the three-pair result · plain TSV](../reading/tables/59_masking/tables/rematch_ub_3_estimates.tsv), which requires both mappings and gives −14.96 points. Conditioning on the mutant signal means these are descriptive contrasts. Matching that signal in one collection does not guarantee balance in the other. When P50/P55 determines eligibility and weights, the P60/P68 difference in mean H2AK119ub increase is −0.022 log₂. Reversing roles gives −0.130 [−0.172, −0.088]. Age, sex and day of collection differ.

Follow one window from [eligibility · EC2 preview](../index.html#file/59_masking/tables/rematch_ub_6_eligibility.rds) into the [positive-weight table · EC2 preview](../index.html#file/59_masking/tables/rematch_ub_6_windows.rds). A site is the zero-based index in the [45ae measurement panel · EC2 preview](../index.html#file/45_acquisition/tables/full_panel.rds). In this assignment, 694 KR windows passed and 579 received weight. Of the latter, 356 lost over five points of total modified CG and 57 gained over five. These are unweighted observations.

```r
a <- readRDS("59_masking/tables/rematch_ub_6_eligibility.rds")$eligible
w <- readRDS("59_masking/tables/rematch_ub_6_windows.rds")
one <- function(d) subset(d, scenario=="read_only" & early==1 & adult==1 & test_sex=="F")
with(one(a), table(case, retained=weight>0))
first <- subset(one(w), arm=="KR")
first[1, c("site","chrom","start","lab_count","lab_logFC","weight","total_adult")]
sum(first$weight * first$total_adult)
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/34_59_masking_README.log)

[59k](section_59k_recount_ub.R) checks each [DNA pool](tables/recount_pools.tsv) and [raw selection](tables/recount_assays.tsv). [59l](section_59l_exposure_bins.R) forces common weight within bins of control signal and change. With 0.10 and 0.05 log₂ bins the minimum weight left is 49.4% for the six pairs and the contrast is −15.05 points. The control 5hmCG imbalance increases from −0.84 to −1.18 points. See [support · plain TSV](../reading/tables/59_masking/tables/checked_support.tsv), [effects · plain TSV](../reading/tables/59_masking/tables/checked_estimates.tsv) and [bin weights · EC2 preview](../index.html#file/59_masking/tables/checked_bins.rds). [59m](section_59m_matched_figure.R) plots [libraries](figures/libraries.tsv), [both curves](figures/curves.tsv), [four adult pool contrasts](figures/dna.tsv) and [sensitivity analyses](figures/sensitivity.tsv).

## Execution and evidence

Use `research/R`. Run a → b → c, and d → e after b. Sections f, g and h can then run separately. The optional d2 route uses the original matching mates and the [20c](../20_fragments/reprocess_public.R) and [45ad2](../45_acquisition/section_45ad2_realign_normal.R) alignment settings. It performs no transfers. Full runs through e require EC2 and the original lab and public inputs. With the saved tables and count arrays the later comparisons can run locally. Run i → j after h, then k and l independently, then m. Sections i and j also need NumPy and j needs SciPy in the decoder environment for the same floating-point order as 55b2. To redraw on a Mac with the saved tables, use Rscript 59_masking/section_59m_matched_figure.R with dplyr, data.table, ggplot2, patchwork and Cairo. [Numerical evidence](../verification/external/README.md#reference-masking) distinguishes the two references, the missing original reads and the staging checks.
