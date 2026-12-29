# 34 · Which molecular changes accompany a 25 kb compartment shift?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/34_regional/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Compartment labels](../33_compartments/README.md) · [Library-level responses](tables/multi25_samples.tsv) · [All fitted contrasts](tables/multi25_contrasts.tsv) · [PC1 and H2AK119ub grid](tables/axis25_grid.tsv)

[Three figures](../index.html#dir/34_regional/figures) · [Execution order and inputs](execution.md) · [Agreement and corrections](../verification/contacts/34.md)

In adult cerebellum the regions with the largest gains in H2AK119ub percentile tend to gain more **5mCG + 5hmCG**. The regions moving toward the A compartment tend to increase **the share of that sum classified as 5hmCG**. Those two changes can offset one another in a measurement of 5mCG alone. The measurements are from bulk tissue. Neither association identifies a reaction rate, a particular cell type or a causal path.

Start with the [DNA grid](figures/cg_axes.pdf), the [RNA comparison](figures/rna_axes.pdf) and [H3K36me2 context](figures/k36_context.pdf). Below each question, follow the numbered calculations to change a definition. The [run order](execution.md) separates execution prerequisites from this reading order.

## What do the numbers mean?

Use the 25 kb position as the unit of a genomic prediction. For uncertainty among biological libraries, first average the selected bins within each library. A positive genotype effect always means mutant above control. Positive PC1 points toward A. Early Hi-C is P13, early DNA and chromatin are P12, and the early RNA workbook covers P11–P12.

Of 95,394 mapped regions, 88,448 pass the combined masks. Rank each histone library over those clean bins, with mean ranks at ties. Now keep the 87,797 bins with ten or more CpGs measured in all 16 evoC pools. The 17,587,064 included CpGs contribute equally **within** a bin, and each bin contributes equally to a group mean. The classified sum omits modified calls whose type was unresolved. Calculate the share as 5hmCG divided by 5mCG plus 5hmCG within each pool, then compare genotypes in percentage points.

Among the highest fifth of H2AK119ub changes, the compartment shift distinguishes two patterns. [Grouped measurements](tables/axis25_grid.tsv) · [Per-pool means](tables/axis_grid_samples.tsv) · [Library uncertainty](tables/axis_grid_models.tsv)

| PC1 change | Bins | 5mCG + 5hmCG | 5hmCG | 5mCG |
| --- | ---: | ---: | ---: | ---: |
| Lowest fifth, toward B | 4,285 | +1.17 | −1.59 | +2.75 |
| Highest fifth, toward A | 5,153 | +0.92 | +0.82 | +0.10 |

The sum rises in 4,078 of the latter 5,153 bins and 5hmCG rises in 4,057. Only 2,754 have a positive 5mCG change. This is one reason to inspect the two classified components separately.

## Local measurements and chemistry

1. [34a](section_34a_fragments.R) counts fragments from the 14 aligned adult nuclear RNA libraries. [34a2](section_34a2_assignments.R) independently reconstructs spliced assignments. [34b](section_34b_normalize.R) normalizes the resulting counts. [34c](section_34c_rna_neighbors.R) distinguishes the bin from its surroundings. [Assignments](../verification/contacts/34a2_blocks.tsv) · [Count and normalization checks](../verification/contacts/34ab_counts_and_normalization.tsv) · [Neighbor checks](../verification/contacts/34c.tsv).
2. [34d](section_34d_tile_means.R) starts with [03b](../03_regions/section_03b_measure_intervals.R), [01b](../01_measurements/section_01b_common_cpg.R) and [33](../33_compartments/README.md). Set `BAP1_BINS` to the full 02b grid on EC2. Twenty-five 1 kb means contribute to a bin. The DNA denominators are the common CpGs. Empty tiles add zero to the sum and zero to the denominator. [Measurements · EC2 preview](../index.html#file/34_regional/tables/multi25.rds) · [Direct checks](../verification/contacts/34d.tsv).
3. [34e](section_34e_region_contrasts.R) compares compartment groups within library, then fits mutant minus control at each age. It preserves [both PC1 boundary choices](tables/exact_boundary_effects.tsv). [34f](section_34f_amount_and_share.R) separates the classified sum from its 5hmCG share. [34g](section_34g_cg_grid.R) crosses the H2AK119ub response and map-shift quintiles. [Comparison tests](../verification/contacts/34e.tsv) · [Amounts and fractions](../verification/contacts/34f.tsv) · [Joint grid](../verification/contacts/34g.tsv).
4. The older six-mark gene model answers a separate question. [34h](section_34h_prior_marks.R) uses the supplied H3K36 profile and [66t3](../66_noncg/section_66t3_gene_marks.R) reconstructed DiffBind assignments. Only 483 genes have all six measurements. [Model results](tables/legacy_6mark.tsv) · [Gene-by-gene verification](../verification/contacts/34h.tsv).

## Uncertain early antibody identities

[34i](section_34i_early_identity.R) exchanges or excludes the two uncertain early H2A.Z records. The result for early H2A.Zac in H3K27me3-marked switching bins changes from +0.103 log₂ units (q = 0.075) to +0.145 on exchange or +0.146 after exclusion. These values compare 589 higher-shift and 787 other marked switching bins. [Complete changes](identity/contrasts.tsv). [34j1](section_34j1_recalibrated_heights.R) incorporates the 24zc percentile map and [37k1](../37_nuclear/section_37k1_measurement_windows.R) interval inputs on EC2. [34j2](section_34j2_recalibrated_effects.R) tests the [additional normalization change](identity/rescaled/changes.tsv). [Verification and downstream consequences](../verification/contacts/identity.md).

## Follow one region in Kirrel3

[34s1](section_34s1_within_gene.R) saves all [21 full 25 kb Kirrel3 intervals](tables/within_gene_Kirrel3.tsv). The first interval, chr9 [34,500,000, 34,525,000), has 223 common CpGs. It sits in the lowest fifth of both H2AK119ub change and PC1 change. Its +4.26 point 5mCG change and −3.95 point 5hmCG change sum to about +0.32 points. The values below retain full precision.

```r
library(data.table)
source("34_regional/axis_grid.R")
x <- regional_bins()
region <- x[chrom == "chr9" & start == 34500000L]
region[, .(ncg, adult_mc_response, adult_hmc_response, adult_total_response)]
grid <- axis_grid(x)
grid[chrom == "chr9" & start == 34500000L, .(uq, pq, U, PC, mc, hmc, total)]
site <- readRDS("01_measurements/sites/chr9.rds")
i <- which(site$common & site$pos >= region$start & site$pos < region$end)
stopifnot(length(i) == region$ncg)
site$milli[i[1:3], 9:16, "hmc"]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/16_34_regional_README.log)

Rows of the last matrix are CpGs, columns are adult pools. The source rates are thousandths. [34f](section_34f_amount_and_share.R) checks direct site differences against the tile-based route in 34d. The [gene-centered comparison](tables/within_gene.tsv) gives one gene one unit of weight and retains at least three bins after each restriction. Across 20,452 bins in 2,495 genes, the within-gene correlation of PC1 change with change in share is 0.186 before adjustment and 0.103 after position, local RNA and other chromatin. [38](../38_gene_contacts/README.md) asks a different question at finer resolution, including the change along an active gene, matching and positional coverage.

## Can the comparison generalize to another chromosome?

- [34k1](section_34k1_chromosome_prediction.R) leaves each chromosome out of a standardized ridge fit. Q² is one minus held-out squared error divided by variation around the overall mean. The [increment](tables/axis25_deltas.tsv) measures how much the next predictor adds on the same rows. Adding H2AK119ub change last improves Q² for the classified sum by 0.0407. Adding PC1 change last improves Q² for the share by 0.0500. Each improves the specified endpoint on all 19 chromosomes. [Scores](tables/axis25_models.tsv) · [Errors by chromosome](tables/axis25_chromosomes.tsv) · [Model and scaling equations](chromosome_models.R).
- [34k2](section_34k2_independent_libraries.R) checks the grid means across libraries, then holds apart two DNA batches, alternating histone halves and three Hi-C pairs. The increase in Q² for share from adding PC1 ranges from 0.0307 to 0.0372 across the [twelve splits](tables/axis_split_models.tsv). Samples recur across splits. The [34k3](section_34k3_spatial_scale.R) [block](tables/axis_scale.tsv) and [distance](tables/axis_lags.tsv) comparisons keep genomic gaps intact.
- Early PC1 change has a larger raw correlation with adult change in share than adult PC1 change does, 0.527 versus 0.437. [34l1](section_34l1_two_ages.R) subtracts joint starting-state means before reranking. [34l2](section_34l2_age_prediction.R) controls both ages of chromatin and early DNA. In the full cohort, adding the adult change last improves [Q² by 0.0356](tables/age_model_gains.tsv), versus 0.0019 for the early change added last. The [opposite-batch baseline](tables/age_independent_baseline.tsv) avoids using the same adult DNA measurement on both sides.
- [34l3](section_34l3_other_chromosomes.R) and [34l4](section_34l4_trans_prediction.R) test [trans preferences](tables/trans_axis_relabel.tsv) at 19,470 supported 100 kb positions. [34s5](section_34s5_trans_and_rna.R) adds RNA and evaluates both [joint predictions](tables/trans_RNA_improvement.tsv) and [residual label assignments](tables/trans_RNA_perms.tsv). Keep these comparisons separate from same-chromosome partner choices in chapter 35.
- [34m1](section_34m1_dna_labels.R) exchanges the four adult DNA pairs within sex and batch. [34m2](section_34m2_chromatin_labels.R) instead exchanges whole histone or Hi-C libraries. The [observed absolute rank](tables/assay_relabel.tsv) for the H2AK119ub association with the sum is 2 of 924 possible assignments. [Every pair](tables/assay_pairs.tsv) has a positive association with that sum. These conditional relabelings are sensitivity analyses because the questions arose after exploring the data.

## Can measurement chemistry or starting state explain the grid?

[34n1](section_34n1_pilot_sites.R) matches [WGBS and evoC sites](tables/pilot_support.tsv) and scores the same-strand CH pilots from [66d2](../66_noncg/section_66d2_pilot_sites.R). A WGBS observation needs depth 1–20. The pooled comparison averages the available mice per genotype at each site. Across autosomes, 5,744,997 CpGs have at least one mouse per genotype, and 178,249 have all four. [34n2](section_34n2_pilot_groups.R) compares [equal bin and equal site weights](tables/pilot_contrasts.tsv). The high-minus-low H2AK119ub difference in the pooled WGBS response is +1.31 points with equal bin weights versus +1.74 for the evoC classified sum at the same sites. The four pilot pairs reuse mice and these animals contributed to adult pools. [Shared donors](../01_measurements/section_01f_donors.R).

[34o1](section_34o1_chromatin_matching.R) estimates [overlap weights](overlap_weights.R) in six sample splits. [34o2](section_34o2_matched_effects.R) holds those weights fixed for the genomic resampling, then contrasts high and low bins in each library. At high H2AK119ub shift, the adjusted difference in 5hmCG change between extreme PC1 fifths is +1.07 points. [Effects](tables/balance_effects.tsv) · [Effective support](tables/balance_support.tsv) · [Figure calculation](section_34y1_cg_figure.R).

[34p1](section_34p1_outside_accessible_sites.R) removes ATAC peaks and their 2 kb flanks. In [34p2](section_34p2_masked_comparisons.R), 87,788 positions retain 14,059,220 common CpGs. [Alternative masks](tables/atac_mask_summary.tsv) include summits, consensus intervals and an intergenic set outside islands and other active intervals. At chr19 [4,425,000, 4,450,000), the last rule leaves eleven CpGs but [two pools have no classified modification](tables/atac_zero_denominators.tsv). Their shares stay missing.

## What does nuclear RNA explain?

[34q1](section_34q1_rna_populations.R) keeps [all candidate assignments · EC2 preview](../index.html#file/34_regional/tables/rna_candidates.tsv.gz). [34q2](section_34q2_rna_features.R) assigns RNA by overlapping gene length or the nearest first transcribed base, preserving [individual links · EC2 preview](../index.html#file/34_regional/tables/rna_gene_map.rds). The [RNA model design](section_34r1_rna_design.R) separates local, nearby, gene-linked and earlier measurements.

In [34r3](section_34r3_rna_adjustment.R), the share model scores 0.516 before PC1 or RNA, 0.566 after adding PC1, 0.687 after adding RNA alone and 0.696 with both. Thus the [last-added PC1 gain](tables/rna_adjust_gains.tsv) falls to 0.00894. [34r4](section_34r4_rna_components.R) separates abundance from genotype change. With only adult levels included the gain is still 0.0466. [34r2a](section_34r2a_tree_forecasts.R) and [34r2b](section_34r2b_tree_scores.R) show the corresponding [nonlinear comparison](tables/rna_tree_gains_all.tsv). A zero count is an observation under this protocol. It does not establish that a region was transcriptionally silent. [85r07](../85_region_review/section_85r07_empty_RNA_bins.R) shows why paired subtraction can give a tiny negative difference even in all 21,997 empty regions. Accounting for library cancellation [restores their exact zeros](../85_region_review/tables/zero_signs.tsv) without changing any RNA rank.

[34s2](section_34s2_paired_rna.R) builds twelve RNA measurements per matched pair. [34s3](section_34s3_rna_precision.R) uses products across **distinct** pairs to estimate the shared component of RNA covariance. For PC1 and the share, the [partial correlation](tables/rna_precision.tsv) falls from 0.322 without RNA to 0.177 with measured levels and changes, then to 0.167 with this adjustment. The approach assumes independent errors across pairs. Some mixed label assignments give impossible variances or nonpositive covariance matrices. [Only 28 of 128 PC1 assignments](tables/rna_precision_summary.tsv) yield a valid cross-pair estimate in the spatial model.

[34s4a](section_34s4a_match_rna.R) and [34s4b](section_34s4b_rna_matched_effects.R) rebalance the region groups. The +1.07 point 5hmCG contrast becomes +0.96 with RNA levels and +0.49 with RNA changes added. [Per-library means](tables/balance_RNA_samples.tsv) · [Contrasts](tables/balance_RNA_effects.tsv) · [Figure calculation](section_34y2_rna_figure.R). Conditional prediction and matching cannot distinguish transcription, processing or differences in the mixture of nuclei.

## Does H3K36me2 identify a specific interaction?

1. [34t2](section_34t2_joint_mark_ranks.R) crosses H2AK119ub change with either the **level** or **change** of H3K36me2. Rank the main five H3K36me2 libraries per genotype before restricting DNA support. An ambiguous pair 4 enters only the six-library sensitivity. [34t3](section_34t3_two_histone_models.R) compares [both versions](tables/joint_marks_improvement.tsv). [34t4](section_34t4_histone_precision.R) estimates what independent assay error would contribute to [replicate covariance](tables/joint_marks_precision.tsv). [34t5](section_34t5_donor_overlap.R) repeats the [donor overlap check](../../investigations/cohorts/README.md). Adding H2AK119ub change last for the classified sum improves [Q² by 0.0323 in batch 1 and 0.0311 in batch 2](tables/regional.tsv). Batch 2 shares labeled animals with the H3K36 experiment. Both improve on all 19 chromosomes.
2. [34t1](section_34t1_non_cg_tracks.R) measures sequence context and protection at common sites on two genotype-average EM tracks. The tracks cannot estimate variability between animals. In [34v1](section_34v1_context_grid.R), 87,793 bins have at least 50 shared CAC measurements. [34v2](section_34v2_histone_context.R) crosses seven mark definitions. In the 4,928 bins highest for both H3K36me2 level and H2AK119ub change, the mean classified sum increases 2.34 percentage points and CAC protection increases 3.27 points. [34v3](section_34v3_event_prevalence.R) shows that [3,512 and 3,612 of those bins](tables/k36_unadjusted_groups.tsv) respectively gain over a point.
3. [34u1](section_34u1_gene_measurements.R) and [34u2](section_34u2_gene_interactions.R) give a separate [per-library CA comparison](tables/gene_context_contrasts.tsv) for 3,225 long coding genes. The CA endpoint pools CAC with the other CA contexts. [34w1](section_34w1_pc1_in_context.R) returns to 25 kb bins and shows how [125 groups](tables/k36_three.tsv) separate by PC1. [34w2](section_34w2_library_effects.R) tests [individual libraries · plain TSV](../reading/tables/34_regional/tables/k36_three_samples.tsv). In the high-high subset, a low PC1 change accompanies −2.18 points of 5hmCG, while the highest fifth accompanies +1.13.
4. [34x1](section_34x1_four_group_matching.R) tests whether all four corners can be balanced at once. The strongest attempt with fifths that meets the constraints already has an effective group size of about 26. [The fuller sets of constraints fail for fifths](tables/k36_balance_support.tsv). [34x2](section_34x2_balanced_interactions.R) instead compares supported thirds, a broader population. Adding second moments to the full observed adjustment takes the raw CAC interaction from +2.55 to −0.13 points with a chromosome range of −0.48 to +0.18. [All supported estimates](tables/k36_balance_effects.tsv) · [Figure calculation](section_34y3_mark_figure.R).
5. [34v4](section_34v4_competing_interactions.R) asks whether other products carry similar information. Adding H2AK119ub change × H3K36me2 level first improves Q² for CAC by 0.0377. [Adding it last](tables/k36_interaction_tests.tsv) changes Q² by −0.00004. High H3K36me2 helps locate large responses, but these comparisons alone cannot identify a biochemical mechanism.

## Corrections and provenance

Use [34l5](section_34l5_exact_pc1_thresholds.R) for exact PC1 sign decisions and [34r5](section_34r5_annotation_sensitivity.R) to see what the older coding-only definition of a gene gap would have changed. The [earlier single-precision fit](historical/section_34u3_gene_precision.R) and [inconsistent GST ranking](historical/section_34w3_eligible_gst.R) are historical diagnostics. The [agreement guide](../verification/contacts/34.md) records their consequences and the ambiguity of early H2A.Z labels.

[Original chronology](../../investigations/contacts/plan.md) · [Measurement methods](../../investigations/contacts/methods.md) · [CG response](../../investigations/contacts/cg_response.md) · [Context limitations](../../investigations/contacts/k36.md) · [Partner analysis](../35_partners/README.md).
