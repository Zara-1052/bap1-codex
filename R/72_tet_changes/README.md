# Does the same developmental history predict both perturbations?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/72_tet_changes/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the spatial comparison](figures/spatial.pdf). Each row asks how much more 5hmCG changed at centers than in their flanks. The top row uses Purkinje Tet1/2/3 knockout minus WT. The bottom uses adult cerebellar Bap1 mutant minus control. A positive number can arise from a gain in the center, a loss in the flanks, or both. [The worked chromosome 1 example](../71_purkinje_sites/README.md#follow-a-regulatory-position-to-a-plotted-value) shows the second possibility.

## At the same regulatory positions

1. [72a](section_72a_center_and_flank.R) follows [48,105 late PC anchors · EC2 preview](../index.html#file/72_tet_changes/tables/pc_late_sites.tsv.gz) into 29,469 with dyads observed in both windows. The mean spatial change after Tet loss is +6.27 points. The chromosome interval is +5.75 to +6.86. Individual estimates are noisy, with 15,825 positive, 13,532 negative and 112 within one millionth of a point of zero. Each eligible anchor counts once. Dyad occurrence counts can include the same dyad in two windows. Compare [each support rule · EC2 preview](../index.html#file/72_tet_changes/tables/spatial_eligibility.tsv.gz), [all estimates · EC2 preview](../index.html#file/72_tet_changes/tables/paired.tsv.gz) and [the group differences · plain TSV](../reading/tables/72_tet_changes/tables/paired_contrasts.tsv).
2. [72b](section_72b_pool_intervals.R) estimates a +0.060-point adult Bap1 change at the same late PC sites. Its four-pair interval spans −0.031 to +0.151. [The measurements · plain TSV](../reading/tables/72_tet_changes/tables/paired_libraries.tsv) and [pool design](tables/pool_designs.tsv) separate this question about tissue variation from the chromosome resampling in 72a. The P12 calculation fits genotype and sex because replicate numbers do not identify pairs. [Arbitrary early pairing · plain TSV](../reading/tables/72_tet_changes/historical/early_pairing.tsv) was superseded. [Which intervals change · plain TSV](../reading/tables/72_tet_changes/tables/library_comparison.tsv) matters even when the estimates stay the same.
3. [72c](section_72c_crossed_histories.R) was motivated by seeing these comparisons. Inspect [the four cell means](tables/crossed_cell_means.tsv) and [weights](tables/crossed_weights.tsv) before [the estimates](tables/crossed.tsv). At Frank anchors, comparing 198 PC-late/Frank-early sites with 121 PC-early/Frank-late sites gives +9.40 points for Tet loss and −3.49 for Bap1 loss. Sorted granule labels give a much weaker separation. In the earlier column names, `gc_late` denotes the second reference, including when it is Frank. [Membership codes · EC2 preview](../index.html#file/72_tet_changes/tables/crossed_memberships.tsv.gz) are 0 for excluded and 1–4 in weight-column order.
4. [72h](section_72h_spatial_figure.R) draws both scales from [these 12 estimates](tables/spatial_points.tsv) and [24 individual pool changes](tables/spatial_pools.tsv). The bars condition on the libraries. Only one TKO DNA profile was deposited. A chromosome interval cannot estimate biological variability among knockout animals.

## Along active genes

[72d](section_72d_active_genes.R) requires a clean body of at least 100 kb and 100 common dyads for the long set. Purkinje expression requires an adult mean of at least 10 CPM and both replicates at least 5. The granule criterion is at least 10 donor-averaged adult CPM. Missing RNA remains separate. Inspect [the full selection · EC2 preview](../index.html#file/72_tet_changes/tables/gene_selection.tsv.gz) or [the exact definitions](gene_groups.R). There are 1,843 eligible long genes and 764 meeting both expression criteria. Other panels cover shorter genes, less active genes, the [published valleys · plain TSV](../reading/tables/71_purkinje_sites/tables/valley_regions.tsv), Hox genes and the historical Brd4 and Etv1 subsets.

[72e](section_72e_gene_responses.R) shows a Spearman correlation of 0.095 for the adult 5hmCG changes in [the 764 genes · EC2 preview](../index.html#file/72_tet_changes/tables/long_both_points.tsv.gz). The interval from reweighting fixed ranks by chromosome is 0.024 to 0.162. For total modification the estimate is 0.012 with bounds −0.065 to +0.097. [Membership and exclusions · EC2 preview](../index.html#file/72_tet_changes/tables/gene_memberships.tsv.gz) precede [group summaries · plain TSV](../reading/tables/72_tet_changes/tables/gene_groups.tsv) and [correlations · plain TSV](../reading/tables/72_tet_changes/tables/gene_correlations.tsv). A missing H share removes that row from all outcomes in this comparison. The [initial Hox test](historical/empty_resamples.tsv) encountered chromosome samples containing no genes in the set. Revised intervals require at least ten represented chromosomes, and correlations also require more than forty genes.

The split analysis selects developmental responses on one half of the CpGs and measures outcomes on the other. Every gene needs at least 35 dyads in each half for trajectory selection. See [quartiles and tied boundaries](tables/quartiles.tsv), [test sets · EC2 preview](../index.html#file/72_tet_changes/tables/gene_sets.rds) and [the groups too small to report](tables/gene_support.tsv). Each lab fold uses one female and one male pool per condition. The two evaluations reuse genes and Purkinje libraries.

[72f](section_72f_predict_Bap1.R) is a separate test of prediction beyond expression, length, shared density and normal methylation. It requires 20 dyads in each fold. [The ridge fit](held_chromosome.R) standardizes on training chromosomes, then adds squares and pairwise terms in the quadratic model. Compare [all 96 fits](tables/gene_predictions.tsv). For 5hmCG in jointly active long genes, adding the Tet change to the linear normal-state model changes held-out Q² by −0.00035 and +0.00275. Both quadratic additions reduce Q². The Tet measurement contributes little consistent predictive information under these tests.

```r
pred <- readRDS("72_tet_changes/prediction/predictions.rds")
example <- pred[["long_both 0 h state 1"]]
subset(example, chrom == "chr1")[1:4, ]
fit <- readRDS("72_tet_changes/prediction/coefficients.rds")
fit[["long_both 0 h state 1"]]$chr1$with_tet$beta
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/55_72_tet_changes_README.log)

## Could read depth change the estimate?

[72g](section_72g_constrained_fractions.R) enumerates independent binomial outcomes conditional on the WT observations. With one BS and one OxBS observation, the expected upward shift from truncating negative H at zero is M × (1 − S), where S = M + H. For the 764 genes the [hypothetical shift](tables/lowdepth.tsv) averages 3.94 points at this depth and 2.86 at depth two per channel. The measured difference is +2.39. These scenarios illustrate why low depth matters. They do not estimate the true depth or supply a correction. The separate [read analysis](../69_strand_index/README.md) starts from actual library measurements.

## Execution

From `research/R` use [71e](../71_purkinje_sites/section_71e_measured_windows.R) then 72a → b → c and h. For gene analyses use 72d → e and f. The weights in a are used by e. Only a needs the original generator to rebuild the saved [chromosome draws · EC2 preview](../index.html#file/72_tet_changes/tables/chromosome_draws.rds). With that file the summaries, fits and figure use the saved tables on a laptop. Section g uses [70b](../70_purkinje/section_70b_deposited_strands.R), 71d, 71e, 72a and d and is best run on EC2. See [the recorded comparisons](../verification/external/README.md#tet-spatial-and-gene-comparisons) and [the original methods](../../investigations/tet_reference/methods.md).
