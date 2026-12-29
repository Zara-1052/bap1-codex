# 52  How much does sharing reads change the answer?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/52_neighbors/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the figure](figures/same_cpg.pdf). At 15,563 H2AK119ub gain centers the product of changes in 5mCG and 5hmCG is **−12.15** using the same eight libraries in both changes. Accounting for mutually exclusive read categories gives **+8.31**, very close to **+8.30** in separate batches. Units are squared percentage points. All three estimates here require at least two observations in every adult library at every retained position.

A different question follows from [the control-level comparison](../51_dyads/README.md). Where the total is similar in two nearby CpGs, which one has a larger change? The answer varies across site sets and restrictions. The count release lets us include all modified calls in that total, including reads with unresolved type.

## Follow one pair

[52a](section_52a_counts.R) combines the [51j observations](../51_dyads/section_51j_paired_sites.R) with integer counts, depth and a 102 bp neighborhood. The CpG at zero-based chr12 position 81,107,188 is measured on the earlier grid and lacks coverage in one newer [adult sample](../verification/external/52a_missing.tsv). The other 1,397,780 unique positions are fully covered. In [52b](section_52b_neighbor_pairs.R) the baseline controls differ from both the evaluation controls and their matched mutants. The control sum must be at least 10% and below 90%. The share is H divided by typed M + H. Match within five points of the full modified percentage and require a difference of at least 20 points in share. Every pair lies in a single element. Overlapping elements can use the same CpG.

```r
pairs <- readRDS("52_neighbors/pairs/chr1_pairs.rds")
x <- pairs[["atac_loss flank batch2"]]
i <- which(x$center==75445195 & x$keep$near200)
data.frame(high=x$high[i],low=x$low[i],gap=abs(x$high[i]-x$low[i]))
d <- read.delim("52_neighbors/direct/accepted.tsv")
subset(d,draw==1)
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/22_52_neighbors_README.log)

There are 16 accepted pairs at this example summit. Its high-share minus low-share difference in the adult total response is −4.38 points. [The 228 direct checks](direct/neighbors.tsv) include examples in both directions. [52d](section_52d_direct_pairs.R) independently reopens 16 coverage tracks, 8 count sources and the reference. Compare [all 733 accepted pairs](direct/accepted.tsv) and the [site exclusions · EC2 preview](../index.html#file/52_neighbors/direct/sites.tsv.gz). This reruns the original seed and candidate order.

[The definitions](pair_measurements.R) make all 15 restrictions explicit. [52c](section_52c_support.R) averages over eligible pairs within an element, then gives each supported element equal weight. It keeps [support · plain TSV](../reading/tables/52_neighbors/tables/nearby_support.tsv) when fewer than 30 elements qualify or a chromosome omission leaves fewer than 10. Among ATAC-loss flanks and pairs ≤200 bp apart, the two held-out batches give +2.50 [1.60, 3.39] and +1.13 [0.43, 1.82] points. Tightening several restrictions together leaves 265–309 elements with effects of +0.28 to +0.84 points and chromosome intervals that include zero. [All estimates · EC2 preview](../index.html#file/52_neighbors/tables/nearby_splits.tsv.gz) · [Ranges over assignments · EC2 preview](../index.html#file/52_neighbors/tables/nearby_summary.tsv.gz). This exploratory comparison cannot establish a direction of molecular conversion.

## Follow one product

1. [52e](section_52e_exact_products.R) starts with the 01 adult counts in all 15 fixed panels. The [seven coverage choices](tables/site_support.tsv) include both the older support intersection and the newer adult-only grid. A gene or bin must have at least 20 retained CpGs. Both windows of a summit must contain at least one. The [site formulas](exact_products.R) keep equal-site and read-weighted effects separate. The corrected statistic adds a term for shared sampling of mutually exclusive calls. At a pool with depth n and percentages M and H the term is M × H / (n − 1), multiplied by the squared genotype contrast weight 1/16. No depth-one correction is reported.
2. [52f](section_52f_shared_reads.R) derives [region averages](tables/site_results.tsv) and [individual pool summaries · EC2 preview](../index.html#file/52_neighbors/tables/site_pools.tsv.gz) from [chromosome totals · EC2 preview](../index.html#file/52_neighbors/tables/site_by_chr.tsv.gz). At H2AK119ub gains the difference between corrected and disjoint estimates is +0.018 [−0.51, +0.54] with library identities fixed. This checks the counting explanation on these data. Biological variation and biases shared across groups remain.
3. [52g](section_52g_same_site_figure.R) combines those effects with [the within-region rankings](../51_dyads/tables/rank_summary.tsv), [the genomic decomposition · EC2 preview](../index.html#file/51_dyads/tables/fractions_products.tsv.gz) and the held-out pair results. [Panel C](tables/scale_plot.tsv) assigns 61.7% of the negative cross-batch covariance to the first 25 kb step, and 7.27% to the final change from 200 bp to single positions. The denominator is the covariance around the genome means in 17,586,817 shared grid CpGs. The [complete plotting object · EC2 preview](../index.html#file/52_neighbors/tables/same_cpg.rds) retains all observation counts and intervals.

## Rerun

Use `research/R` as working directory. The first branch runs 52a–d after 51j. The second runs e–f after [51a](../51_dyads/section_51a_regions.R) and [01](../01_measurements/README.md). Section g needs both. For 52a use the [04a export](../04_reference/section_04a_mm10.R) or set `BAP1_FASTA_DIR` to the folder containing `major.fa` and its index. Section d uses the original EC2 files. Rerun c, f and g from their saved summaries on a laptop. For evidence see [the field comparisons](../verification/external/README.md), [the original coverage choices](../../investigations/counts/methods.md), [the neighbor hypothesis history](../../investigations/dyads/predictions.md) and [direct count study](../../reviews/dyads/README.md).
