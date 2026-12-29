# 68nd · Do the average signs occur at individual sites?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/68_pairs/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [regression decomposition](../68_amount/README.md) can describe an average while few individual sites show both signs. On the first normal-loss screen, 7,509 sites meet the TET score criterion. Of these, 6,686 have modified calls on both sides in both mice. **239** have less 5hmCG per valid call and a larger 5hmCG share on the favored strand in both mice. **39** have the reverse pattern. [All assignments](tables/cooccurrence_counts.tsv) include ties and the cross-mouse comparisons.

## Two ways to compare without a slope

[68nd01](section_68nd01_high_and_low.R) and its [pair definitions](direct_pairs.R) use either high and low CpGs in a window (at least +0.5 and at most −0.5 SD) or the two sides of a single site with at least one SD of score difference. [68nd02](section_68nd02_pair_intervals.R) gives each window equal weight for rates and each pair equal weight for sign counts. In normal losses, high minus low H is −6.61 points between CpGs and −1.62 between strands. The ratios of summed H to summed T move by +0.93 and +2.85 points. Requiring positive T for both partners and averaging those shares gives +0.61 and +2.44. [Differences · EC2 preview](../index.html#file/68_pairs/tables/pairs.tsv.gz) · [Pair counts](tables/pair_counts.tsv) · [One mouse on chr14](tables/loss_example.tsv).

[68nd03](section_68nd03_simultaneous_signs.R) orders the two sides by sequence preference. [Integer cross-products](joint_signs.R) distinguish exact ties from poorer precision at low coverage. The following reads [the first screen · EC2 preview](../index.html#file/68_pairs/tables/loss_signs_11.tsv.gz). A minimum of five leaves 194 versus 29 of 4,663. [68nd04](section_68nd04_recurrence.R) computes the [paired genomic intervals · plain TSV](../reading/tables/68_pairs/tables/cooccurrence.tsv) and repeats the comparison with the score displaced by 21 bases.

```r
sites <- read.delim(gzfile("68_pairs/tables/loss_signs_11.tsv.gz"))
eligible <- subset(sites,minimum>=1)
with(eligible,table(H2<0 & share2>0,H3<0 & share3>0))
head(subset(eligible,H2<0 & share2>0 & H3<0 & share3>0))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/47_68_pairs_README.log)

## Does the measurement itself explain the signs?

1. [68nd05](section_68nd05_calling_backgrounds.R) defines [backgrounds](call_background.R) from the four adult control pools. All measured strand differences come from CBM2 or CBM3. At lab T of at most 3%, the external H level is 0.63% and the TET preference slope for H is still +0.107 points per SD. Both tissue differences and calling error are possible.
2. [68nd06](section_68nd06_matched_backgrounds.R) [matches](balanced_backgrounds.R) high H (at least 20%) and low H (at most 3%) within exact sequence and five-point bins of lab T starting at 70%. [Common weight · EC2 preview](../index.html#file/68_pairs/tables/background_weights.tsv.gz) totals 761,372 sites in each arm. [68nd07](section_68nd07_quality_intervals.R) calculates the [high-minus-low contrast](tables/quality.tsv). The H slope changes by +3.96 points, and the failure slope by +0.43. The comparison weights sites equally. The [earlier support intervals](historical/support_intervals.tsv) attached uncertainty to exact counts and are excluded from the recommended report.
3. [68nd08](section_68nd08_unmodified_controls.R) recovers [published control rates](tables/wga_controls.tsv) by counting calls. On unmodified WGA DNA, 0.240% of calls are labeled H but 43.05% of the false modified calls are H. The same label can look large with a small denominator.
4. [68nd09](section_68nd09_uniform_error.R) uses the [restricted error model](../../investigations/nanopore/calibration_plan.md) to find [conditional thresholds](tables/calibration_bounds.tsv) from [separate animal and screen estimates](tables/calibration_splits.tsv). To erase the share ordering requires at least 1.88% false total modification between CpGs or 11.39% across strands under the common matrix assumptions. The negative controls give 0.56% overall and 1.14% above 70% GC. These controls do not establish a correction for mouse DNA. Allowing arbitrary allocations of failed calls spans both signs in the H comparisons.

Use [68ns01](../68_sites/section_68ns01_count_links.R) and [53d](../53_sequence/section_53d_strand_scores.R) before 01, 03 and 05. From the R root run each section's header command. Sections 02, 04 and 06–07 run from saved R outputs on a Mac. Rebuilding 08 requires the retained public controls listed in [68a](../68_nanopore/tables/source_files.tsv). Section 09 uses the original NumPy generator for 100 synthetic detectors alongside the real comparisons. See [the checks](../verification/external/README.md#nanopore-pairs-and-failure-controls) and [the earlier study discussion](../../investigations/nanopore/measurement.md).
