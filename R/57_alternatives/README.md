# 57x · How could the strand gap shrink?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/57_alternatives/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

At sites of normal gain, the adult mutant retains **68% of the control strand gap** and **96% of the difference between nearby CpG means**. One local change of scale struggles to explain both. A mixture that varies by site still fits the aggregate means. These tests followed [the main EM results](../57_em/README.md). The [time-stamped plan](../../reviews/em_alternatives/plan.md) records which observations suggested each exploratory test.

[![Paired observations with chromosome intervals and a hypothetical two-state mixture](figures/alternatives.png)](figures/alternatives.pdf)

In A, compare the third row with one. The first two rows are descriptive. In B, a point on the dashed line mixes two states that share one preference within each state. The mutant mean falls on the line. The inferred proportions are illustrative. [Draw the figure](section_57x14_local_figure.R) · [View its data](../index.html#dir/57_alternatives/figures) · [Comparison evidence](../verification/external/README.md#alternative-explanations-for-the-em-signal)

## Trace one neighbor

[57x01](section_57x01_control_screens.R) reconstructs the [eight selections](tables/targets.tsv) from [57a](../57_em/section_57a_paired_release.R) and the [53d preferences](../53_sequence/section_53d_strand_scores.R). Each male or female adult pair is measured twice, with different juvenile screens. M1 and F1 are separate animals in adult batch 1. M1 uses F1 control to orient the differences and uses batch 2 to classify regions. The other comparisons rotate those roles. Each library pools three mice. The [assignment table](tables/assignments.tsv) keeps all roles visible.

[57x02](section_57x02_local_dilution.R) uses consecutive sampled CpGs from the same 500 bp window. At the first gain site in the example in [57](../57_em/README.md), the next sampled site is 48 bp away. Define the strand difference at one site as D, and the difference between the two sites' mean modification as B. A common change of scale and offset across this pair requires D(mutant) × B(control) = D(control) × B(mutant). This equality survives different offsets and slopes in different pairs. Each product combines two genotype measurements.

```r
source("57_alternatives/adjacent_sites.R")
em <- em_panel()
s <- read.delim("57_alternatives/tables/local_screens.tsv.gz")
j <- with(s, which(pair=="M1" & screen==12 & group=="gain" &
                   minimum==3 & separation=="all" & orientation=="other_sex"))
pairs <- readRDS("57_alternatives/tables/local_pairs.rds")[[j]]
at <- pairs[pairs[,"anchor"]==29, ,drop=FALSE]
at
em$panel[as.integer(at[1,1:2]), 1:5]
em$percent[as.integer(at[1,1:2]), c("ctrl_M1","mut_M1","ctrl_F1"), ]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/30_57_alternatives_README.log)

Pairs are chosen before depth filtering. The two directions can both contribute if neither independent sign is tied. Across assignments, 33,317–35,477 distinct pairs contribute at depth three. The [ratio of the product means](tables/local.tsv) is 0.696 [0.674, 0.718]. The 95% interval uses matched deletions of one chromosome with the pools held fixed. [57t](../57_em/section_57t_local_rescaling.R) reorients the same type of pair using separate mice or another chemistry. [Its results · plain TSV](../reading/tables/57_em/tables/rescaling.tsv) also test a different hypothesis about the larger and smaller strand gaps within a pair.

## Which alternatives remain?

| Question | Calculation and evidence |
| --- | --- |
| Could a nonlinear response preserve the difference on another scale? | [57x03](section_57x03_hazard_approximation.R) derives the approximation for cumulative exposure, including the error at 100% modification. [57x04](section_57x04_finite_coverage.R) integrates over the possible counts in 5, 8 or 12 draws without replacement. All eight unweighted degree-eight [threshold contrasts](tables/bernstein.tsv) are negative at strong-preference gains. The conclusion depends on which class of transformations is allowed. [57x05](section_57x05_exposure_ratio.R) gives a [log₂ product ratio](tables/hazard.tsv) of −0.176 [−0.201, −0.151] at eight reads. The fitted approximation bounds have their own intervals. |
| How much unobserved heterogeneity would fixed conditional odds require? | [57x06](section_57x06_hidden_states.R) estimates second moments without reusing the same read. At gains the [estimated covariance floor](tables/latent_thresholds.tsv) is 543 squared percentage points at depth three. It depends on independent binomial sampling and constant conditional odds at a site. The opposite-sex version assumes the direction transfers. For normal losses the interval includes zero using the same pool but excludes it with the other sex. [All nine strata](tables/latent_strata.tsv) use independent measurements of amount and change. |
| Can a mixture match the aggregate signal? | [57x07](section_57x07_mixture_example.R) constructs [nine examples](tables/mixture_examples.tsv). Two hypothetical states with the same odds ratio of 1.552 reproduce the two mutant means when combined in proportions 32.25% and 67.75%. A separate three-state calculation also works. Neither identifies cells in this experiment. |
| Could poorer protection of 5mCG explain the difference? | Only about one tenth of the strong sites have either orientation represented on the [masked plasmid](tables/plasmid_overlap.tsv). [57x08](section_57x08_internal_controls.R) uses [57f](../57_em/section_57f_external_strands.R) to find stable genomic controls with at least 80% 5mCG in both genotypes in the other batch. After exact word matching, the [gap change](tables/controls.tsv) is −3.01 points in gains and −0.24 in these controls. The latter started with a gap of only 0.57. Matching the 8-mer did not equalize the starting phenotype. |
| Would recovery of only one read state fit the depth change? | [57x09](section_57x09_read_recovery.R) compares either strand in either genotype. For the mutant favored side, the observed weighted discrepancy is −3.05 points. The [two predictions](tables/recovery.tsv) are −0.11 and −0.14. Changes in both channels or errors unrelated to depth remain possible. |
| Could a few sites account for the whole pattern? | [57x10](section_57x10_sparse_changes.R) estimates a [lower bound](tables/sparse.tsv) for the proportion with decreased signed gap. At three reads the fixed estimate is 23.8%. Keeping all read noise gives 2.34% under the separately specified raw scale. Reducing the variance correction by 10% lowers the first estimate by [9.34 points](tables/noise_sensitivity.tsv). These estimates depend on the sampling model and cannot classify an individual CpG. |
| Do reversals recur in a held-out pair? | [57x11](section_57x11_reversal_tests.R) tests discovery signs with three other pairs or a separate batch. At 10 points the [gain-neighbor comparison](tables/ordering_support.tsv) falls below 50 observations in some chromosome omissions. [57x12](section_57x12_ordered_changes.R) orders physical strands for the [retained comparisons](tables/ordered_changes.tsv). The product is preserved when both signs are multiplied by the same sign or the two entries are swapped. The individual changes differ. No supported negative product establishes a reversal. |
| How large is the noise? | [57x13](section_57x13_direct_recount.R) reads the delivered ZIP again in 16-bit units. [The three direct checks](tables/direct_checks.tsv) use grouped neighbors, direct subtraction of read variance and count combinations. The [ratios of observed to nominal variance](tables/dispersion.tsv) for the change of the strong-A strand gap average 1.000 and 1.023 across early selections for the two batches. Agreement with this scale cannot identify the cause of any particular discrepancy. |

## Rerun a comparison

From `research/R` use the command in each section header. Start with [57a and c](../57_em/README.md) and 57x01. Use the saved 57f registry and 57g control for x08. Run x02 before [57t](../57_em/section_57t_local_rescaling.R), x03 and x04 before x05, x11 before x12, x03 before x13, and x02 and x07 before x14. The other main comparisons are independent once the EM inputs exist. The saved study tables suffice to redraw x14 on a Mac with dplyr, tidyr, ggplot2 and patchwork. Full genomic extraction is described in chapters 53 and 56. The [review methods](../../reviews/em_alternatives/methods.md) give the model assumptions and derivations.

The [historical optimized ratio](section_57x10a_failed_ratio.R) is excluded from the recommended path. In M1, screen 22, at depth five, the corrected odds variance after omitting chr17 is [−3.96 × 10⁻⁶](historical/failed_ratio.tsv). The archived analysis stopped there. [The signed calculation](tables/sparse_conflicts.tsv) retains that negative estimate and avoids dividing by the corrected second moment.
