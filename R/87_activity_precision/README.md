# 87 · Does imprecise measurement of activity explain the H2AK119ub association?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/87_activity_precision/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the predictions](tables/transfer_scores.tsv). The comparison uses 13,221 control acetylation peaks with an ATAC center and measurable DNA, before selecting on mutant chromatin changes. A signal that predicts best where the DNA was measured can help locate an association. A better prediction does not establish which change came first.

## Keep measurement positions separate

[87a](section_87a_collection_dates.R) reconstructs the 25 kb grid by [collection date](tables/dates.tsv), [RNA pair](tables/RNA_pairs.tsv) and neighborhood. [87b](section_87b_peak_measurements.R) instead uses peak measurements at the 500 bp center, the two flanks 1–2 kb out and the two flanks 3–12.5 kb out. It reserves opposite adult DNA batches for [adjustment and testing](tables/peak_roles.tsv). All changes are mutant minus control, in percentage points for DNA and log₂ units for relative chromatin signals.

[87c](section_87c_position_predictors.R) specifies the [predictors](tables/transfer_terms.tsv) and [comparisons](tables/transfer_tests.tsv). U is H2AK119ub, A is H3K27ac, O is ATAC, R is RNA and lowercase u and a refer to P12. The activity block at peaks contains A and O. [87d](section_87d_predict_held_peaks.R) leaves out whole groups of chromosomes. Each test score compares squared prediction error to variation in the observed outcome. [87e](section_87e_information_by_band.R) contrasts scores with local versus nonlocal measurements of a given block. All three band levels, sequence, baseline DNA and the other predictor blocks remain in the fit.

| Ridge Q² from keeping this band instead of the other two, after other marks | Core | 1–2 kb | 3–12.5 kb |
| --- | ---: | ---: | ---: |
| Activity, batch 1 | +0.0274 | +0.0201 | +0.0195 |
| Activity, batch 2 | +0.0273 | +0.0204 | +0.0177 |
| H2AK119ub, batch 1 | −0.0010 | −0.0001 | +0.0084 |
| H2AK119ub, batch 2 | −0.0006 | −0.0001 | +0.0087 |

The clearest local H2AK119ub prediction is in the outer band. It has more bases, so the precision differs too. Including the concurrent CAC change reduces the joint outer-DNA gain from all three U measurements from 0.0148 and 0.0142 to about 0.0026 in both batches. The [disjoint-donor comparison](../85_region_review/README.md) helps separate the effect of sharing DNA donors at a different scale.

```r
x <- read.delim("87_activity_precision/tables/transfer_scores.tsv")
subset(x, method=="ridge" & model=="other_marks" &
       position=="same_minus_others",
       select=c(target,block,delta,genome_lo,genome_hi,wins))
p <- readRDS("87_activity_precision/forecasts/ridge_batch1_outer.rds")
head(p[c("ref","chr_n","truth","other_marks_without_U_same",
         "other_marks_without_U_others")])
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/70_87_activity_precision_README.log)

## What can the error correction establish?

[87f](section_87f_measured_and_repeatable.R) shows the [permitted pairs](tables/date_eligibility.tsv) before estimating the [regional covariances](tables/grid_covariance.tsv). For each mark, first remove fixed covariates. The ordinary observed covariance uses every pair of measurements. The repeatable version excludes dates shared even across assays, assuming independent errors between dates. The RNA-pair sensitivity permits two different RNA pairs on the same date. [87g](section_87g_estimate_covariances.R) repeats the projection on each chromosome deletion, preserving partial slopes, correlations and the increment in residual R². [87h](section_87h_uncertainty.R) gives a genomic interval only when all 19 omissions are valid. Date ranges, where available, are a separate diagnostic.

- The basic regional model estimates [repeatable fractions](tables/activity_variances.tsv) of 0.93 for U, 0.56 for A, 0.28 for O and 0.68 for R. Together with their cross-products the proposed predictor covariance implies a negative variance for a weighted combination. Its smallest **predictor** eigenvalue is −0.094. Seven of twelve regional specifications fail the full correction. All six primary peak specifications pass. [Validity by outcome](tables/correction_support.tsv) · [All results](tables/activity_summary.tsv).
- The extended adjustment changes the question. With PC1, additional marks and early RNA included, the regional U partial correlation with total modified CG changes from +0.200 to +0.114 after the repeat correction. Adding concurrent CAC leaves +0.017 [−0.030, +0.065]. A close fit does not identify an error-free measure of activity.

[87i](section_87i_ATAC_libraries.R) inspects the [ten individual ATAC libraries](tables/ATAC_samples.tsv) within each genotype and date. [87j](section_87j_within_date_noise.R) subtracts error estimated within dates and also explores [21 interpolation steps](tables/activity_path.tsv). This does not repair the basic regional model. The [failure table](tables/activity_failure.tsv) shows what happens when each term is removed. The smallest eigenvector may be multiplied by −1 without changing its direction.

[87k](section_87k_compare_positions.R) shows a second reason for caution. A one-unit full-peak U increase is associated with a **core minus outer** slope of −1.25 [−1.81, −0.70] points after the cross-date correction. Adding acetylation and accessibility measurements in each individual band gives +0.32 [−0.24, +0.89]. [Comparable U estimates](tables/local_U.tsv) · [All specifications](tables/activity_bands_summary.tsv). The [original decision record](../../investigations/discordance/precision_plan.md) makes clear that the local analysis followed the earlier whole-peak result. The first ATAC and row-index failures are in the [verification record](../verification/external/README.md#activity-and-precision).

## Execution

Run from `research/R`. Required earlier measurements are [80e with ordered logs and 80f–g](../80_discordance/README.md), [81d–e](../81_joint_sites/README.md), [34b](../34_regional/section_34b_normalize.R) and [RNA sample records](../10_rna/README.md). Run a and b, then c → d → e for the position comparison. For covariance run f → g → h, then i → j → k. Section i can run separately after a and b. Use EC2 for tree refits and the larger projections. The scripts use the [numerical environment](../documentation/execution.md) for vector logs, single precision and the histogram boosting estimator. With saved tables, h, k and the examples above can run on a Mac. [Methods](../../investigations/discordance/reproduce.md#joint-precision-and-spatial-tests) · [Evidence](../verification/external/README.md#activity-and-precision).
