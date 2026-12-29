# 76 · What changes the apparent Tet knockout effect?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/76_tet_controls/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open the [control and estimator figure](figures/technical.pdf). Both panels require the same CpGs in six raw assays, the four published PC profiles and the 16 lab pools. The data come from **one TKO assay pair and two WT pairs**. A difference relative to a single control can reflect technical or biological variation in that control.

## Change one estimate at fixed positions

[76a](section_76a_early_islands.R) supplies [the anchors · EC2 preview](../index.html#file/76_tet_controls/tables/anchors.tsv.gz) and [candidate bodies · EC2 preview](../index.html#file/76_tet_controls/tables/bodies.tsv.gz). As a low-modification comparison it screens clean CpG islands at P0 and P7, requiring 20 dyads and mean S at most 10% at each age. Of 14,988 clean islands, 12,618 qualify. Check [the totals and exclusions · EC2 preview](../index.html#file/76_tet_controls/tables/early_screen.tsv.gz). The selection uses neither adult assay. An island can still have a biological response.

[76b](section_76b_technical_sums.R) uses the [75a common counts](../75_shared_regions/section_75a_shared_counts.R). Compare the [six-channel example](tables/technical_example.tsv) with [the formulas](measurement_choices.R). For a measured dyad, C divided by total counts gives M in OxBS and S in BS. Their difference, H, can be negative due to sampling. At a strand the decision to use R1 or R2 precedes any dyad sums. For a strand-restricted comparison all assays and tracks must agree on the measured orientation. Compare [window weighting](window_weights.R) and [counts by chromosome · EC2 preview](../index.html#file/76_tet_controls/tables/technical_by_chrom.tsv.gz).

[76c](section_76c_control_choice.R) gives each measured region equal weight in the main display. Other choices give equal weight to each occurrence of a dyad, or combine all read counts before dividing. The [contrast formulas](technical_effects.R) specify control pooling, clipping and the use of repeated endpoints. In [the full table · EC2 preview](../index.html#file/76_tet_controls/tables/technical.tsv.gz) `n` is the number of dyad occurrences, `regions` the number of genes or anchors, and `blocks` the number of represented autosomes. At a spatial difference `n` is the smaller of the two counts. Intervals resample chromosomes, preserving library identities.

| TKO minus WT 5hmCG, percentage points | Center | Flank | Long active genes |
| --- | ---: | ---: | ---: |
| Signed, WT1 | +2.83 | −1.10 | −1.26 |
| Signed, WT2 | +4.23 | +3.92 | +2.17 |
| Signed, WT reads pooled | +3.53 | +1.15 | +0.41 |
| Set negatives to zero after pooling | +8.45 | +3.97 | +2.64 |
| Deposited tracks | +8.56 | +4.18 | +2.54 |

The center stays positive with either WT. The flank and gene signs reverse. In the pooled comparison, clipping changes the central estimate by +4.92 points and the flank estimate by +2.82. The [decomposition](tables/technical_breakdown.tsv) leaves −0.10 points unexplained in the spatial difference. This similarity cannot establish the original track caller or how WT data were merged. [76d](section_76d_control_figure.R) draws the two panels from the [20 selected rows](tables/technical_plot.tsv).

## Why some pooled values were missing

The earlier summary added chromosomes with zero totals before deciding which columns existed. A column missing in every measured chromosome could then look available. In the [valley example](historical/fill_order_example.tsv), a pooled WT pair already contains all WT counts. Adding a second unmeasured control made the resulting read-weighted contrast undefined. [The historical reconstruction](historical/section_76c2_fill_order.R) keeps [the original missing estimates · EC2 preview](../index.html#file/76_tet_controls/historical/technical.tsv.gz). The earlier four-channel files also used `wt1` to name the comparator even for WT2 and pooled counts. The new table identifies those slots as `ref` and supplies an [assay key](tables/assay_labels.tsv).

Determining applicable columns first restores [48 secondary estimates](historical/restored_estimates.tsv) and 39 chromosome intervals. The other [2,420 missing rows · plain TSV](../reading/tables/76_tet_controls/historical/unavailable_signals.tsv) requested an unavailable measurement, such as repeated endpoints for a mate without those counts. [All 50,036 previously finite results](historical/consequences.tsv), including every existing endpoint, are unchanged. Neither the six-channel display nor the fixed-rate calibration relies on a restored row.

## Are control molecules and Q20 enough to explain the difference?

[76e](section_76e_spike_calibration.R) uses [69e control molecules](../69_strand_index/section_69e_known_controls.R) and supplied WT2 records. It compares [six definitions of retention](tables/spike_rates.tsv), subtracts the unmodified C intercept and inverts the two chemical equations independently per sample. Inspect [coefficients · EC2 preview](../index.html#file/76_tet_controls/tables/response_matrices.rds) and [all recalibrated differences · EC2 preview](../index.html#file/76_tet_controls/tables/spike_sensitivity.tsv.gz). The calibration assumes the synthetic molecules represent endogenous DNA and extends R1 efficiencies to R2. Its intervals hold those coefficients fixed.

The [read-order diagnostic](../73_prefix_comparisons/figures/quality.pdf) motivates [76f](section_76f_quality_support.R) and [76g](section_76g_quality_contrasts.R). In the [R1-preferred spatial comparison](tables/quality_impact.tsv), removing the TKO threshold at the original 4,744 anchors changes H by −0.03 points (−0.17 to +0.13). Allowing new dyads gives 4,988 anchors and +2.92 points versus +2.12 at the original coverage. Requiring all alternatives to cover the same dyads leaves 4,146 anchors. Their four estimates range from +2.07 to +2.13. Compare [all supports · EC2 preview](../index.html#file/76_tet_controls/tables/quality_support.tsv.gz) with the [read rules](quality_sites.R). These comparisons change only the two TKO channels.

## Execution

Use `research/R`. Run 76a → b → c → d. Section e uses b, 69e and the WT2 control records. The historical c2 depends on c and is needed only to audit the error. Section f uses 76a, 75a, the original rescan grids and reference measurements. Section g needs f. Rebuilding a, b, e or f is simplest on EC2. With saved inputs c, d and g run on a laptop. See [the verification record](../verification/external/README.md#tet-estimation-and-quality), [control methods](../../investigations/tet_reference/chemistry.md) and [the original comparison](../../investigations/tet_reference/full.md).
