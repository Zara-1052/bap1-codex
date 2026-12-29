# 87u · Can flattening explain the adult acetylation difference?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/87_activity_limits/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[87t](../87_activity_history/README.md) shows that the two Frank classes move closer together at both ages. At the independently defined atlas sites, the Zhao later group instead pulls farther ahead in adults. Does this require anything beyond compressing the normal signal?

![Reference history, control limits, changes and weak sites](figures/history.png)

**Both groups lose H3K27ac share.** Later sites lose less. In adults the [class changes](tables/amounts.tsv) are −0.252 and −0.527 log₂ for later and earlier sites. The high-to-low difference increases by +0.275. In the same windows H2AK119ub shares increase by +0.340 and +0.364. The small difference, −0.024 [−0.043, −0.004], is not zero. Neither mark gives an absolute per-nucleus amount.

## What would a common response allow?

Open [87u02](section_87u02_one_control.R) and inspect [one control](tables/control_curve.tsv). At each distinct count sum the high and low site weights. Let a stronger site retain the same or a smaller proportion of signal, and never let it become weaker than a site it originally outranked. The transformed ratio between adjacent positive counts can range from one to the original ratio. Ties stay tied. A zero count may map anywhere between zero and the first positive output. This includes constant background and power compression. Separate choices are allowed at each step and in each control.

[The recurrence](curve_limits.R) finds the maximum high-to-low ratio by working backward. For a trial ratio `t`, the coefficient of a count is its high weight minus `t` times its low weight. A positive cumulative coefficient favors the largest allowed step. Otherwise use a flat step. Update `t` to the achieved ratio. Reverse the weights for the minimum. The [linear program](tables/history_check_lp.tsv) checks these limits under a different normalization.

[87u03](section_87u03_adult_limit.R) applies this to every [individual library](tables/history_libraries.tsv). The highest adult control limit is **0.260** and the smallest mutant ratio is **0.372**. The difference of means beyond the limits is +0.270 [0.219, 0.320 by library] or [0.187, 0.352 by chromosome]. P12 gives only +0.037 [−0.041, 0.115 by chromosome]. [87u04](section_87u04_pool_or_omit.R) separates [pooled-read and equal-library results](tables/history_pooled.tsv) from [whole-chromosome omissions](tables/history_genomic.tsv). [87u05](section_87u05_amounts.R) shows the numerator and denominator separately. [87u13](section_87u13_label_exchanges.R) rebuilds the adult ratio and independent upper interval. Just two of the [72 within-date assignments](tables/assignments.tsv) are as extreme in absolute value for the ordinary contrast. That diagnostic does not account for the exploratory search.

These limits apply to measured controls. An unobserved cell mixture, sequencing noise or group-specific recovery can move sites out of order. The observations cannot establish which cells changed, the action of Bap1 within a single cell type or a privileged developmental week.

## How much does starting activity predict?

[87u06](section_87u06_disjoint_ranks.R) ranks the sites on control libraries from other dates. [87u07](section_87u07_decile_changes.R) averages the held measurements, centers the log₂ changes across usable deciles, then gives dates equal weight in the plot. Compare [library measurements · EC2 preview](../index.html#file/87_activity_limits/tables/decile_libraries.tsv.gz), [decile responses](tables/deciles.tsv), [between-age slopes](tables/common_slope.tsv), [three tail choices](tables/rank_contrasts.tsv) and [library-weighted intervals](tables/rank_library_intervals.tsv). The ubiquitin comparisons reuse samples. [The failed original run](../verification/external/iterations/87u/releases2/curves_first.log) used `lo` and `hi` for both rank numbers and uncertainty limits. The 130 library intervals now keep four separately named columns.

![Held-out decile profiles](figures/curves.png)

[87u08](section_87u08_transfer.R) fits [curves](transfer_fit.R) away from the test sites. The common exponent is 0.924 at 61,044 training sites more than 2 kb away. Its [adult Zhao prediction](tables/transfer_summary.tsv) is −0.009 versus +0.275 observed. The two Frank peak predictions have the observed signs but smaller magnitudes. The 100 kb sensitivity retains 16,243 sites. These are new sites in the same samples. Inspect [each fit](tables/training.tsv) and [prediction](tables/transfer.tsv). A fitted parameter of exactly one just rescales the control. Its true ratio change is zero. [The recorded last-bit differences](../verification/external/87u08_identities.tsv) do not indicate a direction.

## Where does the conclusion change?

| Check | Calculation and result |
| --- | --- |
| Starting activity and normal cell preference | [87u09](section_87u09_accessibility.R) · [Adult fifths](tables/quintiles.tsv) give −0.091, +0.085, +0.308, +0.291 and +0.355. Every split reverses sign at the weakest fifth. Requiring a mature granule accessibility preference above two in both sexes keeps +0.273 but changes [support](tables/specificity.tsv) and [balance](tables/specificity_balance.tsv). |
| Depth and flanks | [87u10](section_87u10_thinning.R) · [All marginal draws · plain TSV](../reading/tables/87_activity_limits/tables/thinning.tsv) and [ranges](tables/thinning_ranges.tsv). The 64 quarter-depth adult Zhao gaps stay between +0.254 and +0.286. Compare [site clipping](tables/flank_subtraction.tsv) with [aggregate subtraction](tables/context.tsv). |
| Neighborhood | [87u11](section_87u11_nearby_sites.R) · [Both grids](tables/geography.tsv) equalize group weights in shared tiles. Adult gaps at 100 kb are +0.160 and +0.159. The separate within-tile fraction changes by +2.38 points at the unshifted origin. Smaller grids reduce the included population. |
| Independent controls and normal replicates | [87u12](section_87u12_control_splits.R) · [Control splits](tables/held_controls.tsv) retain +0.142 to +0.232 adult H3K27ac differences. The four comparisons overlap. [Single reference pairs](tables/age_reference.tsv) retain differences in withheld Frank change even after balancing the ranking libraries. |

## Running and redrawing

Start in `research/R`. [87u01](section_87u01_reference_ages.R) checks the GEO release on EC2 and [records the ages](tables/zhao_reference.tsv). The rest starts at the [87t02 matrix · EC2 preview](../index.html#file/87_activity_history/tables/matrix.rds), [sample table](../87_activity_history/tables/libraries.tsv) and [87t06 groups](../87_activity_history/section_87t06_reference_groups.R). The reference sensitivities also use [37s1](../37_nuclear/section_37s1_cell_state.R) and [37u2](../37_nuclear/section_37u2_separate_replicates.R). Use the numbered order with the [documented R and Python environments](../documentation/execution.md). NumPy supplies random draws and SciPy supplies HiGHS and bounded scalar minimization. The transformations and objectives are in R.

On a Mac with the R packages, [87u14](section_87u14_figure_values.R) rebuilds the plotted data from 03, 05, 07 and 09. Or use just the `figures` tables for [87u15](section_87u15_history_figure.R) and [87u16](section_87u16_decile_figure.R).

```sh
Rscript 87_activity_limits/section_87u15_history_figure.R
Rscript 87_activity_limits/section_87u16_decile_figure.R
```

Open [history](figures/history.pdf) and [deciles](figures/curves.pdf). The [first history](figures/history_first.pdf) used equal spacing for P10, P14 and P20. The [first deciles](figures/curves_first.pdf) clipped the 12 August 2024 adult top decile at −0.72 instead of showing −0.766. [Revised history](figures/history_second.pdf) and [revised curves](figures/curves_second.pdf) correct those two display choices. The final history emphasizes the reversal in weak sites.

[Initial design](../../reviews/synthesis_activity/decision.md) · [Later sensitivity plan](../../reviews/synthesis_activity/sensitivity.md) · [Subsequent regional plan](../../reviews/synthesis_activity/geography.md) · [Methods](../../reviews/synthesis_activity/methods.md) · [Agreement and failures](../verification/external/README.md#limits-on-flattening)
