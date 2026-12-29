# 56mx · How much could cell composition explain?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/56_mixtures/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The exploratory [four-mouse pilot](../56_pilot/README.md) raised a concern. Different proportions of mature cells might change the measured association between sequence and strand preference. A second test asks whether the same explanation can accommodate a much larger contrast between two groups of DNA regions. The two questions use different denominators.

## A bound for the pilot slope

Open [01](section_56mx01_strand_profiles.R) at the example for granule cells. Each fraction pools reads in one cell class on one side of a CpG. A measurable gap requires both sides and support in four independent normal WGBS mice. The cells come from [60a–e](../60_composition/README.md). [56e](../56_direction/section_56e_atlas_strands.R) keeps the two strands separate. [56h](../56_direction/section_56h_assemble_assays.R) supplies WGBS and the lab DNA values. The unit for the regression is a CpG, with more covered positions in some cell classes than others.

[02](section_56mx02_class_differences.R) compares classes on their own positions and on common positions. The estimated slope for Purkinje cells is 0.34 points per SD on their own sites and 0.31 on sites shared with granule cells. For granule cells the corresponding values are 5.71 and 5.78. [Per-screen observations · EC2 preview](../index.html#file/56_mixtures/tables/atlas_profiles.tsv.gz) retain the full number of positions in `n`. [Coverage · plain TSV](../reading/tables/56_mixtures/tables/profile_coverage.tsv) distinguishes the available sites after chromosome deletion.

[03](section_56mx03_reference_ranges.R) asks how far the observed classes span. [The local class range · plain TSV](../reading/tables/56_mixtures/tables/mixture_limits.tsv) at normal gains is 5.78 points per SD. [04](section_56mx04_compatible_mixtures.R) divides the magnitude of the paired-normal pilot slope, 1.54, by that span. To explain it with the measured profiles, at least **26.6% of the DNA weight** would have to move between classes. Permitting a discrepancy of one point per score SD lowers the bound to 9.3%. These are required shifts under stated assumptions. We have no direct cell proportions here.

The optimization fits one change of weights to multiple targets. The weights gained must equal the weights lost. Allowing arbitrary exchanges, the local pilot slope and both gain and loss means can all be fitted with a shift of 36.1%. Including all six level targets would require more than the entire available mass. In [the bounds table · plain TSV](../reading/tables/56_mixtures/tables/mixture_bounds.tsv), an absent minimum means that even the uncapped problem has no solution. A finite minimum above one also rules out two actual mixtures. [Class changes · plain TSV](../reading/tables/56_mixtures/tables/mixture_solutions.tsv) · [Predictions and tolerances · plain TSV](../reading/tables/56_mixtures/tables/mixture_residuals.tsv) · [Effects of removing historical text rounding](tables/precision_effects.tsv)

Run 01 after the paired measurements and 45a, then 02 or 03. Section 03 also requires [56pi04](../56_pilot/section_56pi04_paired_response.R). Section 04 uses HiGHS through the existing SciPy environment with its objectives and constraints defined in R. The saved inputs to 02–04 are portable. [Original account](../../investigations/direction/mixture.md) · [Comparisons](../verification/external/56mx0102.tsv)

## A different test for total modification

At normal gains, separate two chromatin responses in [05](section_56mx05_marked_windows.R). Require at least ten pooled fragments and log₂ changes above 0.5 for both H3K4me3 and RING1B, or below −0.5 for H3K27ac. These classifications use mutant as well as control chromatin. The primary disjoint comparison removes [121 windows from both groups](tables/marker_selections.tsv) on the first screen. The [earlier exploratory version](../../investigations/acquisition/predictions.md) allowed overlap and weighted by dyads before the common-coverage comparison was recorded.

- [06](section_56mx06_common_cpgs.R) averages all observed calls in one class at each dyad. At chr1 window 67, only three of six CpGs are observed across all seven higher-coverage classes. Look at the example there before comparing [21 support definitions](tables/window_support.tsv). The `window` profiles require covered positions in the same window, which may differ between classes. The `shared` profiles require identical CpGs. The `he7`, `he79` and `nano` calibrations compare each covered position with an external estimate and add back the mean of all supported reference sites in that window.
- [07](section_56mx07_which_windows.R) keeps the [actual window selections · EC2 preview](../index.html#file/56_mixtures/tables/amount_sets.rds), [arm coverage · plain TSV](../reading/tables/56_mixtures/tables/mature_sizes.tsv), [nine sparse exclusions · plain TSV](../reading/tables/56_mixtures/tables/mature_skipped.tsv) and [weighted chromosome contributions · EC2 preview](../index.html#file/56_mixtures/tables/mature_chrom.tsv.gz). A `shared` design allows overlapping chromatin labels and a `separate` design makes them disjoint. These are different questions from sharing positions across cell classes.
- [08](section_56mx08_chromosome_resampling.R) subtracts the H3K27ac-loss arm from the H3K4me3 and RING1B arm. The largest change a fixed mixture can produce is the difference between the extreme reference-class contrasts. Each of [5,000 draws · EC2 preview](../index.html#file/56_mixtures/tables/primary_draws.tsv.gz) resamples 19 chromosomes and recomputes those extrema. The resulting intervals condition on the measured cells, DNA pools and regions.

| Reference comparison on disjoint windows | Minimum windows in the two groups | Excess over the reference span in points [95% interval] |
| --- | --- | --- |
| Same CpGs in seven classes | 2,926 and 6,682 | 10.22 [8.53, 11.80] |
| Same CpGs in twelve classes | 357 and 702 | 8.91 [1.67, 9.87] |
| Same windows in twelve classes | 1,337 and 2,895 | 8.28 [5.51, 10.89] |
| Twelve classes plus the external assays and P12, same CpGs | 308 and 584 | 5.29 [−2.00, 8.07] |

For seven classes the adult genotype contrast has magnitude 17.25 points. The granule and Purkinje contrasts are the two extremes, separated by 7.03. No exchange of those seven fixed profiles can explain the full shift. The twelve-class comparison with additional assays remains inconclusive. A missing cell type or a change in the measured profile within a class could change this bound.

[Both arm estimates · plain TSV](../reading/tables/56_mixtures/tables/mature_observed.tsv) · [Genotype and developmental contrasts · plain TSV](../reading/tables/56_mixtures/tables/mature_contrasts.tsv) · [All ranges, extreme classes and excesses · plain TSV](../reading/tables/56_mixtures/tables/mature_limits.tsv)

[09](section_56mx09_merged_strands.R) uses the [independently assembled 60e counts](../60_composition/section_60e_pool_nuclei.R). [The grouped means](tables/independent_levels.tsv) agree for all five sensitivity profiles. [10](section_56mx10_pilot_amounts.R) restricts to positions measured in both pilot mice. [11](section_56mx11_pilot_contrasts.R) then recovers the same direction in [both male pairs](tables/mature_pilot.tsv).

| Group contrast, points | 3391 − 3139 | 3201 − 3200 |
| --- | ---: | ---: |
| WGBS | −16.74 [−18.64, −14.84] | −10.14 [−13.78, −6.49] |
| Adult evoC on the same positions | −17.23 | −15.12 |

These same pilot animals also contributed to the adult evoC pools. Interpret this comparison as two chemistries with shared donors. [Five-point threshold counts · plain TSV](../reading/tables/56_mixtures/tables/mature_pilot_splits.tsv) and [the missing groups](tables/pilot_unavailable.tsv) remain available.

Run 05 after [45l](../45_acquisition/section_45l_panel.R), 56e and 56h. Then run 06 → 07 → 08 → 09. The second route is 05 → 10 → 11. The EC2 build requires several GB of RAM for the grids and NumPy for the bootstrap generator. On a laptop start at 08 using `amount_sets.rds` and the 45a roster or at 11 using only the saved split table. A coverage change to 06 also affects 09. A change in which pilot reads count begins at 10. [Checks and run logs](../verification/external/README.md#mature-cell-mixtures)
