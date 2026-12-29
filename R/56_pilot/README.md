# 56pi · Does the four-mouse pilot support a change in sequence preference?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/56_pilot/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [direction study](../56_direction/README.md) showed why measuring both strands can reveal something that total modification misses. The next observation was exploratory. Four male WGBS pilot mice also occur in the adult EM-seq and evoC pools. The two pilot pairs are small and unevenly covered. They motivated the [subsequent prediction](../../investigations/direction/predictions.md) and the [adult EM comparison](../57_em/README.md).

## One mouse at a time

[56pi01](section_56pi01_pilot_grid.R) starts from the [53g population](../53_sequence/section_53g_populations.R) and the [56d strand counts](../56_direction/section_56d_paired_bismark.R). Among 11,838,557 eligible CpGs, 9,286,181 have at least one pilot observation. Requiring both strands in one animal leaves 546,820 and 300,675 sites in the controls, 34,662 and 620,606 in the mutants. [Coverage](tables/coverage.tsv) and [mouse identities](tables/pilot_donors.tsv) show why an analysis using one measurement per mouse cannot simply pool all counts.

In [56pi02](section_56pi02_measure_mice.R), mouse 3139 on chr19 at position 3,142,475 has a forward call of 100% and no reverse call. An independently measured dyad mean of 92.31% gives a gap estimate of 2 × (100 − 92.31) = 15.38 points. Substituting a fixed 50% mean would give 100 points. If both strands are available the reference cancels.

```r
source("56_pilot/pilot_moments.R")
d <- pilot_chromosome("chr19")
i <- which(d$sites$pos==3142475)
d$pilot[i, "ctrl_3139", , ]
m <- pilot_response(d, 1L, normal_reference(d))
m$response[i, c("pilot_T", "control_T", "pilot", "single_raw", "single_adj7")]
sapply(m$eligible, function(x) x[i])
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/28_56_pilot_README.log)

[56pi03](section_56pi03_fit_slopes.R) sums chromosome cross-products and estimates average differences, marginal and jointly adjusted coefficients. [The fit index](tables/fit_index.tsv) lists the six coverage rules across 20 groups. [Small and missing comparisons](tables/pilot_limits.tsv) report support after chromosome deletion. Under 30 observations in any mouse, the joint fit is suppressed. A direct difference can still be shown if some observations remain under each omission.

[56pi04](section_56pi04_paired_response.R) subtracts the control within each batch. Adult batch 2 sets the screen when batch 1 supplies the pilot comparison, and vice versa. Rotate the two P12 selections within each pair. Each estimate below refers to the A coefficient in normal gains, in percentage points per single-orientation score SD.

| Eligible observations | 3391 − 3139 | 3201 − 3200 | Average [95% chromosome interval] |
| --- | ---: | ---: | ---: |
| Both strands in that pilot animal | −1.873 | −1.712 | −1.793 [−2.908, −0.678] |
| Both strands and external WGBS | −2.029 | −1.046 | −1.538 [−2.659, −0.417] |
| At least one strand with external reference support | −1.766 | −1.150 | −1.458 [−1.780, −1.136] |
| Both strands in both pilot animals of that batch | +0.029 | −2.843 | −1.407 [−8.501, +5.687] |

The shared-pair analysis has as few as 49 usable CpGs in batch 2. Single-strand adjustment uses the same-genotype evoC measurement in a separate batch and requires an assumption about its accuracy. Chromosome intervals hold the mice and selections fixed. [All mouse measurements · EC2 preview](../index.html#file/56_pilot/tables/pilot_mice.tsv.gz) · [Paired estimates · EC2 preview](../index.html#file/56_pilot/tables/pilot_genotypes.tsv.gz) · [Group estimates · EC2 preview](../index.html#file/56_pilot/tables/pilot_effects.tsv.gz)

The earlier reporting code expected two additional thresholds in the pilot. [The 14 missing comparisons](historical/unavailable_thresholds.tsv) explain the terminal check. [All 40 common definitions](tables/common_terms.tsv) agree. The separate [P20 end convention](../53_sequence/section_53j2_gene_ends.R) changed [some window assignments](tables/end_support.tsv). The [alternative estimates · EC2 preview](../index.html#file/56_pilot/tables/restored/end_effects.tsv.gz) and [pair differences · EC2 preview](../index.html#file/56_pilot/tables/restored/end_genotypes.tsv.gz) show the changes. Neither gene-end convention enters the normal gain selection.

Run from `research/R` in numerical order. The full grid uses large EC2 inputs through [01](../01_measurements/README.md) and [53](../53_sequence/README.md). Starting at 02 needs the saved chromosome objects and sequence scores. Individual fits and the last tables are portable. [Verification](../verification/external/README.md#four-mouse-pilot) covers the selections, expressions and intervals.

## What if the mice covered different strands?

Open [the four panels](figures/pilot.pdf) beside [56pi11](section_56pi11_pilot_figure.R). A shows each animal. Its line is the range across the two P12 selections. The intervals in B–D come from dropping whole chromosomes. The [mouse table](figures/figure_pilot_samples.tsv) and [source rows](figures/figure_pilot_sources.tsv) suffice to redraw the points.

[56pi05](section_56pi05_shared_strands.R) now starts from [56h](../56_direction/section_56h_assemble_assays.R). It asks how often control and mutant covered the **same strand**. Of the 1,019,291 dyads in any normal gain or loss window, 114,455 had a common side in pair 1, and 24,314 in pair 2. Requiring both common sides leaves 2,290 and 69. With one shared side, subtract the other batch's difference in dyad means from the measured genotype difference, double it and give the reverse side a negative sign. For a control with 50% forward calls and a mutant with none, a +2.44 point change in mean predicts a residual of 2 × (−50 − 2.44) = −104.88 points. This is a change in a strand difference, so the range can exceed 100.

[56pi06](section_56pi06_coverage_controls.R) tests whether a coverage pattern alone could generate a slope. On normal gains, the shared-side estimate is **−1.97** [−2.66, −1.27] with this adjustment and −1.33 [−2.02, −0.65] without it. Applying the two masks separately to the same external normal profiles gives +0.02 and +0.03 at seven and 79 weeks. Where both external assays have data, the observed pilot value is −1.88. A fixed strand odds ratio from younger WGBS or from nanopore predicts −0.01 and −0.08 respectively. Those predictions depend on noisy reference levels. [All slopes · EC2 preview](../index.html#file/56_pilot/tables/pilot_shared_effects.tsv.gz) · [Eligibility and omissions](tables/pilot_shared_support.tsv) · [Odds calculation and transfers](shared_sides.R)

The column names follow the original report. In the transferred rows, `pilot` uses the other age as the level, `naive` uses 50%, `level_removed` uses the mean of the two other-batch genotype levels, and `pseudo7` and `pseudo79` are the errors of the first and third estimates. In the same-side rows, `level_removed` is the unadjusted minus adjusted effect. The two pseudo-columns then reverse the direction of the age difference.

## Which side carried a modified call?

In [56pi07](section_56pi07_allocate_reads.R), among 19,874 one-call-per-side observations in mouse 3139 under screen 12, 2,944 are modified on the forward side only and 2,911 on the reverse only. At greater depth multiply the two fractions for independent draws, then sum these weights within each written word. The change in the slope for this direction, in log₂ odds per score SD, is −0.168 [−0.284, −0.051] and −0.186 [−0.309, −0.064] with exactly one call per side. [56pi08](section_56pi08_which_side_changes.R) separates how often the calls disagree from which side carries the modified call. At aligned preferences in pair 1, screen 12, the −1.65 point gap change is +0.16 from frequency and −1.81 from orientation. These are contributions to a product, without causal attribution.

[Estimates · plain TSV](../reading/tables/56_pilot/tables/pilot_allocation.tsv) · [Split terms · plain TSV](../reading/tables/56_pilot/tables/pilot_allocation_by_split.tsv) · [20 unsupported exact-word comparisons](tables/pilot_allocation_issues.tsv) · [Where the comparison failed](tables/missing_motifs.tsv)

## How local is the sequence signal?

[56pi09](section_56pi09_nearby_words.R) moves the six flanking bases between 8 and 200 bases away without allowing overlap. [56pi10](section_56pi10_local_controls.R) fits the central score with one new pair of adjustment terms at a time. [All 18 displacements · EC2 preview](../index.html#file/56_pilot/tables/offsets.tsv.gz) keep the same CpGs. The original +21 estimate of −0.58 for the shifted term is the most negative of the 18 pilot controls on gains. Their mean is −0.013 and none has magnitude as large as the average central estimate of −1.79. [Control comparisons](tables/offset_controls.tsv) give a difference of −1.78 [−2.89, −0.67]. The displacements share the same CpGs, so the rank among these controls does not give a randomization probability.

Run 05 → 06 and 07 → 08 after [56h](../56_direction/section_56h_assemble_assays.R) and [56g](../56_direction/section_56g_flank_partition.R). The synthetic inversion in 05 uses the existing PCG64 generator. Run 09 → 10 with mm10 BSgenome and 04 complete. Run 11 on any computer with the saved tables from 04 and 06 plus the plotting packages. The 18-control comparison followed the [initial pilot figure](../../logs/direction_pilot_final.log). [Study chronology](../../investigations/direction/predictions.md) · [Original methods](../../investigations/direction/reproduce.md)

## Why did the independent WGBS review give larger coefficients?

The [review](../56_strand_audit/README.md) standardizes the strand difference itself and initially combines the two P12 screens before fitting. See [56sa13](../56_strand_audit/section_56sa13_reconcile_units.R) for the [16 reconciled estimates](../56_strand_audit/tables/same_units_full.tsv). Its strictly single-strand test uses a different subset from either shared-strand test here.
