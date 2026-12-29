# 55pr · What can four adult DNA pairs establish?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/55_pool_review/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[See all whole-pool exchanges](figures/label_exchanges.pdf). The recorded labels produce a −13.22 percentage point difference in adult genotype effects between two disjoint sets of normal gain windows. Reversing all four adult pairs gives **+14.45 points**. Of the sixteen possibilities, one is at least as negative as the observation and two are at least as large in absolute value.

The observed direction is consistent in [all four adult pairs](tables/physical_pairs.tsv). Four comparisons give a coarse reference distribution. This exercise assumes that entire DNA profiles are exchangeable within each pair under a sharp null. It cannot establish random allocation of genotypes or a causal contribution from any individual chromatin mark. The separate [genomic interval](../55_regulatory/README.md) holds these preparations fixed.

## Follow an exchange

The four digits in [each label](tables/assignments.tsv) follow F1, F2, M1, M2. The digit 1 swaps which whole DNA pool is treated as control within that sex and batch, or P12 suffix. The recorded labels are 0000. Chromatin stays fixed. A new control can change which windows qualify as normal gains, which measurements calibrate expected levels and which comparison is evaluated. The rules are described in [the original review](../../reviews/final/dna.md).

1. [55pr01](section_55pr01_screen_universe.R) joins the [sample order and animals](tables/sample_order.tsv), [45a](../45_acquisition/section_45a_windows.R), [45f](../45_acquisition/section_45f_annotate.R) and [45h](../45_acquisition/section_45h_signal_profiles.R). The 1,478,795 eligible windows precede the gain screen. KR requires higher H3K4me3 and RING1B. Ac requires lower H3K27ac. Windows with both labels or neither can train the calibration but cannot enter either final arm.
2. [55pr02](section_55pr02_binned_contrasts.R) exchanges labels at both ages. Check the [example · plain TSV](../reading/tables/55_pool_review/tables/example_bins.tsv) to see how the lower arm count determines weight in each bin. [All 256 choices](tables/binned_assignments.tsv) give 32 absolute interactions at least as large as the observed −12.55 points. This tests exchangeability at both ages. It cannot test equality of two nonzero genotype effects.
3. [55pr03](section_55pr03_refit_discovery.R) keeps P12 fixed for the adult-only exercise. Each new discovery screen selects a fresh population, then [a ridge fit](calibrated_labels.R) predicts twelve columns using other chromosomes. [Inspect the first fold](tables/example_fold.tsv). For each tested sex, the unused sex supplies separate calibration targets.
4. [55pr04](section_55pr04_calibrated_contrasts.R) applies [overlap weighting](../shared/stratified_overlap.R) in each predicted chemical stratum. [All 64 fits](tables/calibration_quality.tsv) retain membership, weight and balance diagnostics. The [individual comparisons · plain TSV](../reading/tables/55_pool_review/tables/calibrated_swaps.tsv) show why equal weights over screens do not imply independent replication.
5. [55pr05](section_55pr05_all_assignments.R) subtracts the adult Ac effect from the KR effect after combining the screens. [Rank counts](tables/calibrated_extremes.tsv) include the observed assignment. The [four-pair interval](tables/physical_interval.tsv) additionally assumes the comparisons are draws from a common population. [55pr06](section_55pr06_assignment_figure.R) plots the [adult effects](figures/adult_positions.tsv) and [two-age interactions](figures/two_age_positions.tsv).

## Execution

Use the commands in section headers from `research/R`. Rebuild the full grid on EC2. From 01 the binned calculation (02) and the calibrated calculation (03–04) can run independently. On the Mac run 05 and 06 from the two saved swap tables, retaining the initial zeros in the digit strings. See [the verification chapter](../verification/external/README.md#pool-reassignment) for input and model comparisons.
