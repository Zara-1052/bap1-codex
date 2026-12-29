# 77 · Which developmental history best separates the spatial changes?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/77_matched_histories/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the figure](figures/history.pdf). Its horizontal axis compares two sets of sites. First calculate mutant minus control in 5hmCG at the center, then subtract that difference in the flanks. Finally subtract the early-site result from the late-site result. All changes are in percentage points.

| Region definition | Tet triple knockout, Purkinje cells | Bap1 mutant, cerebellum |
| --- | ---: | ---: |
| Purkinje ATAC, P0 to P56 | +3.05 | +0.20 |
| Frank H3K27ac, P7 to P60 | −0.25 | +4.30 |
| Granule H3K27ac, P10 to P20 | +0.41 | +2.28 |

This is a balanced R1 comparison with Q20. The two experiments distinguish different regional histories. Differences in tissue, age, processing and mutation prevent a direct estimate of TET activity in the Bap1 samples. The small Bap1 dots show four sex-and-batch contrasts. The two TKO symbols use the same knockout against different controls.

## One distribution across both windows and classes

[74d](../74_tet_reads/section_74d_balance_channels.R) let each window have its own distribution of P7 modification and local CpG density. [77b](section_77b_two_histories.R) imposes the same distribution on both histories and both windows. The six assays give 24 cells per stratum. Gene comparisons have twelve. A stratum must contribute to every cell. The [common weight](shared_weights.R) is proportional to the reciprocal of the sum of reciprocal counts. R1 in the first row of the figure has 40 supported strata, with a minimum effective count of 25,727.

Look at [cell counts · plain TSV](../reading/tables/77_matched_histories/tables/history_support.tsv), [weights · EC2 preview](../index.html#file/77_matched_histories/tables/pc_weights.tsv.gz), [eligibility](tables/eligibility.tsv) and [all comparisons · EC2 preview](../index.html#file/77_matched_histories/tables/history_balance.tsv.gz). The column `late` denotes the first group even for gene comparisons. `correction = p7` also subtracts the expected P7 value at each observation. The reported contrasts above use `none`. The more selective Frank-early/PC-late versus Frank-late/PC-early comparison has only about 232 effective R1 observations in the smallest cell. Its estimate of −0.31 has a genomic interval from −13.99 to +14.09. Those discordant sites give little resolution.

## Add lab measurements and change the read policy

[77a](section_77a_reference_support.R) builds [lab totals · EC2 preview](../index.html#file/77_matched_histories/tables/history_primary_bins.rds) from [01b measurements](../index.html#dir/01_measurements/sites), [P7 strand values](../index.html#dir/70_purkinje/grid) and [74a region membership](../74_tet_reads/section_74a_target_dyads.R). At chr1 position 3,121,586 the two orientations enter bins 0 and 8. Each carries half of the same laboratory value. Compare [four such examples](tables/example_strata.tsv) with the [counts at each interval class](tables/dyad_mass.tsv).

[77c](section_77c_compare_experiments.R) requires laboratory observations too, with the PC counts setting the common stratum mass. The [effective dyad counts](tables/history_primary_support.tsv) are approximate because the same dyad can contribute fractions to two bins. [The four adult lab differences](lab_contrasts.R) use matched sex and batch. The t interval over those pairs has three degrees of freedom. The chromosome intervals in both studies describe genomic sampling at fixed libraries.

```r
source("77_matched_histories/lab_contrasts.R")
z <- readRDS("77_matched_histories/tables/assay_example.rds")
spatial_difference(history_change(z$pc,"mean")$h)[1, ]
pool_differences(z$lab$h)$paired
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/59_77_matched_histories_README.log)

[77d](section_77d_history_specificity.R) goes beyond the [first six comparisons](tables/initial_effects.tsv) to compare definitions within the same draws. In the [Q20 table](tables/history_primary_effects.tsv), Purkinje ATAC minus the granule H3K27ac definition is +2.64 (0.39 to 4.97) for TKO and −2.08 (−2.38 to −1.82) for Bap1. The difference between Purkinje ATAC and Frank has a wider TKO interval crossing zero. Read the separate [quality results](tables/history_alternate_effects.tsv). Under the three alternative TKO-only quality policies the Purkinje ATAC estimate ranges from +3.12 to +3.24. The WT reference stays at Q20. Its weights can change as TKO coverage changes.

[77e](section_77e_history_figure.R) saves the [means](tables/history_plot.tsv) and [individual comparisons](tables/history_points.tsv). [77f](section_77f_overlap_checks.R) compares [432 history results](tables/joint_check.tsv), [414 same-support estimates](tables/quality_check.tsv), [20 earlier plotted contrasts](tables/figure_check.tsv) and [control orientation](tables/control_orientation.tsv) across the preceding chapters.

## Run order

Use `research/R`. The full [read protocol](../../investigations/tet_reference/reproduce.md) begins in [69](../69_strand_index/README.md). The earlier driver ran stages for 73f, 74, 75 and 76 as input libraries became available. For the R project, the [execution notes](../documentation/execution.md) and chapter dependencies take precedence. Section a uses the supplied TKO rescan matrices on EC2. Sections b and c use [74b sums](../index.html#dir/74_tet_reads/sums) and [72a draws · EC2 preview](../index.html#file/72_tet_changes/tables/chromosome_draws.rds). With those saved files, b and a can be inspected independently, c requires a, and d requires a and c. Section e needs only d. Section f also uses the saved earlier tables in its header. See [the original study](../../investigations/tet_reference/balance.md) and [the numerical checks](../verification/external/README.md#tet-history-comparisons).
