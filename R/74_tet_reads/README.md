# 74 · Do the same cytosines support a TKO response?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/74_tet_reads/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Chapter 73](../73_prefix_comparisons/README.md) showed that the apparent direction can change when raw channels sample different backgrounds. The full P56 libraries allow a stricter comparison. At 2,019 late-site center CpGs with R1 coverage in all six assays, TKO minus the equally weighted WT mean is +8.92 points for OxBS and +11.96 for BS. Subtracting the first difference from the second gives **+3.03 points of signed 5hmCG**. At 10,591 flank CpGs the estimate is −0.40. The center-minus-flank estimate is +3.43, with a chromosome interval from +0.57 to +5.96. This compares genomic positions within fixed libraries. There is only one TKO assay pair.

## Inspect a single chromosome

[74a](section_74a_target_dyads.R) combines the [prefix windows](../73_prefix_comparisons/section_73a_read_assignment.R), extra peak histories, three genes, [first-fold trajectories](../72_tet_changes/section_72d_active_genes.R) and [the Bap1 response tails](../73_prefix_comparisons/section_73d_response_tails.R) and [matched pairs](../73_prefix_comparisons/section_73e_match_genes.R). Positions are the zero-based plus C. The [union](common_positions.R) excludes 36,553 flank dyads already inside a core across late Purkinje sites. See [counts by chromosome](tables/dyad_support.tsv).

[74b](section_74b_observed_positions.R) shows one chr1 hit from both orientations. The [six columns](channel_counts.R) are TKO OxBS, TKO BS, WT1 OxBS, WT1 BS, WT2 OxBS and WT2 BS. A measured zero needs at least one T. The coverage rules are defined before dividing C by C + T. Try a saved comparison from `research/R`.

```r
x <- readRDS("74_tet_reads/sums/chr1.rds")
subset(x$position, mode == "r1" & group == "pc_late" & window == "core",
       select = c(support, reference, n, tkOx, tkBs, tk_projected, tk_conflict))
subset(x$bins, mode == "r1" & group == "pc_late" & window == "core" &
       stratum == 0)
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/57_74_tet_reads_README.log)

`reference` is always a number of target dyads. `n` in `position` counts qualifying positions and the channel columns are **sums of fractions**. `strand6` requires all six on the same strand. `dyad6` allows opposite strands and adds counts first. The four-channel comparisons use WT1, WT2 or pooled counts. `dyad4_pool_depth2` requires at least two observations per channel after pooling. [All read policies](tables/channel_support.tsv) include R1, R2, first observed starts without the partner restriction, repeated paired R1, two R1 halves and R1 preferred whenever available per strand. See [the original packing rules](../69_strand_index/pack_observations.R) and [the support and clipping sums](position_sums.R).

## How much does coverage matter?

[74c](section_74c_position_contrasts.R) gives each observed position equal weight. [74d](section_74d_balance_channels.R) estimates a broader comparison on every eligible strand with an [opposite-strand P7 value](strand_baselines.R). It keeps only common bins across the six runs and balances each assay by [inverse count](matched_strata.R). Check [bin weights · EC2 preview](../index.html#file/74_tet_reads/tables/channel_weights.tsv.gz), [effective support · plain TSV](../reading/tables/74_tet_reads/tables/effective_support.tsv), [group comparisons](tables/comparison_groups.tsv) and [the combined results · EC2 preview](../index.html#file/74_tet_reads/tables/direct_contrasts.tsv.gz).

| TKO minus equal WT mean, late-site R1 | Center H | Flank H | Center minus flank H |
| --- | ---: | ---: | ---: |
| Same strands in all assays | +0.85 | −0.21 | +1.06 |
| Same dyads in all assays | +3.03 | −0.40 | +3.43 |
| Different P7-covered positions, unmatched | +5.95 | +8.52 | −2.57 |
| Match density | +5.20 | +2.41 | +2.79 |
| Match density and P7 | +4.43 | +0.37 | +4.06 |

Units are percentage points. For the last row the flank estimate changes from −2.33 against WT1 to +3.08 against WT2. Averaging controls can obscure this variation. Only 318 strand records support the first central estimate. Its interval spans −5.07 to +6.68. See [position eligibility · plain TSV](../reading/tables/74_tet_reads/tables/position_eligibility.tsv), [point estimates and intervals · EC2 preview](../index.html#file/74_tet_reads/tables/position_contrasts.tsv.gz) and the [broader tests · EC2 preview](../index.html#file/74_tet_reads/tables/stratum_contrasts.tsv.gz). For `p7_none` the first term identifies matching, the second the optional subtraction of the sampled P7 signal. Spatial and between-group differences use the smaller support, with separate counts for the two original estimates.

**Count correction.** A constant weight cancels in effective n. The archived integer conversion sometimes removed one observation from an exactly integral result. Section 74d uses the observed count for this case. The [separate historical calculation](historical/section_74d2_truncation.R) reproduces [the old counts · EC2 preview](../index.html#file/74_tet_reads/historical/stratum_contrasts.tsv.gz). Of 568 unstratified window and policy combinations, 169 were one low. The [7,200 affected uses · EC2 preview](../index.html#file/74_tet_reads/historical/count_changes.tsv.gz) include repeated outcomes and differences between groups. No interval or estimate changed. Separately, [exact integer re-evaluation](../verification/external/74_reduction_steps.tsv) resolves four sign differences at floating-point zero. Treat these values as zero.

## Why compare signed and clipped estimates?

[74e](section_74e_recount_late_sites.R) makes [24 independent checks](tables/direct_checks.tsv) by looking up late-site intervals directly with BS columns first. [74f](section_74f_clipping_within_library.R) measures what setting each negative value to zero does **within** a library, requiring the track and both raw channels on the same strand. At late-site centers, that increases R1 H by 8.04 points for TKO, 4.23 for WT1 and 8.80 for WT2. Their [three denominators](tables/library_bias.tsv) differ, so a between-genotype comparison needs another step. [75a](../75_shared_regions/section_75a_shared_counts.R) holds the deposited and lab positions fixed as well.

## Execution

Run from `research/R`. With 71–73 saved, rebuild 74a then b → c → d. Section f needs a. Section e uses d for the last comparison. The optional historical 74d2 also uses d. Sections b, e and f need the [full retained arrays](../69_strand_index/README.md) and NumPy decoder on EC2. Sections c and d use [saved sums](../index.html#dir/74_tet_reads/sums) and [72a draws · EC2 preview](../index.html#file/72_tet_changes/tables/chromosome_draws.rds) and can run on a laptop. The [original sequencing record](../../investigations/tet_reference/full_methods.md) and [checks](../verification/external/README.md#tet-full-library-positions) describe where reproduction begins. These tests cannot recheck the absent full paired sequences, unseen placements or duplicates removed before the stored grids.
