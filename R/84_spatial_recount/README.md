# 84 · Does the position of the DNA response survive recounting?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/84_spatial_recount/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the two panels](figures/position.pdf) and [the twelve plotted estimates](figures/position_complete.tsv). Both concern adult Bap1 mutant minus control in percentage points of total modified CG. **The left panel measures a change inside a group. The right measures the extra change over a matched group with small measured changes in both histone marks.**

- **Developmental windows.** H2AK119ub rises by about 0.75 log₂ units in each group on the [read-based selection scale](figures/ub_changes.tsv). At the centers gaining H3K4me3 and RING1B (KR), modified CG falls 7.52 points while 3–12.5 kb away it rises 1.24 points. Averaging over 25 kb gives +0.27. At the centers losing H3K27ac (Ac), it rises 7.29 points. [83](../83_local_chemistry/README.md) shows where both signs occur within the same window and how many windows qualify before weighting.
- **Adult control H3K27ac peaks.** At an accessible center the additional change is +3.45 points with a larger H3K27ac loss (A) and −0.33 with a larger H2AK119ub gain (U). The corresponding estimates at 1–2 kb are +2.62 and +1.17. The proposed dominance of U farther out failed. The initial profiles motivated the [independent review](../../reviews/synthesis_recount/design.md). This was a reanalysis in the same samples.

[84l](section_84l_position_table.R) shows why the H2AK119ub numbers differ from the date-averaged ratios of +0.865 and +0.869 in [81i](../81_joint_sites/section_81i_chromatin_by_band.R). [84m](section_84m_position_figure.R) redraws the [full graph](figures/position.svg) and [brief chart](figures/brief_position.pdf). [84n](section_84n_read_the_claims.R) separates the modified CG change into [5mCG, 5hmCG and untyped bases](tables/core_chemistry.tsv). The 14.81-point core separation includes 14.01 points of 5mCG. 5hmCG falls in both groups, yet its share increases slightly in KR. The denominator has fallen too.

## Follow an observation

1. [84a](section_84a_omit_chromosomes.R) traces the 16 offsets in [45a](../45_acquisition/tables/libraries.tsv), [earlier assignments](../79_same_sites/regions/assignments.tsv), [calibration roles](../55_regulatory/tables/calibration_gain_quadratic.tsv) and [raw H2AK119ub weights](../59_masking/section_59j_matched_ub.R). Within each pool compute the weighted mean of each measure, then 100 H / (M + H). The total includes untyped calls. Inspect one [assignment](tables/allocations.tsv) and the resulting [individual profiles · EC2 preview](../index.html#file/84_spatial_recount/tables/individual.rds).
2. [84b](section_84b_two_sources_of_variation.R) computes [effects](tables/recount.tsv) before estimating either interval. The four pooled DNA comparisons give a descriptive t interval. Deleting each of 19 autosomes gives another interval conditional on the fitted weights. The two adult EM-seq tracks can have [different weighted contrasts](tables/ch_weights.tsv) across allocations, without supplying four observed pool differences. The [first attempt](../verification/external/iterations/84/reads/failure.log) incorrectly required equality.
3. [84c](section_84c_direct_queries.R) returns to the actual [source files](tables/sources.tsv) and mm10 sequence at [152 selected locations](tables/direct_loci.tsv). Compare [counts and averages · EC2 preview](../index.html#file/84_spatial_recount/tables/direct.tsv.gz) with [ordered position lists · EC2 preview](../index.html#file/84_spatial_recount/tables/direct_positions.rds). Within this check, dropping the older track coverage requirement added no tested CpG.

```r
s <- readRDS("84_spatial_recount/tables/direct_example.rds")
s$id
# One retained CpG in the first sampled neighborhood and the same
# genomic position in each library. Column T can exceed M + H.
j <- which(s$common)[1]
s$ref[j]
s$raw[j, , ]
s$position[s$motif=="CAC" & s$position>=s$id$center-250 &
           s$position<s$id$center+250]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/66_84_spatial_recount_README.log)

## What can change the groups?

[84d](section_84d_rebuild_support.R) reconstructs every candidate from the two control BED files. Among 19,105 peaks, 14,132 contain an ATAC midpoint. The mask and common DNA support leave 13,221. Four more fail the adult count requirement. The [eligibility table · EC2 preview](../index.html#file/84_spatial_recount/tables/limits.rds) includes excluded peaks. The 9,167 disjoint centers are selected **before** the count test and before reading chromatin changes.

[84e](section_84e_scale_and_selection.R) uses [22g counts](../22_ubiquitin/section_22g_early_response.R) and [24v totals](../24_offsets/section_24v_run_offsets.R) to ask how a different multiplier for every library changes [classification](tables/scale_screens.tsv). Absolute cutoffs move about 3,973 assignments per unique date screen, rank cutoffs about 100. Taking each log before averaging removes the rank dependence on these multipliers. It cannot recover absolute histone amounts. Quantiles are computed among all sufficient-count peaks before restricting to the eligible spatial panel.

[84f](section_84f_four_arm_fit.R) exposes [one design · EC2 preview](../index.html#file/84_spatial_recount/tables/design_first.rds), [Newton steps](tables/newton_first.tsv), [each weight](tables/weights_first.tsv) and [matched control means](tables/means_first.tsv). Inspect the [R solver](newton_balance.R) alongside [82c](../82_spatial_matches/section_82c_four_responses.R). [84g](section_84g_seven_specifications.R) repeats it across seven specifications. [84h](section_84h_held_dates.R) shows [the range by test date](tables/rotation_ranges.tsv). Of [9,124 nominated centers · plain TSV](../reading/tables/84_spatial_recount/tables/repeated_centers.tsv), 1,105 change labels across assignments. [84k](section_84k_repeated_centers.R) checks how much the [choice of solver](tables/refit_vs_recount.tsv) matters.

## Can weaker activity account for the flanking pattern?

In [the four-group fits](tables/refit_differences.tsv) the two comparisons below both have more modified CG at 1–2 kb in all 24 rotations. With disjoint neighborhoods the means are +0.92 and +1.27. Yet the reserved H3K27ac measurement also differs by −0.108 and −0.078 log₂. This motivated **exploratory** pairwise fits after inspecting the results.

[84i](section_84i_adjust_activity.R) adds H3K27ac changes from the calibration date, then ATAC and H3K36me2 changes from the adult cohort. [84j](section_84j_residual_intervals.R) carries the same [pool and chromosome contrasts · plain TSV](../reading/tables/84_spatial_recount/tables/residual_profiles.tsv) through subtraction. Compare the [stages](tables/residual_means.tsv) before reading the [final intervals](tables/residual_intervals.tsv).

| At 1–2 kb after all three adjustments | Extra modified CG, points [genomic interval] | Extra protected CAC, points [genomic interval] | Held H3K27ac, log₂ |
| --- | ---: | ---: | ---: |
| U minus neither | +0.75 [0.31, 1.19] | +0.91 [0.58, 1.25] | −0.029 |
| Both minus A | +0.81 [−0.23, 1.86] | +3.45 [2.84, 4.07] | −0.064 |

The four measured pool differences are positive in both rows. The second genomic interval for modified CG includes zero. Conditioning on a response can change the population or absorb part of the biology. H3K36me2 shares donors, and withholding an acetylation date still leaves an acetylation difference. Neither this association nor the comparison between two differently weighted populations identifies a specific enzyme.

The **A minus U** contrast in protected CAC depends on the screen. At 1–2 kb it is −0.33 with fixed cutoffs. The [review prose](../../reviews/synthesis_recount/README.md) gives +0.28 under percentile selection. At the original depth the estimate is +0.274596, or **+0.27** directly. Rounding the three-place [log](../../reviews/synthesis_recount/logs/refit_final.log) again gives +0.28, as does the separate plot-multiplier variant (+0.279687). [84n records both routes](tables/CAC_scales.tsv). No sign, membership or interval changes.

## Execution

From `research/R` each file has a plain `Rscript` command. For a short Mac path with the saved tables, run 84m alone, or open 84b, h, j or n. To regenerate the direct inputs run [81d–i](../81_joint_sites/README.md) and [82a–g](../82_spatial_matches/README.md) first. Then run a → b, c independently from those inputs, d → e → f and g → h, and i → j after e. Run k after b, [83f](../83_local_chemistry/section_83f_before_calibration.R), g–j. Run l after e and 82g, m after l, n after b and h. Section c needs the laboratory tracks and genome. Section d uses the original BED files. Both require EC2. Sections c and e–i use the [decoder environment](../documentation/execution.md) for file reads, MT19937, the decimal handoff or vector logs. Use one worker on systems without process forking. [Verification](../verification/external/README.md#spatial-recount) distinguishes retained inputs, numerical differences and the historical failures.
