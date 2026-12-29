# 88 · Could the tissue simply be younger?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/88_maturation/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with the **adult mutant** row. The two groups have very similar mean modified CG at their centers in the external measurements and in adult laboratory controls. In adult mutants the difference reaches +15.54 percentage points. The groups already differ outside the center in all the external series. What needs explaining is the additional separation at the center.

[![Core percentages and the Ac-minus-KR differences](figures/normal_gap.png)](figures/normal_gap.pdf)

**KR** denotes normal-gain windows with higher H3K4me3 and RING1B in adult mutants. **Ac** denotes the separate lower-H3K27ac group. The comparison here is **Ac minus KR**, the reverse of [84](../84_spatial_recount/README.md). [59j](../59_masking/section_59j_matched_ub.R) matched these windows on control DNA and the measured H2AK119ub increase. Excluding regions that lack common measurements leaves [average increases](tables/extended_ub.tsv) of +0.753 and +0.754 log₂. Accessibility differs between groups. The references were not used for matching. The lab controls were.

## Follow the result on a laptop

From `research/R` run `Rscript 88_maturation/section_88m18_portable_checks.R`. [This base R section](section_88m18_portable_checks.R) rebuilds the estimates from returned measurements without genome files. For one assignment, inspect the 500 bp core in the first held-out adult female control. [The pool key](tables/figure_ids.tsv) identifies T9, and [the library roster](../45_acquisition/tables/libraries.tsv) identifies its sample.

```r
windows <- readRDS("88_maturation/tables/figure_windows.rds")
weights <- readRDS("88_maturation/tables/figure_weights.rds")
arm <- subset(weights, assignment == "w11F" & arm == "KR")
one <- merge(arm, subset(windows, band == "core"), by = "row")
head(one[c("chrom","start","center","n","T9","applied")])
sum(one$T9 * one$applied)
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/71_88_maturation_README.log)

[88m15](section_88m15_matched_extension.R) saves these two tables. [88m16](section_88m16_external_range.R) computes each arm and age. For a given profile let **D** equal the Ac-minus-KR core difference minus the Ac-minus-KR outer difference. The adult genotype change in D is **+13.36 points**, compared with +2.01 at P12. [The interaction](tables/extended_changes.tsv) is +11.35 [10.05, 12.79]. These are 95% chromosome intervals, conditional on the measured pools and fixed weights. Eight rotations reuse four measured pairs at each age. Every lab pool contains three mice. The ages use different cohorts.

If every site in one sample shares the same mixture weights, D must lie between the smallest and largest allowed D. Even exchanging all the material can change it by at most their difference. The two Laas ages, one Liu granule preparation, four He animals and two lab control ages permit **2.35 points** after allowing independent choices in every assignment. The observed change exceeds this limit by **11.01 [8.74, 11.87]**. See [which profiles set the limits](tables/age_extrema.tsv) and [all intervals](tables/extended_bounds.tsv). The sources differ in assay, sampling and developmental composition. The He mice enter the range separately and the figure as two equal-weight age means. Similarity is descriptive. There was no equivalence margin.

## Rebuild from measurements

Run in order from `research/R`. [Execution notes](../documentation/execution.md) give the software. The complete rebuild is for EC2. To start later use the returned chapter tables and the linked upstream R inputs.

1. [88m01](section_88m01_comparison_sites.R) retrieves [81d intervals and masks](../81_joint_sites/section_81d_panel_eligibility.R) and [79a pool assignments](../79_same_sites/section_79a_common_positions.R). It keeps 12,871 intervals across the raw H2AK119ub match, the broader normal gain comparison and a distinct RING1B comparison. [Weights · EC2 preview](../index.html#file/88_maturation/tables/weights.rds) and [exclusions · EC2 preview](../index.html#file/88_maturation/tables/exclusions.rds) carry the original row IDs.
2. [88m02](section_88m02_atlas_CAC.R) pools oriented CAC reads in 391 nuclei from [60b](../60_composition/section_60b_cytosine_contexts.R), using [81a](../81_joint_sites/section_81a_same_cytosines.R) for the adult EM tracks. [88m03](section_88m03_shared_CG.R) aligns [the original and updated grids](tables/grid.tsv) with [60e mature reads](../60_composition/section_60e_pool_nuclei.R) and [62k Laas dyads](../62_mixture_critique/section_62k_map_dyads.R). Twenty-seven dyads lack positive integer support in every pool. One [lost position](tables/grid_losses.tsv), chr12 at 81,107,188 zero-based, lies in the 1–2 kb band of row 114538. The historical first run stopped at the grid mismatch.
3. [88m04](section_88m04_band_means.R) measures each band on its own shared sites. Core is [−250,250), mid is 1–2 kb, and outer is 3–12.5 kb on both sides, all half-open in genomic order. [The calculation](maturation_sites.R) averages sites equally, with 100 × num_modC / (num_modC + num_C) for lab CG. [88m05](section_88m05_assignment_means.R) then uses one window population across all bands, recording [lost weight and coverage](tables/cg_support.tsv). [88m06](section_88m06_chromosome_draws.R) generates 5,000 shared multinomial draws. [88m07](section_88m07_profile_ranges.R) computes each assignment's limits before averaging. The general calculation takes the absolute value of the mean genotype change. The later two-band and older-mouse analyses retain the previously observed positive direction.
4. [88m14](section_88m14_direct_dyads.R) is a second route from individual dyads, primary counts and the earlier match. It adds four [He WGBS animals](tables/direct_accessions.tsv) with at least three reads each at shared sites from [56d](../56_direction/section_56d_paired_bismark.R). The external age extension was exploratory. [88m15](section_88m15_matched_extension.R) → [88m16](section_88m16_external_range.R) → [88m17](section_88m17_normal_gap.R) produce [the figure](figures/normal_gap.pdf) and [SVG](figures/normal_gap.svg). Redraw with `Rscript 88_maturation/section_88m17_normal_gap.R` using its three saved inputs. The [earlier caption](figures/earlier.pdf) overstated the maxima by one KR and three Ac windows. [Correct ranges](figures/labels.tsv) are 547–575 and 1,480–1,599. Estimates are unchanged.

## Explore other explanations

| Question | Where to inspect it |
| --- | --- |
| What if a broader composition change occurs? | [88m07 ranges](tables/cg_bounds.tsv). Seven well-covered classes plus younger and lab controls leave a +5.83 point excess [1.11, 7.03] for the main comparison. The separate RING1B comparison is covered. A result inside the range does not identify a mixture. |
| Can a calibrated delay and offset fit both sets? | [88m08](section_88m08_earlier_substitutions.R) and [predictions](tables/younger_predictions.tsv). A fitted P21 replacement of 31.8% matches the KR core but predicts an outer decrease. Adding a common offset fits both KR endpoints by construction yet predicts −7.94 at the Ac center versus +7.31 measured. These fitted fractions are illustrative. |
| Is the difference already present in younger pools? | [88m09](section_88m09_pool_changes.R) gives [four pool estimates per age](tables/age_pools.tsv) and [interactions](tables/interaction.tsv) before adding He. |
| Must the outer band normally lose modification? | [88m10](section_88m10_normal_gains.R) and [19 restrictions](tables/conditional.tsv). Requiring gains above two points in every band in the external and screening controls still gives adult KR changes of −7.68, +0.23 and +1.26 points. |
| Does coverage decide the result? | Requiring twelve mature classes can leave only 13 KR and 31 Ac windows. [88m11](section_88m11_two_bands.R) drops the middle requirement. [The two-band range](tables/two_band_bounds.tsv) spans the change even for seven classes on this reduced population. The sparse RING1B group has [empty chromosome draws](tables/empty_groups.tsv), so its three-band bounds remain undefined. |
| Could just one other class replace granule cells? | [88m12](section_88m12_each_cell_class.R) and [88m13](section_88m13_pairwise_ranges.R) use different sites for each class. Every [CG point estimate](tables/cg_pairs.tsv) exceeds its pairwise range for D. The OPC interval crosses zero. [Protected CAC](tables/cac_bounds.tsv) remains inconclusive even on the seven-class grid. Only one [12-class CAC window](tables/single_cac_window.tsv) survives across the entire panel. |

These results leave room for unmeasured states, a change inside a cell class, differential DNA recovery or locus-specific effects. They cannot establish recruitment of an enzyme or a cell-autonomous response. [Decision history](../../reviews/synthesis_maturation/decision.md) · [Methods](../../reviews/synthesis_maturation/methods.md) · [Reproduction and differences](../verification/external/README.md#developmental-replacement)
