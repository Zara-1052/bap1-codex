# 23 • Can H3K27me3 gain be separated from acetylation loss?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/23_active_domains/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Workbook start correction](../23_peak_coordinates/README.md) · The figures here retain the original H2AK119ub intervals for comparison. For the [revised profile](../23_peak_coordinates/figures/23_active_domains/matching.pdf) 46 active bins change labels. The full-pair entropy-balanced excess moves from +0.128154 to +0.128161 log2.

Begin with [the individual-pair plot](figures/matching.pdf). Across four adult comparisons, active chromatin inside an H2AK119ub-gain call has a mean H3K27me3 log₂ share shift of **+1.135**. The shift is **+0.477** at uncalled active sites. Their raw difference is +0.659. It is positive in all four pairs. This is an association among relative library measurements. A change in the fraction of the library at active sites does not identify an enzyme or establish a change per cell.

## What makes the comparison difficult?

The active regions gaining H2AK119ub differ in size, initial signal and acetylation change. The choice of how to balance these properties matters. The four estimates below compare ub-gained to uncalled active territory, each averaging four pairs. A segment is a contiguous set of readable 50 bp bins with one class, one DiffBind assignment and one control-acetylation-peak indicator. The alternative unit merges adjacent active segments when only that last indicator changes.

| Adjustment | Original P12 inputs | Full-pair P12 inputs |
|---|---:|---:|
| Unadjusted | +0.659 | +0.659 |
| Entropy balancing of segment territory | +0.131 | +0.128 |
| Coarsened matching by thirds | +0.358 | +0.358 |
| Binomial model with overlay and measured covariates | +0.414 | +0.412 |
| Stratification of the longer runs | +0.381 | +0.398 |

The entropy fit places substantial weight on relatively few comparators. Inspect the [effective counts and retained territory](tables/matched_excess.tsv) and the [standardized differences](tables/balance.tsv). Weighting and stratification use different notions of comparable territory. The model is a conditional log-odds contrast. Agreement on direction is more stable than the exact magnitude. The restriction to regions actually overlapping a control H3K27ac peak produces a particularly method-dependent result. With the full P12 baseline and uncalled comparators the entropy estimate averages −0.011, while matching by thirds gives +0.299.

The converse matters too. Holding H2AK119ub change similar, compare an H3K27ac loss of at least 0.5 log₂ unit with a shift within ±0.2. The [segment entropy analysis](tables/converse_balance.tsv) gives an average +0.698 H3K27me3 excess using full P12 inputs. In the [alternative runs](tables/runs/v_converse.tsv) several stratifications reduce this value. Both responses carry information. The estimates cannot establish that an H2AK119ub change recruits PRC2.

## How to reproduce and challenge a pair

All commands start with `Rscript` from `research/R`. Each file has its command at the top. Run the [22a–d inputs](../22_ubiquitin/README.md) first. Sections 23a–e work from the transferred 22 tables. The direct recount in 23f requires original paired data on EC2. The output of 23f is retained, so 23g–i can be revisited on a Mac with data.table, ggplot2 and their dependencies.

| Section | Decision | Traceable measurements |
|---|---|---|
| [23a](section_23a_baseline.R) | Define the 61 preparations, resolve the four adult H3K27me3 pairs and omit the evaluated date from the other adult assays. Use the earlier baseline only in the labeled reconstruction. | [Pair effects](tables/reproduce_pair_effects.tsv), [raw cells](tables/reproduce_cells.tsv), [active profiles](../index.html#dir/23_active_domains/tables/profiles), [profile calculations](segment_profiles.R) and [split reliability](tables/change_reliability.tsv). |
| [23b](section_23b_matched.R) | Choose uncalled or invariant comparator territory. Fit weights, multiply each segment count by its mass divided by width and refit after withholding each chromosome. | [Estimators](segment_balance.R), [weights](../index.html#dir/23_active_domains/tables/weights), [omissions](tables/omissions.tsv) and [effect of restoring P12 pairs](tables/paired_correction.tsv). |
| [23c](section_23c_converse.R) | Hold ub change similar and ask the converse. Separately omit covariate families or use only one family. | [Converse estimates](tables/converse_balance.tsv), [chromosome omissions](tables/converse_omissions.tsv) and [decomposition](tables/decomposition.tsv). |
| [23d](section_23d_models.R) | Model mutant fragments conditional on total counts with a readable-library-size offset. Cluster score vectors on chromosome. | [First design and exclusions · EC2 preview](../index.html#file/23_active_domains/tables/first_pair_design.rds), [coefficients](tables/glm_coefficients.tsv), [alternative date choices](tables/sensitivity_covariate_sources.tsv) and [P12 effects on slopes](tables/coefficient_changes.tsv). |
| [23e](section_23e_strata.R) | Form joint quintiles by territory, compare fixed ac intervals and collapse runs into active elements. | [Membership · EC2 preview](../index.html#file/23_active_domains/tables/strata_membership.tsv.gz), [response grid](tables/grid_ub_x_ac.tsv), [crossed comparisons](tables/within_strata_contrasts.tsv), [ac bins](tables/mirror_ac_change.tsv) and [whole elements](tables/element_level.tsv). |
| [23f](section_23f_runs.R) | Recount independent active runs from the fragment files. Keep other readable classes as pooled cells. | [Unit key · EC2 preview](../index.html#file/23_active_domains/tables/runs/units.rds) and [independent counts](../index.html#dir/23_active_domains/tables/runs/counts). |
| [23g](section_23g_run_models.R) | Use a full-fragment offset at mean depth and natural cubic splines in place of linear covariates. | [Run estimators](run_models.R), [raw and Cre-masked results](tables/runs/v_raw.tsv), [strata](tables/runs/v_strat.tsv) and [smooth models](tables/runs/v_glm.tsv). |
| [23h](section_23h_crosschecks.R) | Apply both estimators to the alternative units, and separately restrict the segments to ac peaks. | [Estimator checks](tables/runs/v_crosscheck.tsv) and [additional contrasts](tables/runs/v_extra.tsv). |
| [23i](section_23i_interpretation.R) | Compare individual estimates and the earlier summary at its recorded precision. | [Full comparison](tables/summary.tsv), [historical display](tables/historical/summary_from_printed.tsv), [paired changes](tables/summary_corrections.tsv) and [plot data](tables/plot_comparisons.tsv). |

For a single test open `read_pair(1L)` after loading the helpers in 23b. Look up `seg` in [the segment table · EC2 preview](../index.html#file/22_ubiquitin/tables/segments.rds). Multiply `b0` and `b1` by 50 for a zero-based, half-open interval. The audit defines activity using any control H3K27ac, H3K4me3 or ATAC overlap outside control H3K27me3 peaks. `ovl == 1` denotes a DiffBind ub gain, `ovl == 0` no peak, and `ovl == 3` a tested invariant peak.

Changing the control peak map requires recounting in 22 and 23f before fitting. Changing a baseline definition in 23a affects 23b–e, the segment checks in 23h and the summary in 23i. The independent run counts and the core 23g estimates can still be inspected separately.

## What was corrected and checked?

The [original audit](../../reviews/opus_audit/me3_matching/README.md) used an older lab BAM conversion that retained only positive template lengths for read 1. The [fix record](../../reviews/opus_audit/fix_rerun/README.md) documents replacement of the input path after this audit. A direct comparison of the current version to the earlier archive failed for all 24 P12 libraries. Reconstructing the older counts from the signed lengths in 20b recovered **every one of 2,707,764 segment counts in every one of the 61 original libraries**. Only the four P12 control H3K27me3 columns enter the baseline in these models. Adult outcomes are unchanged. No weighted segment comparison changes sign on restoration of the full pairs.

- [Original matching checks](../logs/chromatin/check_23.1.log) cover raw cell counts, estimates, covariate balance, chromosome uncertainty, 240 slopes, 48 source sensitivities and 100 quintile cells. The source printed most continuous fields to five significant digits. The checks use that precision and preserve unrounded R results.
- The original BFGS routine reported failure to meet its stopping condition in ten of sixteen segment matches. [A separate reference replay](../verification/chromatin/23b_optimizer_replay.tsv) reproduced all sixteen flags. The R implementation reports the initial BFGS gradient and uses a final Newton step if needed. The largest direct difference between the R and replayed adjusted estimates is 4.26 × 10⁻⁹. The R stopping flags describe the R solver alone.
- The [alternative review](../../reviews/opus_audit/me3_matching/verify/README.md) changes both the unit and the offset. [Its comparisons](../logs/chromatin/check_23runs.1.log) include held-out tests, eligibility and the alternative spline models. [Numerical diagnostics](../verification/chromatin/23h_solver.tsv) distinguish balance residuals from effect estimates. The natural cubic spline uses internal knots at tertiles of distinct values, with the redundant intercept removed. The historical covariance correction counts all four columns per spline.
- [Summary and point comparisons](../logs/chromatin/check_23i.1.log) recover all 75 summary rows, retaining repeated raw rows, and all 28 historical points. The 28 full-pair points are the newly calculated comparison. The rendered figure was checked directly.
