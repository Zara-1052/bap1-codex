# 85 · Can control DNA and chromatin predict the size of the change?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/85_window_prediction/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

**Sequence composition and control H3K36me2 alone gave little predictive improvement.** Many additional control features helped. Including observed mutant chromatin responses helped further. Open the [scores by evaluation batch](tables/by_batch.tsv) with [85c](section_85c_held_comparisons.R) to see each predictor set. This was a [retrospective check](../../investigations/discordance/context_plan.md) after inspecting the earlier contrasts. The samples were used again.

## Start with one held window

```r
source("85_window_prediction/score_windows.R")
x <- held_cohort(1L,"F","core")
i <- which(x$Ub_hi & x$arm=="KR")[1]
x[i,c("site","chrom","start","response","cpg_k36","control","all","all_other")]
w <- one_screen(study_inputs(),1L)
w[w$site==x$site[i],c("normal_core_T0","normal_core_T8","core_F","outer_F","shape_F")]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/68_85_window_prediction_README.log)

[85a](section_85a_window_history.R) starts from the [45ae history](../45_acquisition/section_45ae_full_history.R). The 500 bp window key is `site`. The same position has a different `row` in the [80b combined catalog](../80_discordance/section_80b_interval_centers.R). Of 131,550 windows, 3,110 fail the [mask or coverage test · EC2 preview](../index.html#file/85_window_prediction/tables/observed.tsv.gz). [85b](section_85b_chromatin_history.R) adds [individual library measurements](tables/mark_sources.tsv) for the central kilobase and two outer bands, keeping levels and responses separate. Compare the [weighted profiles](tables/group_profiles.tsv) with the [within-library ratios](../82_spatial_matches/section_82j_mark_concentration.R). H3K27me3 rises in both matched groups. H3K36me2 is lower in KR controls. A greater adult loss of that mark concentrated at the KR center was not observed. This cannot exclude a transient difference at an earlier age.

[85c](section_85c_held_comparisons.R) keeps [which donors contributed to each pool](../01_measurements/tables/deep_EM_evoC.tsv) distinct from [the pool offsets used in a screen](tables/screen_offsets.tsv). A normal gain of at least 20 points is evaluated using [45l](../45_acquisition/section_45l_panel.R). Screen 1 uses suffix 1 at P12 and batch 1 in adults. Evaluate mutant minus control in batch 2. Screen 2 reverses these roles. The H3K36me2 donors overlap the second batch. The `shape` outcome subtracts the 3–12.5 kb change from the core change. Neither sex's evaluation outcome is a predictor.

[85d](section_85d_predict_other_sex.R) holds out a [group of chromosomes](tables/screen_support.tsv) and the other sex together. Missing atlas observations remain missing. The fitted trees learn which branch to take. The [feature list](tables/context_terms.tsv) uses `early_only` to denote the early lab assay plus external reference measurements that extend to adulthood. It is not a prospective forecast from P12 alone.

## Measure predictive accuracy before inspecting the marker groups

[85e](section_85e_score_predictions.R) measures Q² as one minus squared prediction error divided by the observed sum of squared deviations from the evaluation mean. Zero is the constant-mean benchmark. A negative score is possible. The [genomic half-width](tables/context_performance.tsv) uses fixed predictions and the full evaluation mean. The [fold table](tables/context_folds.tsv) reports the two held sexes separately and retains every chromosome omission. The column `cross_signal` uses covariance with the opposite sex divided by the variance of the evaluated response.

| Model and predictor scope | Batch 2, 8,702 high-U windows | Batch 1, 8,719 high-U windows |
| --- | ---: | ---: |
| CpG features and H3K36me2 | 0.002 | 0.005 |
| External references, sequence and early control chromatin | 0.183 | 0.172 |
| All control terms | 0.293 | 0.278 |
| Controls plus early changes and adult H2AK119ub | 0.355 | 0.335 |
| Previous model plus H3K4me3 and RING1B | 0.463 | 0.437 |
| All selected measurements | 0.519 | 0.487 |

The table scores the 500 bp change, averaging across test sexes. High U uses the [read-based screen](../59_masking/section_59i_raw_exposure.R). The training population does not require high U. In screen 1 the female response averages −4.87 versus +12.56 points for the lowest and highest 1,740 control-model forecasts, with 807 below −5 and 1,298 above +5 respectively. [85h](section_85h_tied_cutoffs.R) is an added sensitivity. Only the small CpG/K36 model has [ties crossing a fifth boundary](tables/tied_windows.tsv). Reordering ties at ten boundaries spans at most [0.0142 point in a tail mean and nine events](tables/tied_bounds.tsv), with no effect on Q².

[85f](section_85f_transfer_to_markers.R) applies the forecasts to the [earlier positive weights · EC2 preview](../index.html#file/85_window_prediction/tables/transfer_members.tsv.gz). It uses four comparable assignments, with matching early and adult screen numbers and shared coverage of three bands. [84](../84_spatial_recount/README.md) required a wider set of bands and used eight assignments. Here the KR and Ac means are −7.45 and +7.29 points. The small model predicts −0.56 and +1.06. The control model predicts −1.80 and +3.61. Even the full model trained outside both marker groups gives only −5.46 and +3.96. [All weighted transfers](tables/context_transfer.tsv) · [Unweighted means](tables/context_groups.tsv) · [Model averages](tables/marker_averages.tsv). Responses of the markers used to define KR and Ac can help distinguish those groups without explaining which change happened first.

## Can the two Polycomb populations be compared?

[85h](section_85h_tied_cutoffs.R) examines all ten cutoffs where a tied prediction crosses a fifth boundary. Assignment can change the tail event count at seven cutoffs. In the largest tie, any 34 of 43 windows qualify, giving between 3,391 and 3,400 events. The largest possible span in a mean is 0.0142 points. [A separate check](../verification/external/check_53j2_85h.R) gets the same [bounds](../verification/external/85h_exchange.tsv) by considering each candidate with and without inclusion. The fitted forecasts and Q² do not depend on tie order.

[85g](section_85g_peak_opportunities.R) tests a different definition. Only six of 761 KR windows contain a summit eligible for the [new H3K27me3 peak analysis](../29_joint/README.md), and none of those six is a new peak. Of 2,733 Ac windows, 87 contain an eligible summit and four contain a new event. The windows cover 87 distinct summits. The counts can differ at other margins. Any overlap with a full H3K27me3 gain interval gives 118 KR and 124 Ac windows, regardless of the previous peak status.

The [first summary](tables/old_peak_opportunities.tsv) used 1,056 earlier increases for one column. The [primary count model](../29_raw/section_29r18_change_and_level.R) gives 1,897. The [crosswalk](tables/landmarks.tsv) restores 883 calls and removes 42. Among frozen KR windows the number near an increase at margin zero goes from one to three, among Ac from 33 to 50. [All changes](tables/change_in_opportunities.tsv) · [Principal results](tables/peak_opportunities.tsv) · [Exact window and peak IDs · EC2 preview](../index.html#file/85_window_prediction/tables/overlap_sites.rds). The 54 newly detected peaks and the 4,752 eligible summits are unchanged.

## Execution

From `research/R`, regenerate a → b → c → d → e or f. Section h uses d and e. Section g needs b, [29j02](../29_joint/section_29j02_acquisition_frequencies.R), [29r18](../29_raw/section_29r18_change_and_level.R) and [31a](../31_panels/section_31a_peak_sets.R). The large inputs are 45ae, [59h](../59_masking/README.md), [80d](../80_discordance/section_80d_count_chromatin.R) and [81c–e](../81_joint_sites/README.md). Use EC2 to regenerate the feature matrix and fits. On a laptop, use the saved profiles, fold estimates and predictions. Sections a, b and d–f use the [original numerical environment](../documentation/execution.md) for logarithms, the tree estimator, sorting and single-precision reductions. [Evidence and the historical correction](../verification/external/README.md#window-prediction).
