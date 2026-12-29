# 96mc · What do the measurements in the model drawings show?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/96_matched_centers/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Compare the two ages, centers and flanks](figures/centers.pdf). Both groups have higher total modification in adult mutants than in the P12 mutant cohort. Compared with adult controls, one group has a relative shortfall at the center and the other has an excess. In both groups the outer flanks have a positive adult genotype contrast.

| Adult mutant minus control | H3K4me3 and RING1B gain | H3K27ac loss |
|---|---:|---:|
| H2AK119ub at 1 kb, relative log₂ change | +0.754 | +0.754 |
| 5mCG in the central 500 bp, points | −5.26 | +8.75 |
| 5hmCG there, points | −2.24 | −1.46 |
| Total modified CG there, points | −7.52 | +7.29 |
| Protected CAC there, points | −0.95 | +4.27 |
| Total modified CG at 3–12.5 kb, points | +1.24 | +2.88 |

## Which comparison is being illustrated?

1. [96mc01](section_96mc01_center_contrasts.R) begins with the [eight discovery assignments](../81_joint_sites/section_81h_previous_weights.R). For each sex and batch pair, average over two choices of early screening pools. Keep the same positions across distances. The [individual pairs](tables/individual_pairs.tsv) explain how the pool intervals differ from [genomic intervals](figures/changes.tsv). The selection favors similar relative ubiquitin changes. The [1 kb profiles](tables/chromatin_by_group.tsv) from [85b](../85_window_prediction/section_85b_chromatin_history.R) round to the same value. They are distinct from the original selection statistic `Ub_size`.
2. [96mc02](section_96mc02_cac_and_width.R) returns to [66l4](../66_noncg/section_66l4_GST_prevalence.R). **Use “GST-gain intervals” when citing 7,395 of 7,518 with increased protected CAC.** The [film guide](../../discussion/methylation-film/README.md) and [CAC note](../../discussion/cac.md) call the windows 401 bp. Three gains and two losses were [wider](tables/wider_calls.tsv). At exactly 401 bp the gain count is 7,392/7,515 and the loss count changes from 1,099/1,194 to 1,097/1,192. The gain proportion is 98.4% at one decimal in both versions. [See each eligible interval · EC2 preview](../index.html#file/96_matched_centers/tables/probe_members.tsv.gz) or the [three definitions](tables/probe_width.tsv). The film's count has no width qualifier. It describes a recombinant probe and does not establish endogenous binding or the order of molecular events.
3. [96mc03](section_96mc03_regional_associations.R) distinguishes [two analyses of 25 kb regions](tables/regional_correlations.tsv). In the [86,553-region ranking](../80_discordance/section_80k_quiet_map.R), protected CAC and total modification have a Spearman correlation of 0.541. In the [85,645-region comparison](../85_region_review/section_85r08_proportional_change.R), measuring the CAC change in the male pilot and total in female DNA gives a Pearson correlation of 0.392. The corresponding share correlations are 0.201 and 0.009. Use the [857 highest regions](tables/top_CAC_percentile.tsv) with [85r11](../85_region_review/section_85r11_covariance_by_rank.R) to follow the nonlinearity.
4. [96mc04](section_96mc04_plot_measurements.R) redraws the bars from [the absolute levels](tables/levels.tsv). It includes the small untyped fraction and uses the measured interval endpoints. [96mc05](section_96mc05_plot_coordinates.R) reconstructs the original scales and the numerical chart coordinates in [the film](../../discussion/methylation-film/README.md) and [three drawings](../../discussion/methylation-model/README.md). At 67 seconds the two colors represent M and H only. The numerical total also includes 0.140–0.169 points of untyped calls, less than one pixel. At 87 seconds the film has switched to [a different set of 584 genes](../96_gene_development/README.md). The broader [3,171-gene comparison](../86_chemical_balance/section_86c_component_means.R) gives +1.16 points for M, −1.15 for H and +0.01 for total.

## Execution

All five sections run from `research/R` on the returned tables. 01, 02 and 03 are independent. Run 04 after 01 using [84l](../84_spatial_recount/section_84l_position_table.R). Run 05 after 04 with [96gd02](../96_gene_development/section_96gd02_age_changes.R) and 86c. The [verification guide](../verification/external/README.md#film-and-drawings) separates arithmetic, prose, vector positions, decoded frames and untested artistic choices. These comparisons do not simulate enzyme kinetics.
