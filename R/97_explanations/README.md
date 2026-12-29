# 97ex · Which measurements support the three discussion notes?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/97_explanations/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the center comparison](figures/centers.pdf). The lower-H3K27ac group usually gains modified CG. When matching includes several other mutant responses, its estimated change is −0.41 points. This comparison changes which windows carry weight. It cannot establish what caused the gain in the other comparisons.

These are the quantitative arguments in [the introduction](../../discussion/astra-introduction.md), [the strand interpretation](../../discussion/astra-interpretation.md) and [the DNMT3A1 discussion](../../discussion/DNTM3A1-experiment.md). The [source table index](../verification/rna/97ex_tables.tsv) distinguishes observations, examples, proposals and history. Read the last two sections on examples separately from the evidence in mice.

## Why the estimates at matched centers differ

**KR** requires adult increases in H3K4me3 and RING1B. **Ac** requires lower H3K27ac. Both groups normally gain at least 20 points of modified CG in separate screening controls. Remove windows meeting both chromatin conditions. These are exploratory comparisons selected partly by mutant chromatin. In this table changes are adult mutant minus control, in percentage points of all measured CGs, including untyped modification.

| 500 bp windows | KR | Ac | What determines the estimate |
|---|---:|---:|---|
| Normal trajectory match | −8.76 | +4.46 | [55b](../55_regulatory/section_55b_disjoint_groups.R) balances predicted normal DNA and genomic features. This gives the adult mutant levels near 55% and 69%. |
| Additional adjustment | −5.15 | −0.41 | [55 models](../55_regulatory/chromatin_matches.R) require reference coverage and include other responses to the mutation. This can remove part of the effect of interest. |
| Separate H2AK119ub match | −7.46 | +7.36 | [59j](../59_masking/section_59j_matched_ub.R) restricts and balances a six-pair read comparison. The selection statistic in [59i](../59_masking/section_59i_raw_exposure.R) uses 1 kb. |
| Spatial comparison | −7.52 | +7.29 | [81d](../81_joint_sites/section_81d_panel_eligibility.R) requires common local profiles. These are the bars in [96mc](../96_matched_centers/README.md). |
| External profile comparison | −7.61 | +7.41 | [88m14](../88_maturation/section_88m14_direct_dyads.R) restricts the positions further to obtain shared measurements in the normal references. |

[97ex04](section_97ex04_matched_windows.R) starts from [45l](../45_acquisition/section_45l_panel.R), compares the [eligible windows · EC2 preview](../index.html#file/97_explanations/tables/window_eligibility.tsv.gz) to their [positive weights · EC2 preview](../index.html#file/97_explanations/tables/window_weights.tsv.gz) and gives [all age means](tables/window_means.tsv). The statement about weaker strand preference uses [a measured subset](tables/window_strands.tsv), because [79g](../79_same_sites/section_79g_transferred_effects.R) needs both strands observed. It retained about 64% of the original matched weight on average and used equal strand weights. The corresponding evoC changes in the mean are −9.29 and +4.11 points. Both fitted sequence slopes decrease in both assays.

[97ex05](section_97ex05_spatial_support.R) follows the [lost windows · EC2 preview](../index.html#file/97_explanations/tables/spatial_support.tsv.gz) and [within-window counts · EC2 preview](../index.html#file/97_explanations/tables/spatial_positions.tsv.gz). For the KR change, dropping windows alone moves −7.524 to −7.522 points. Restricting the CpGs in retained windows moves the result to −7.611. The [spatial table](tables/spatial_means.tsv) also shows why the KR comparison at 3–12.5 kb gives +1.24 while the complete 25 kb average is +0.27. Keep the [two H2AK119ub summaries](tables/spatial_ub.tsv) distinct. Among the spatial KR windows the selection statistic averages +0.75325 log₂ and the [85b](../85_window_prediction/section_85b_chromatin_history.R) 1 kb profile averages +0.75351. The latter rounds to +0.754 in the drawing.

[97ex06](section_97ex06_normal_profiles.R) uses the seven [individual external profiles](tables/profile_averages.tsv) from three studies. The largest absolute difference of the two core means is 0.641 points, in the P5–7 reference. The adult mutant difference alone is 15.536 points. Subtract the adult control difference, then the corresponding genotype effect on the outer difference. That gives **13.364 points**. A change in proportions among the seven references and two laboratory control profiles can give at most [2.350 points](tables/profile_extrema.tsv) on average if each sample has one set of proportions across positions. Unmeasured states or locus-dependent effects remain possible. [88m16](../88_maturation/section_88m16_external_range.R) gives intervals and [88](../88_maturation/README.md) other assumptions. [97ex21](section_97ex21_center_figure.R) draws the five rows from [the plotted means](figures/centers.tsv).

### A separate comparison at accessible peaks

[97ex07](section_97ex07_four_peak_groups.R) follows [four chromatin categories · EC2 preview](../index.html#file/97_explanations/tables/peak_selection.tsv.gz) from [80m](../80_discordance/section_80m_opposing_signals.R) through [82d](../82_spatial_matches/section_82d_match_collections.R) and the [four pairs](tables/peak_pairs.tsv). H3K27ac loss adds 3.450 and 3.512 points at the center, comparing within each category of H2AK119ub response. The extra change for H2AK119ub is −0.326 or −0.264 centrally and +1.166 or +1.214 at 1–2 kb. [All contrasts](tables/peak_contrasts.tsv) use control H3K27ac peaks centered at a control ATAC midpoint. These peaks were selected independently of the developmental screen.

## Which genes change?

[97ex08](section_97ex08_gene_and_peak_amounts.R) combines integer calls within full spans before giving intervals equal weight. The [3,171 isolated coding genes at least 50 kb long · EC2 preview](../index.html#file/97_explanations/tables/amount_eligibility.tsv.gz) show +1.16 points of 5mCG and −1.15 of 5hmCG. At 16,127 H2AK119ub gain peaks both increase, by +2.52 and +0.60. [Total modified CG](tables/amount_summary.tsv) also contains untyped calls. The H share is 100 H / (M + H). Requiring a positive denominator in every adult pool removes 31 of 16,158 clean gain peaks. See [86](../86_chemical_balance/README.md) for the accounting identity and threshold sensitivities.

[97ex09](section_97ex09_two_parts_of_a_gene.R) instead requires at least ten shared CpGs on each side of the gain boundary. Only 1,263 of the [2,351 paired genes · EC2 preview](../index.html#file/97_explanations/tables/same_gene_membership.tsv.gz) also enter the 3,171-gene comparison. Average CpG percentages within each part, then compare the two parts of each gene. The mean 5hmCG change is +0.357 inside versus −1.361 outside. The difference is +1.718 points.

**The [introduction, line 215](../../discussion/astra-introduction.md#L215) combines two distinct checks.** [38k1](../38_gene_contacts/section_38k1_gain_and_rest.R) matches on control DNA in different pools from those used for testing. The 5hmCG difference falls to +0.676 and +0.736 across the two tests. Separately restricting both parts to accessible positions gives +0.121 in 645 genes. Restricting both to positions outside ATAC peaks gives +1.771 in 2,198 genes. [All 15 tests](tables/same_gene_effects.tsv) preserve these different populations. No joint control-DNA and accessibility match was reported. Neither restriction estimates a causal contribution.

[97ex10](section_97ex10_acquisition_fraction.R) starts with 2,922 genes having at least six 5 kb intervals and a usable normal granule RNA reference in [38f1](../38_gene_contacts/section_38f1_scale_population.R). [96gd01](../96_gene_development/section_96gd01_fixed_fifths.R) ranks genes by the external P20 H3K27ac signal. Among the 584 highest, 495 are in the full long-gene comparison, 259 in the paired comparison and 237 in both. [Check any gene · EC2 preview](../index.html#file/97_explanations/tables/activity_membership.tsv.gz).

- Over all their eligible bins, the mutant 5hmCG increase from P12 to adulthood is 14.412 points compared with 16.701 in controls. The [ratio of increases](tables/activity_fraction.tsv) is **86.29%**. Dividing adult levels alone gives 90.84%.
- Within the same 584 genes the two [local fifths · EC2 preview](../index.html#file/97_explanations/tables/activity_positions.tsv.gz) contain 2,441 bins each. The [5hmCG changes](tables/activity_changes.tsv) are −0.866 at high and −2.658 at low positions. The +1.792 difference includes +2.115 from changed typed amount and −0.323 from changed share. [Local terms](tables/activity_local_terms.tsv) are combined after calculation per position and per adult pool pair. The separate [96gd](../96_gene_development/README.md) analysis reports age and genotype intervals.

```r
genes <- read.delim("97_explanations/tables/activity_membership.tsv.gz")
subset(genes, name == "Kirrel3", select = c(gene_id, long_body, paired, tier))
inside <- read.delim("97_explanations/tables/same_gene_example.tsv.gz")
aggregate(change_8 ~ Up, inside, mean)
bins <- read.delim("97_explanations/tables/activity_positions.tsv.gz")
with(subset(bins, name == "Kirrel3"), table(local))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/76_97_explanations_README.log)

## What does each strand contribute?

1. [97ex01](section_97ex01_tissue_and_strands.R) follows the [same 24 adult donors](tables/adult_contributors.tsv) into eight pools in two assays. Four male pilot donors recur. The [control records](tables/control_markers.tsv) distinguish documented markers from unavailable checks. All 16,913,600 [merged count fields](tables/library_sums.tsv) reconcile at 211,420 sites across 16 evoC pools, including P12. [58c](../58_evoc/section_58c_strand_release.R) starts at the delivered strand extract. A strand swap would leave the sums unchanged.
2. [97ex02](section_97ex02_strand_slopes.R) fits the [first EM comparison · EC2 preview](../index.html#file/97_explanations/tables/first_em_sites.tsv.gz). In normal-gain regions the signed modification difference changes from 4.065 to 2.581 points per preference SD, [a 36.5% attenuation](tables/em_slopes.tsv). The four reductions in [the interpretation, line 52](../../discussion/astra-interpretation.md#L52) are **points per score SD**. The scale is that of one orientation in [57](../57_em/README.md). At fixed coverage across all pools, evoC shows −0.118 at P12 and −1.444 in adults. Under the per-pool rule, the control age increase mostly involves H, but the adult genotype effect mostly involves M. In mutants the M slope changes slightly **downward** with age, −0.070. [Chemical decomposition](tables/evoc_balance.tsv).
3. [97ex03](section_97ex03_preferred_strand.R) measures [oriented percentages](tables/em_preferred.tsv) at stronger, deeper-coverage sites. The preferred side falls by 3.57 points and the other by 0.37. On shared sites in both assays the average [correlation across CpGs](tables/strand_agreement.tsv) is only 0.072. In a separate [granule atlas comparison](tables/atlas_orientations.tsv), a jointly favored side carries the modified call in 2,578/3,828 discordances at normal gains and 249/579 at losses in the first screen. See [56q](../56_direction/section_56q_discordant_sites.R) for the two calls in one nucleus. They can come from different molecules.

## What do the other assays establish?

| Question | Evidence and limits |
|---|---|
| Do two DNA measures track the same signals? | [97ex11](section_97ex11_regional_predictors.R) computes both [correlation matrices](tables/regional_correlations.tsv). The Pearson comparison uses 85,645 regions, male pilot CAC, P13 PC1 and female DNA. The Spearman comparison uses 86,553 regions, adult PC1 and all adult DNA. Within-library H2AK119ub percentile changes correlate +0.423 with total and −0.055 with share. The [logged count version](../80_discordance/section_80e_regional_chromatin.R) gives +0.413 and −0.037. |
| Do distant contacts weaken where DNA stays similar? | [97ex12](section_97ex12_distant_contacts.R) uses [97d05](../97_contact_discussion/section_97d05_distant_contacts.R) and [97d07](../97_contact_discussion/section_97d07_DNA_coverage.R). All three mutant libraries fall below all controls in each of [four comparisons](tables/contact_preferences.tsv). [Only 427 of 430 windows](tables/contact_windows.tsv) contribute to the +0.092-point DNA change. Two lack common CpGs and one intersects a masked interval. |
| Does the activity gradient depend on a library multiplier? | [97ex13](section_97ex13_active_and_quiet.R) finds [four positive active-to-quiet contrasts](tables/ub_dates.tsv), averaging +0.494 log₂. The measured track offset of −0.276 cancels. It can include earlier processing as explained in [97c01](../97_chromatin_discussion/section_97c01_percentile_shift.R). The [decile trend](tables/ub_activity.tsv) includes one small reversal. |
| Do adult Tet transcripts decrease? | The [adjusted gene estimates](../97_rna_discussion/tables/tet_refits.tsv) in [97r08](../97_rna_discussion/section_97r08_tet_estimates.R) are all positive with intervals including zero. A lack of a measured decrease leaves catalytic activity unresolved. |
| Is normal acquisition sensitive to Dnmt3a deletion? | [97ex14](section_97ex14_external_deletion.R) uses [59dn01](../59_cerebellar_dnmt/section_59dn01_sparse_grid.R). The [external deletion changes](tables/deletion_means.tsv) are −34.60 in normal gains, −3.72 at stable sites, −32.66 in KR and −37.23 in Ac. These whole-cerebellum samples provide no Bap1-by-Dnmt3a interaction. |
| Which sites give the −13.67-point change? | [97ex15](section_97ex15_summit_changes.R) follows [44g](../44_valleys/section_44g_segment_fate.R) and [44m](../44_valleys/section_44m_library_averages.R). [143–145 RING1B summits](tables/summit_levels.tsv) selected by the early-only low state have a +0.60-point P12 effect and −13.67 in adults. DNA uses 401 bp. [Focal chromatin](tables/summit_chromatin.tsv) compares 1,001 bp to flanks. |
| Does H3K36me2 level give the same result as change? | [97ex16](section_97ex16_h3k36me2_context.R) finds a [2.56-point interaction](tables/k36_interactions.tsv) on the earlier typed M+H scale using fifths of level and −0.04 for fifths of change. In thirds of level the CAC interaction falls from +2.55 to +0.025 after balancing other responses, then to −0.132 with additional second moments. See [34x1](../34_regional/section_34x1_four_group_matching.R) for the failed fifths and [34x2](../34_regional/section_34x2_balanced_interactions.R) for genomic intervals. |

## What the examples can and cannot show

- [97ex17](section_97ex17_published_targets.R) adds the [transcribed counts](support/conway_panel_b.tsv) inside the green circle in [Conway et al. Figure 1B](https://pmc.ncbi.nlm.nih.gov/articles/PMC8428331/figure/fig1/). The [2,291 targets](tables/conway_targets.tsv) refer to tagged BAP1 in mouse ESCs. The count is a figure reconstruction. No gene list was recovered from the diagram. A separate [ESC reanalysis](../27_esc/README.md) concerns other signals.
- [97ex18](section_97ex18_illustrative_marginals.R) works through the [counts](tables/example_amount.tsv), [product](tables/example_product.tsv) and [strand examples](tables/example_strands.tsv) with invented values. Given unbiased marginal frequencies of 60% and 40% in the same underlying population, the proportion of asymmetric duplexes can be [20% through 100%](tables/example_bounds.tsv). Both [endpoint examples](tables/example_configurations.tsv) have the same gap. A smaller marginal gap does not identify a lower asymmetry rate.
- [97ex19](section_97ex19_illustrative_interactions.R) uses the [hypothetical four means](tables/example_interactions.tsv). Subtracting the reference Bap1 effect from the residual effect gives −15 points in the CG example and −1.5 in the CAC example. **Statistical strength cannot be inferred from four means without uncertainty.** The [proposal, line 126](../../discussion/DNTM3A1-experiment.md#L126) overstates the CAC example. The analogous [symbolic contrast](tables/example_coefficients.tsv) has no measured values here.

### Historical range

[The original valleys text](../../investigations/valleys/README.md#L28) gives the four estimates as −14.22 to −13.28. The first assignment gives **−13.27479552063677**. Direct rounding gives **−13.27**. [97ex20](historical/section_97ex20_old_summit_label.R) shows how rounding twice can yield the older label, without identifying the original display procedure. The [four labels](historical/summit_labels.tsv) change at one endpoint. The [mean, directions and interaction](historical/summit_label_impact.tsv) do not change. Skip this historical section for routine analysis.

## Execution

Run the command at the top of each script from `research/R`. With the supplied chapter products the calculations and graph work on a laptop with [the documented packages](../documentation/execution.md). Full upstream counts and assays require the EC2 inputs in their linked guides.

- Run 01 before 02 and 11, then 12 after 11. Run 03 directly from the saved atlas and strand data.
- Run 04 → 05 → 06 and 04 → 05 → 21. Run 07 independently. The plotted data in [centers.tsv](figures/centers.tsv) can also be opened alone.
- Run 08 → 09 → 10. The second and third sections use the [38](../38_gene_contacts/README.md) saved sites and [96gd](../96_gene_development/README.md) ranking.
- Run 13, 14, 15, 16 and 17 separately. The two illustrative calculations 18 and 19 are independent.

[Agreement, original versions and unresolved limits](../verification/rna/97_explanations.md) · [All measured claims](../verification/rna/97ex_claims.tsv) · [Published and hypothetical checks](../verification/rna/97ex1720.tsv).
