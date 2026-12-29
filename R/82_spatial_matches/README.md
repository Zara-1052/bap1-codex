# 82 · Where does the response to each histone mark appear?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/82_spatial_matches/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the contrasts · EC2 preview](../index.html#file/82_spatial_matches/tables/effects.tsv.gz). Filter to `main`, `group` and `control`. All four groups are H3K27ac peaks in control cerebellum with an ATAC center. Adult changes in this table are mutant minus control in percentage points, comparing the same genomic regions and cytosine support within each group.

| Adult change | Neither | U | A | Both |
| --- | ---: | ---: | ---: | ---: |
| Total modified CG at the core | +1.79 | +1.46 | +5.24 | +4.97 |
| Total modified CG 1–2 kb away | +2.20 | +3.37 | +4.82 | +6.03 |
| Total modified CG 3–12.5 kb away | +0.61 | +1.51 | +1.86 | +2.85 |
| Protected CAC at 1–2 kb | +0.19 | +2.23 | +1.90 | +5.75 |

**A** denotes H3K27ac loss of at least 0.5 log₂ units, **U** H2AK119ub gain of at least 0.5. For a single-mark response the absolute change of the other mark is below 0.15. The **Both** group meets both large-change criteria. The **Neither** group shows absolute changes below 0.15 for both marks. The [80m classification](../80_discordance/section_80m_opposing_signals.R) includes a second percentile-based rule. These are changes in relative chromatin signal.

The extra core increase associated with A is +3.45 [1.69, 5.21] points compared with neither. Comparing both versus U gives +3.51 [2.63, 4.39]. The original [prediction](../../investigations/discordance/plan.md) of a larger **outer** increase for U than A did not hold. At 3–12.5 kb A exceeds U by +0.35 [−0.10, +0.80] points. The intervals omit chromosomes with fitted weights fixed. The [first descriptive profiles](../81_joint_sites/README.md#before-and-after-matching) prompted [additional comparisons](../../investigations/discordance/comparisons.md).

## Why three sets of dates?

1. [82a](section_82a_reserve_collections.R) assigns dates separately to selection, calibration and testing. A common date for the two assays has to play the same role. [Twenty-four allocations](tables/rotations.tsv) contain nine distinct selection combinations. The [library map](tables/roles.tsv) shows each role.
2. [82b](section_82b_balance_features.R) measures [control features](response_design.R) with one DNA half for calibration. For raw counts it adds a half fragment before converting to CPM. For tracks it adds 0.05 after averaging signals. These offsets differ from the aggregate ratios in 81i.
3. [82c](section_82c_four_responses.R) follows the [first 3,402 rows · EC2 preview](../index.html#file/82_spatial_matches/tables/first_model.tsv.gz) through the [entropy calculation](entropy_balance.R). Equal mass is required in each group. Penalizing squared differences between the standardized group means trades exact balance for more even weights. Inspect the [50 residual differences](tables/first_means.tsv) and [effective sizes](tables/first_support.tsv). A site carrying weight 0.03 contributes as much as 30 sites carrying 0.001 each.
4. [82d](section_82d_match_collections.R) repeats that fit under the eligibility masks in [81d](../81_joint_sites/section_81d_panel_eligibility.R). The `raw` model gives equal weights. `control` adjusts control levels, sequence and local annotation. `other_response` further conditions on several measured mutant changes. In [82e](section_82e_held_dates.R), the main A group averages 411 sites but an effective count of about 99. On held dates its full-peak H3K27ac falls 0.87 log₂ units and H2AK119ub rises 0.17. [Group summaries](tables/held_summary.tsv) · [Every allocation · EC2 preview](../index.html#file/82_spatial_matches/tables/diagnostics.tsv.gz) · [Per-feature gaps · EC2 preview](../index.html#file/82_spatial_matches/tables/balance_terms.tsv.gz)

## From one peak to a reported estimate

```r
source("82_spatial_matches/matched_weights.R")
w <- readRDS(balance_file("w","main","group"))
a <- subset(w, model=="control" & rot==0 & fold==0 & group=="A")
d <- panel_dna("core")
i <- match(a$row,d$row)
head(data.frame(row=a$row, weight=a$w, ctrl=d$T9[i], mut=d$T13[i]))
sum(a$w * (d$T13[i]-d$T9[i]))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/64_82_spatial_matches_README.log)

In this first rotation the first DNA half supplied control measurements. Thus the next female pair, offsets 9 and 13, measures the adult response. [82f](section_82f_held_dna.R) keeps [one complete example](tables/example_assignments.tsv) and [estimates with chromosomes omitted · EC2 preview](../index.html#file/82_spatial_matches/tables/assigned_profiles.rds). It calculates the modified fractions for each arm from weighted individual regions. The 5hmCG share is H divided by the sum of H and M after that averaging. T can also include untyped calls. [82g](section_82g_spatial_effects.R) calculates [named group and band differences](spatial_contrasts.R), averaging repeated estimates within each physical pair. Age comparisons use Welch uncertainty across the two independent sets of pools. The combined CH tracks supply no individual pool interval. [The earlier transfers](tables/previous_comparison.tsv) use a separate sex-specific assignment and reproduce 81h.

## How specific is that pattern?

- [82h](section_82h_condition_on_CAC.R) was suggested by the observed CAC changes. At 1–2 kb the additional total CG response in U compared with neither is +1.17 points using control adjustment, +1.18 when also matching on control CAC, and +0.22 [−0.30, +0.75] with mutant CAC change included. The two central A comparisons are then +2.78 and +1.89 points. Matching on a mutant outcome changes the population and the [held chromatin contrasts · plain TSV](../reading/tables/82_spatial_matches/tables/cac_balance.tsv). It cannot establish mediation. [Comparisons](tables/cac_comparison.tsv) · [All effects · EC2 preview](../index.html#file/82_spatial_matches/tables/cac_balanced_effects.tsv.gz)
- [82i](section_82i_pilot_comparisons.R) checks the [earlier four males](../81_joint_sites/section_81f_pilot_cytosines.R). Their two WGBS pairings in the original strata give opposite signs for the 1–2 kb CAC interaction, −2.62 and +10.79 points with equal interval weight. The corresponding pilot EM contrasts give +3.00 and +1.26. [Each pairing · EC2 preview](../index.html#file/82_spatial_matches/tables/pilot.tsv.gz) · [Both weighting choices](tables/pilot_interactions.tsv). Read `pair` as text so `02` retains its leading zero. These mice recur in the adult pools.
- [82j](section_82j_mark_concentration.R) compares a log ratio of aggregate signal with a mean of local log ratios. Use [the individual libraries · EC2 preview](../index.html#file/82_spatial_matches/tables/mark_by_library.rds) to see how a low denominator affects the latter. [Full set of changes · plain TSV](../reading/tables/82_spatial_matches/tables/mark_ratios.tsv) · [H3K36me2 examples](tables/ratio_labels.tsv). All-label comparisons ignore collection date and have a descriptive role. [83](../83_local_chemistry/README.md) tests whether different initial DNA levels could create the spatial pattern.

## Rerunning

From `research/R` use 82a → b → c for a single demonstration, then d → e → f → g. Section d uses the same design as c and can start directly after b. Run h after g. Run i after e and 81f, then j. The saved 81 measurements and [80m allocations](../80_discordance/tables/splits.tsv) allow local inspection. Use NumPy and SciPy from the documented environment for b–d and h, with one BLAS thread. The 82d script writes each population separately. [Exact comparisons](../verification/external/README.md#matched-regulatory-profiles) include all fitted rows and weights, both interval types and every pool value.
