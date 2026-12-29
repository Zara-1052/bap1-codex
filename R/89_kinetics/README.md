# 89. Can a slower trajectory explain high adult 5hmCG?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/89_kinetics/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Project contents](../README.md) · [Two-panel comparison](figures/paths.pdf) · [Five reported groups](tables/reported_groups.tsv) · [Original versions and checks](../verification/contacts/89.md)

In windows where control DNA loses modification, the adult mutant mean is **22.33% 5hmCG**. This exceeds the control means at both measured ages. A linear interpolation between those ages would miss a transient intermediate. Could a curved trajectory reach the adult mutant value if the mutant had advanced a smaller fraction of the way?

Start with [89d](section_89d_overshoot.R) and [its four input rows](tables/endpoints.tsv) for `direction == "loss"` and `selection == "at_least_20"`. Work through one prediction before comparing models. The typed sum T is M + H, where M is 5mCG and H is 5hmCG, both as percentages of measured CpGs. U is the remaining percentage. It can include unresolved modifications. The control screen used **all classified modified calls**, including those without an M or H type.

![Three trajectories and held-out predictions](figures/paths.png)

## What information did each model use?

| Adult mutant data used in the calculation | Linear 5hmCG | Two-step 5hmCG | Three-step 5hmCG |
|---|---:|---:|---:|
| Observed T determines when to stop | 17.55% | 21.57% | Varies with the [return rate](tables/return_flow.tsv) |
| Both T and H determine the path | | | 22.33% by construction |
| Timing learned on other chromosomes in the opposite sex | 17.54% | 21.56% | |

The two-step calculation uses loss of M to feed H and allows H to leave the typed sum. The control P12 and adult means determine the rates. Starting from the P12 mutant composition, the path reaches the mutant adult total at a fraction 0.740 of the control interval. The remaining error in H is +0.759 percentage points, with a [chromosome omission interval · plain TSV](../reading/tables/89_kinetics/tables/comparison.tsv) from +0.578 to +0.940. A separate U → M → H path for normally gaining sites reaches its target at 0.918. See [the two directions](tables/timing_choices.tsv).

The predictions in held-out pools show why the common time fraction is inadequate. With lower mutant H3K27ac, the two-step model underpredicts H by 4.61 points. With higher H3K27ac it **overpredicts** H by 1.85 points. The same reversal appears for the total. Effects are group averages across distinct mice at two ages. Cell composition, changing rates and multiple histories can all alter the mean. These calculations cannot identify an enzyme, a single-cell path or the number of days of delay.

## Follow a measurement

1. [89a](section_89a_window_members.R) reconstructs the four screens and traces [five CpGs at chr19, 3,692,500–3,693,000](tables/example_window_sites.tsv) through all [16 libraries](tables/example_window_means.tsv). Positions are zero-based and the right boundary is excluded. The first screen uses the two P12 controls with suffix 1 and the two first-batch adult controls. Only the reserved P12 pair and adult batch, plus their matched mutants, supply its outcomes. Changing the screening assignment reuses animals.
2. Section [45a](../45_acquisition/section_45a_windows.R) supplies tiles and masks, [45f](../45_acquisition/section_45f_annotate.R) their annotations and [45h](../45_acquisition/section_45h_signal_profiles.R) the continuous signal. Of 1,478,795 clean tiles with at least five common CpGs and a clear 4 kb neighborhood, 15,601–16,400 lose and 80,315–84,860 gain at least 20 points in the control screen. The [filters](window_sets.R) also vary the threshold, adult level, 5hmCG direction, depth, visibility, chromatin and proximity to starts and islands. Four peak sets impose no age threshold.
3. [89b](section_89b_endpoints.R) sums [chromosome measurements · EC2 preview](../index.html#file/89_kinetics/tables/composition_chrom.tsv.gz) and divides by the number of windows in each pool. Each window averages site percentages. Each pair of sexes and each assignment receives equal weight. Inspect [group eligibility](tables/support.tsv), the [64 main pool means](tables/composition_pools.tsv) or [all pool means including omissions · EC2 preview](../index.html#file/89_kinetics/tables/pool_means.tsv.gz). Keep discovery and evaluation roles distinct using [45b](../45_acquisition/section_45b_age_changes.R) and [its assignment table](../45_acquisition/tables/age_roles.tsv).

To inspect one membership without loading the individual sequencing counts, run from `research/R`.

~~~r
members <- readRDS("89_kinetics/tables/members.rds")
loss <- members$chr19[["11"]]$loss
3692500L %in% loss$at_least_20
3692500L %in% loss$ac_down
head(setdiff(loss$at_least_20, loss$ac_down))
~~~

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/72_89_kinetics_README.log)

## Follow a prediction

| Question | Calculation | Saved result |
|---|---|---|
| How much can untyped calls or recovery errors change H? | [89c](section_89c_measurement_sensitivity.R) applies [47u control estimates](../47_progression/section_47u_control_rates.R) separately before averaging | [Control matrices](tables/matrices.tsv) · [pool states · EC2 preview](../index.html#file/89_kinetics/tables/states.tsv.gz) · [error ranges](tables/measurement_limits.tsv) |
| What does the adult difference measure? | [89d](section_89d_overshoot.R) decomposes H into amount and share, then fits the loss example | [Amounts](tables/loss_components.tsv) · [predictions](tables/loss_example.tsv) |
| Does the algebra recover known rates? | [89e](section_89e_trajectory_checks.R) compares the [closed form](two_steps.R) to numerical integration | [Known rates](tables/known_rates.tsv) · [240 further cases](tables/simulated_rates.tsv) |
| What happens under alternate definitions or exclusions? | [89f](section_89f_sensitivity.R) applies [the model](compare_composition.R) and [19-autosome intervals](../45_acquisition/genomic_intervals.R) | [All models · plain TSV](../reading/tables/89_kinetics/tables/comparison.tsv) · [omissions · EC2 preview](../index.html#file/89_kinetics/tables/omissions.tsv.gz) · [assignments and sexes · EC2 preview](../index.html#file/89_kinetics/tables/by_group.tsv.gz) |
| Can another group supply the time fraction? | [89g](section_89g_predict_adult.R) uses four of five [chromosome sets](tables/chromosome_folds.tsv) in the opposite sex | [Training](tables/training.tsv) · [pool inputs · EC2 preview](../index.html#file/89_kinetics/tables/prediction_inputs.tsv.gz) · [local rates](tables/target_rates.tsv) · [predictions · EC2 preview](../index.html#file/89_kinetics/tables/heldout_predictions.tsv.gz) · [failures](tables/ineligible.tsv) |
| How are prediction errors combined? | [89h](section_89h_prediction_errors.R) weights by window count within a sex and assignment, then equally across complete assignments | [Support](tables/prediction_support.tsv) · [errors · plain TSV](../reading/tables/89_kinetics/tables/assignment_errors.tsv) · [summaries](tables/heldout.tsv) |
| What if modification can return? | [89i](section_89i_return_flow.R) varies one unmeasured rate, [refitting the other two](return_flow.R) | [Both starting values](tables/return_fits.tsv) · [251 times per fit · EC2 preview](../index.html#file/89_kinetics/tables/return_grid.tsv.gz) · [crossings](tables/return_flow.tsv) |
| Can the mutant endpoint determine an exact example? | [89j](section_89j_exact_path.R) uses the H measurement again | [Fitted rates](tables/exact_example.tsv) · [paths](tables/figure_paths.tsv) |
| What is drawn? | [89k](section_89k_paths_figure.R) uses matching loss definitions in both panels | [Labels](tables/path_labels.tsv) · [observed points](tables/observed_points.tsv) · [prediction points](tables/prediction_points.tsv) · [PDF](figures/paths.pdf) |
| Why do similar values differ in the report? | [89l](section_89l_timing_choices.R) separates held-out predictions and endpoint-conditioned fits | [Timing choices](tables/timing_choices.tsv) · [reported groups](tables/reported_groups.tsv) |

The ATAC loss peaks without an age requirement deserve particular attention. The control typed sum falls by 5.88 points, while the mutant sum rises by 3.89. The simple loss curve cannot reach the observed mutant total from that starting level. See the first example in 89f and [the related dyad question](../../investigations/dyads/README.md). Nine of the 72 return-flow scenarios miss the mutant total during the age interval. All nine involve gain windows with lower H3K27ac.

## How to run and what to revisit

From `research/R`, each file starts with its own command. Use `Rscript 89_kinetics/section_89d_overshoot.R` to begin with the stored endpoint table. For the full data path, use [the EC2 environment](../documentation/execution.md), run 45a, 45b, 45f, 45h and 47u with their prerequisites, then 89a–d, 89f–l. The one-window example needs [01 counts and common sites](../01_measurements/README.md). [89e](section_89e_trajectory_checks.R) is an independent numerical test.

With saved tables, 89b–d and 89f–h run on the Mac with R, data.table, dplyr and tidyr. For 89k–l also use ggplot2, patchwork and Cairo. Sections 89i–j use Matrix and the SciPy numerical optimizer via reticulate. Section 89e needs the original NumPy generator to reproduce the draws. Set `RETICULATE_PYTHON` before opening an alternative environment. The [verification record](../verification/contacts/89.md) gives the exact versions used here.

A changed DNA or chromatin filter starts at 89a. A different handling of assay errors starts at 89c and affects 89f and the sensitivity in 89l. Changing the time partitions starts at 89g and requires 89h, k and l. Changing the return-flow assumptions starts at 89i and affects 89j–l. The main return-flow scenarios use the typed means directly from 89b.

## Exploratory history

The [first proposal](../../investigations/kinetics/predictions.md) followed inspection of the [45d residuals](../45_acquisition/section_45d_shortfall.R). [89d2](historical/section_89d2_first_example.R) recovers [that earlier example](historical/initial_example.tsv) from clean 500 bp tiles before requiring a clear 4 kb neighborhood. The stricter mask changes the error by −0.00047 points. The plan also mentioned site-level overshoot and external temporal strata. The archived fit addressed group means. It cannot establish how many individual sites would pass through the same intermediate.

The [early numerical failure](historical/section_89e2_matrix_failure.R) was a diagnostic. With nearly equal rates, a triangular matrix exponential missed the conserved total by about 0.00076 point in the loss case. The [two alternative evaluations](historical/triangular.tsv) agree with the closed form. Both historical sections are outside the recommended run order.
