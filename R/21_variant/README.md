# 21 • Which side of a regulatory region changes more?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/21_variant/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the distance figure](figures/scale.pdf). Its upper panels align the two sides of an independently chosen normal accessibility peak. The lower panels ignore peak positions and instead compare adjacent windows on a fixed grid. A uniform gain across a neighborhood disappears from both differences.

For each mark, subtract control from mutant on the right, repeat on the left and subtract the left shift from the right shift. A positive value means that the right side gained more, or lost less. Use one chromatin group to choose a side and another group to test whether that choice recurs. See the [single-site example](section_21d_orientation.R) and [selected and rejected sites · EC2 preview](../index.html#file/21_variant/tables/ub_2_to_5_kb_orientation.tsv.gz).

## Main observations

In 2–5 kb arms of normal lineage sites, the side with the larger H2AK119ub response has an average **−0.27 percentage point** 5mCG difference and a **+0.44 point** 5hmCG difference after balancing baseline features. For the classified sum it is +0.18. In wider 12.5–50 kb arms the 5mCG difference is +0.79. The [plotted values](tables/plot_arms.tsv) give the range over four combinations of chromatin and DNA splits. The four combinations reuse preparations. The two distance bands also represent different eligible populations.

Two questions help interpret that observation.

- Does a third set of libraries confirm the direction? In [21g](section_21g_third_split.R), an independent group of H2A.Z libraries supports the selected arm in aggregate. With baseline and concurrent chromatin changes balanced, the 501–2,000 bp comparison still associates a larger H2A.Z response with a smaller 5mCG effect. Inspect [all rotations · plain TSV](../reading/tables/21_variant/tables/z_held.tsv) and [which group served each role](tables/assignments.tsv).
- Does the shift help predict DNA differences elsewhere? The [chromosome holdouts](section_21i_prediction.R) test each term on unseen chromosomes. At 25 kb, adding H2AK119ub last to a model also containing regional RNA and PC1 increases held-out Q² by roughly 0.0123 for 5hmCG and 0.0011 for 5mCG. The [figure](section_21k_distance_figure.R) uses the adjusted model without the two regional predictors at every width. Keep that distinction when comparing it with the 25 kb estimates.

A predictive association cannot determine whether the histone shift causes the DNA change. A local difference also does not describe the average signal in both arms, or a change in total protein per cell. These tests evolved from an exploratory search. Neither the between-split ranges nor chromosome resampling controls the number of questions considered.

## Trace one calculation

| Section | Question and decision | Data to inspect |
|---|---|---|
| [21a](section_21a_identity.R) | Do 34 lab BAMs and signal tracks correspond on chr10 and chr19? | [Candidate rankings](tables/bam_matches.tsv), [run assignments](tables/splits.tsv), [older numbering](tables/historical/splits.tsv) and [changes](tables/reassigned_tracks.tsv). |
| [21b](section_21b_arms.R) | Do both sides meet common CpG support? | [Center IDs · EC2 preview](../index.html#file/21_variant/tables/centers.tsv.gz), [distances and eligibility](tables/support.tsv), [exclusions by chromosome](../index.html#dir/21_variant/tables/arms) and [measurement functions](arm_measurements.R). |
| [21c](section_21c_contrasts.R) | Which direction does each unselected measurement favor? | [Pool order](tables/dna_order.tsv) and [library-to-response calculations](arm_effects.R). Age and batch remain explicit. |
| [21d](section_21d_orientation.R) | Does selecting the strongest fifth generalize? | [Unweighted effects · EC2 preview](../index.html#file/21_variant/tables/oriented.tsv.gz), [split correlations](tables/panel.tsv) and [chromosome draws · plain TSV](../reading/tables/21_variant/tables/chromosome_draws.tsv). The [calculations](oriented_effects.R) include placebo, disjoint, high-signal, alternative-offset and minimum-CpG checks. |
| [21e](section_21e_balance.R) | Does the difference persist when the two sides look alike at baseline? | [Model and weights](arm_balance.R), [feature diagnostics · EC2 preview](../index.html#file/21_variant/tables/balance_checks.tsv.gz), [weighted effects](tables/balanced.tsv), [individual weights](../index.html#dir/21_variant/tables/weights) and the [separation study](section_21e_overlap_check.R). |
| [21f](section_21f_midpoints.R) | Do deduplicated mate midpoints tell the same story? | [Assigned intervals · EC2 preview](../index.html#file/21_variant/tables/raw_arm_sites.tsv.gz), [sample depth](tables/arm_sources.tsv) and [count matrices](../index.html#dir/21_variant/tables/raw_arms). |
| [21g](section_21g_third_split.R) | Can the training, baseline and validation libraries be kept separate? | [Three-role functions](three_roles.R), [membership and weights](../index.html#dir/21_variant/tables/rotations), [H2AK119ub · plain TSV](../reading/tables/21_variant/tables/ub_held.tsv), [H3K27ac · plain TSV](../reading/tables/21_variant/tables/ac_held.tsv), [ATAC · plain TSV](../reading/tables/21_variant/tables/atac_held.tsv) and [initial H2A.Z comparison · plain TSV](../reading/tables/21_variant/tables/historical/z_held_pilot.tsv). |
| [21h](section_21h_grid.R) | What remains away from chosen peak centers? | [Fixed-window definitions](grid_windows.R), [eligibility](tables/grid_n.tsv), [support and direct measurement checks](../index.html#dir/21_variant/tables/grid). [Regional-only repeat](section_21h_regional.R) after changing RNA or PC1. |
| [21i](section_21i_prediction.R) | What does each assay add to held-out accuracy? | [Design and prediction](grid_models.R), [holdout errors and slopes · EC2 preview](../index.html#file/21_variant/tables/grid_heldout.tsv.gz), [increments · EC2 preview](../index.html#file/21_variant/tables/grid_prediction.tsv.gz), [correlations](tables/grid_correlations.tsv) and [independent QR fits](tables/grid_direct.tsv). |
| [21j](section_21j_k36.R) | What if H3K36me3 is excluded, the H3K36me2 pair labelled 4 is restored, or both? | [Four definitions · EC2 preview](../index.html#file/21_variant/tables/histone_sensitivity.tsv.gz) and [differences for H2AK119ub · plain TSV](../reading/tables/21_variant/tables/k36_changes.tsv). |
| [21k](section_21k_distance_figure.R) | How do the two comparisons align across distances? | [Agreement](tables/plot_agreement.tsv), [oriented estimates](tables/plot_arms.tsv), [adjusted Q² increments](tables/plot_grid.tsv) and [rendered figure](figures/scale.png). |

## What changed and why?

**Numbering versus sequencing run.** The original H2A.Zac and H2A.Zub assignments split replicates after number 3. The corresponding runs crossed that boundary. Eight libraries move between groups in the corrected version. The H2A.Zac split correlation at 5–12.5 kb rises from 0.218 to 0.563 [on the same sites](tables/agreement_changes.tsv). The largest change in the weighted 5mCG effect is 0.055 points, with [no change in support decisions](tables/balance_changes.tsv). The [fixed-grid difference table · EC2 preview](../index.html#file/21_variant/tables/grid_changes.tsv.gz) shows that 310 of 4,160 individual incremental Q² estimates change sign with the corrected split. Read individual positive and negative increments with their magnitude and fold stability. This is separate from the comparison between implementations, which preserves both sets of results.

**Support.** At 12.5–50 kb, balancing *other responses* as well as control state leaves too little support for the H2AK119ub comparison. No outcome is reported for that specification. In [the diagnostic](../verification/chromatin/21e_separation.tsv), both implementations switch from Newton steps at iteration 22 on the unpenalized, separating model. Neither converges. Their final effective sizes differ, 57.02 versus 57.44, with both far below the 500 minimum. In another fit the largest residual is on a different feature at about 10⁻¹⁶. These numerical details do not change any of the 18 support calls. A [separate diagnostic replay](../verification/chromatin/21e_optimizer_replay.tsv) on the earlier labels generated in R reproduced the archived final iterates, including the failed fit, to 4.55 × 10⁻¹² in effective size using the original optimizer. The [penalized primary comparisons](../logs/chromatin/check_21e.3.log) reproduce both the original and corrected estimates.

## Execution

Run commands in the scripts' headers from `research/R`. Use the documented mariner environment, single-threaded BLAS and writable EC2 scratch for the large arm tables. In particular, use one new `BAP1_ARM_DIR` across the measurement and analysis stages. The large products can be regenerated from the stated inputs. Section 21k and inspection of the saved summaries and weights work on a Mac without the arm store.

```bash
export PATH=/data2/codex/work/environments/mariner_env/bin:$PATH
export TMPDIR=/data2/bap1-r/work/chromatin
# Keep BAP1_BINS from 02b. The default below is its project-local output.
export BAP1_BINS="${BAP1_BINS:-$PWD/02_chromatin_signals/bins}"
export BAP1_ARM_DIR=$(mktemp -d "$TMPDIR/arms.XXXXXX")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
Rscript 21_variant/section_21a_identity.R
Rscript 21_variant/section_21b_arms.R
Rscript 21_variant/section_21c_contrasts.R
Rscript 21_variant/section_21d_orientation.R
Rscript 21_variant/section_21e_balance.R
Rscript 21_variant/section_21e_overlap_check.R
Rscript 21_variant/section_21f_midpoints.R
Rscript 21_variant/section_21g_third_split.R
Rscript 21_variant/section_21h_grid.R
Rscript 21_variant/section_21i_prediction.R
Rscript 21_variant/section_21j_k36.R
Rscript 21_variant/section_21k_distance_figure.R
```

Use [20a and 20f](../20_fragments/README.md) for the BAM key and ATAC assignments. With `BAP1_PAIR_DIR` set to a fresh 20b output, 21f uses the regenerated fragments. The completed run used that route. Section 21b reads [01b CpGs](../01_measurements/section_01b_common_cpg.R) and the [02b 50 bp signal grid](../02_chromatin_signals/section_02b_signal_grid.R) under `BAP1_BINS`, anchored at the [40a peak definitions](../40_spatial/section_40a_nested_windows.R) and [42 lineage sites · EC2 preview](../index.html#file/42_lineage/tables/anchors.rds). The first run used the supplied anchors. Switching to the rebuilt definitions recovered [every included arm and every exclusion](../logs/chromatin/check_connected_arms.1.log). Fixed grids start from [03b tiles](../03_regions/section_03b_measure_intervals.R). During the first pass the RNA table was supplied. The [regional-only repeat](../logs/chromatin/check_21h.rna.1.log) replaced the affected fields using all 14 new 25 kb RNA count columns from [34_regional · EC2 preview](../index.html#file/34_regional/tables/rna_bin_counts.tsv.gz). The direct 21h route now uses the same updated table.

Change an anchoring distance in [arm_measurements.R](arm_measurements.R) and repeat 21b–g and 21k. A split or response change affects 21c–k. Changes confined to balance affect 21e and 21g and the relevant plot panel. A new fixed width requires 21h, 21i and 21k. Repeat 21j as well if that width belongs to the H3K36 sensitivity set.

## Evidence of agreement

- [21a](../logs/chromatin/check_21a.1.log) checked 2,312 candidate identities. [21b](../verification/chromatin/check_21b.R) compared all 3,450,734 anchored windows and 224 columns exactly. For 1,524,232 eligible pairs there were [ten small residuals](../verification/chromatin/21c_records.tsv) in the stored response fields, largest 3.73 × 10⁻⁹ with no change of sign. [21d](../logs/chromatin/check_21d.1.log) recovered the 1,656 oriented rows under each partition.
- [21f](../logs/chromatin/check_21f.1.log) matched 82,663,504 raw arm counts. [21g](../logs/chromatin/check_21g.1.log) recovered 1,920 estimates or intentionally empty cells plus the 96 pilot rows.
- [21h](../logs/chromatin/check_21h.3.log) matched eligible rows in all 190 chromosome and width combinations. The final grid has 497 numerical differences among 525,710,445 measured fields, maximum 7.63 × 10⁻⁶. One near-zero P12 control difference is 2.78 × 10⁻¹⁷ versus zero [at chr3, start 33,232,000](../verification/chromatin/fields/21h_records_chr3.tsv). No membership or directional decision used that sign.
- The first grid fit failed its numerical bound. In a [400 kb diagnostic](../verification/chromatin/21i_math_comparison.tsv), taking a double-precision logarithm before casting to single precision changed the fit by 1.57 × 10⁻⁷. Direct evaluation of the source's float32 logarithm removed this difference. NumPy supplies this elementary operation and the original random generator. The statistical model is in R. [Both complete holdout comparisons](../logs/chromatin/check_21i.2.log) and the [H3K36 sensitivity and plotted values](../logs/chromatin/check_21jk.1.log) then passed the original bounds.

For chronology, see the [asymmetry investigation](../../investigations/asymmetry/README.md) and [independent-group extension](../../investigations/variant/README.md).

The original signal and asymmetry caches were retired after the first comparisons. The [replay instructions and results](REPLAY.md) show how we repeated the 21b, 21c, 21e and 21h checks. Rebuilt signals from 02b restored every archived checksum for the 57 reference Parquets. The same 173 comparison reports and all support decisions were recovered. A [second calculation in R](REPLAY.md#can-r-also-reproduce-the-superseded-numerical-release) isolated the order of addition and elementary log₂ function. With that arithmetic and the historical Parquet writer, [all 76 run- and number-based files](../verification/chromatin/history/serialization/run1/complete_releases.tsv) matched their archived byte counts and digests. The main R estimates remain unchanged.

## Why the first balancing run stopped

[21e2](section_21e2_first_failure.R) uses the saved 21e number-split weights and diagnostics. The [first program](../verification/chromatin/history/edits/830ca14896.diff) stopped when any weighted feature difference reached 0.005 in magnitude. It printed [44 complete panels](../verification/chromatin/history/check_arms/printed_values.tsv) before failing at model 223 of 240. With 12.5–50 kb H2AK119ub arms, chromatin split A, test DNA batch B and adjustment for other marks, [H2A.Zac had a residual of 0.01019](tables/historical/first_attempt/first_residuals.tsv). The effective size was 83.46 among 32,726 pairs. This is the penalized fit that triggered the subsequent overlap investigation.

The [later rule](tables/historical/first_attempt/models.tsv) preserved the diagnostics and required both a minimum of 500 effective pairs and 2% of the selected population. Two models in the other chromatin split met the earlier balance rule but failed the new effective-size requirement. The final number-split result supplied 708 supported values and left 12 empty. The [first attempt](../../logs/asymmetry_balance.log) terminated before writing the summary tables. Rows marked “not reached” in the [outcome table](tables/historical/first_attempt/outcomes.tsv) are reconstructed from the complete run.

The [verification](../logs/chromatin/check_21e2.2.log) recovers every printed value from the initial 660 effects, all 240 model decisions and [840 displayed prediction increments](../verification/chromatin/history/check_arms/printed_increments.tsv) across the 25 kb trial and both complete split definitions. The first [comparison of display precision](../logs/chromatin/check_21e2.1.log) exposed a binary representation difference at 31763.384591. Formatting the six decimal places exactly as printed resolved it. This optional section can run after 21e on the transferred tables.
