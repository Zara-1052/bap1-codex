# Four-group analysis on real measurements

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_methyl/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [scientific sections](README.md) consume generated measurements. The comparison programs separately use the released tables and isolated replays. Start with [the original derivation](../../investigations/polycomb/joint_methyl.md) and [the independent 29l0–5 inputs](../29_polycomb/README.md). Full FASTQ recovery was unavailable for some of the [fragment preparation](../20_fragments/README.md). This qualification applies to all assays using those preparations. Library IDs, retained fragment counts, selected positions and all downstream models were checked independently.

## What matched

* [Median](../verification/chromatin/29mr01_median_weights_by_split.tsv) and [zero](../verification/chromatin/29mr01_zero_weights_by_split.tsv) thresholds, 2,737,152 class checks across 576 fits and exact positive supports agree. Largest individual probability gap 2.43 × 10⁻¹⁶. The additional [direct H2AK119ub models](../verification/chromatin/29mr_direct_weights_by_split.tsv) agree at all 1,368,576 assignments against source execution on the [ub replay](../29_coding/UB_REPLAY.md). There is no archived direct answer.
* Comparing the two earlier selection rules verified 4,680 effects. All 988 effects of the five disjoint models, the 420 spatial contrasts, 78 gene-by-age summaries, 546 gene scores, the model rankings and ascertainment decisions agreed. The historical [spatial procedure](../../investigations/polycomb/earlier/methyl_disjoint/methyl_disjoint_test.py) unpacked three values when four were returned. The isolated replay stops there. The first 195 pooled estimates, 352 samples and 819 rotation checks already match exactly. The corrected run supplies 210 main spatial comparisons and 768 area-by-sample values. The optional direct run has another 210 and 768.
* [The initial R verifier](../../investigations/polycomb/earlier/methyl_validate/first.R) stops at the same RNA join as [logged originally](../../investigations/polycomb/logs/methyl_validate_R.log). Of 4,752 sites, [119 character keys](../29_polycomb/tables/methyl/connected/rna_bin_keys.tsv) failed when numbers printed in scientific notation. Explicit integer starts restore all 119. No estimate was emitted by the failed program. [The rerun](../logs/chromatin/29mr_perm.1.log) reproduced every final statistic exactly. The generated R data independently gave the same label ranks, the largest difference across [11,232 relabeled estimates](../verification/chromatin/29mr08_by_labeling.tsv) was 2.67 × 10⁻¹⁵. The 248 frequency records and 372 comparisons recover the same event counts and undefined intervals. The paired-reference results cover all 156 adult comparisons. No all-age genotype model is claimed.
* All 4,608 [H3K36me3 sensitivity fits · plain TSV](../reading/tables/verification/chromatin/29mr12_by_fit.tsv) have identical group assignments, filter decisions and support. Maximum single probability error 4.03 × 10⁻¹⁶ across 12,699,648 observations. [Solver details](../verification/chromatin/29mr15_solver_differences.tsv) separate native R optimization from the original SciPy BFGS and refinement. The isolated source reproduces all 2,749 initial precision stops and the largest weight correction of 2.88 × 10⁻⁹. Native R BFGS reported none and post-refinement imbalance was at most 3.00 × 10⁻¹⁵. Recalculating 450 mean-log comparisons directly from observed counts gave at most 3.65 × 10⁻¹⁵ error against the generated library fits.
* [The earlier public subset test](../../investigations/polycomb/earlier/tri_identity/methyl_tri.py) tries to fit residual variance after subtracting two identical results. Both populations stop in the same assertion in isolated execution. The corrected comparison omits the undefined intervals and checks the identity. A first translation using longer accumulation in the repeated fit produced a [rounding residual](../verification/chromatin/29mr13_rowmeans.tsv) of at most 2.09 × 10⁻¹⁷ in probabilities. Using the 29l2 summation order [restores exact zero](tables/unchanged_public_coverage.tsv). The other 4,030 effects and 855 paired contrasts agree. Differences in interval calculations stay below 1.14 × 10⁻¹¹.
* The [input probe](../verification/chromatin/29mr11_types.tsv) has all 507 fields in order and the same 42 partially missing columns. The R logical type preserves the nullable historical flag. Verified 76,032 individual near tiles, 28,512 band entries and 4,752 combined near records, maximum regional difference 8.53 × 10⁻¹⁴. [Original 48](tables/flank_counts_initial_inventory.tsv) and [expanded 60](tables/flank_counts_ub_inventory.tsv) library panels agree at all 17,748 intervals. The registered RDS and source Parquet digests refer to their own encodings.
* Both [four-panel displays](figures/methyl_groups.pdf) and the [original](../../investigations/polycomb/figures/methyl_groups.pdf) were inspected. Only the new PDF and PNG were generated. The values, limits, sample coordinates, order and labels are preserved. Panel C uses plain decimal ticks, and the two upper panels each repeat the color key.

## Reproduction

Use `research/R` in the installed mariner_env. Run the R sections using the header commands. In the measured run 29mr12 used four workers via `BAP1_WORKERS=4` with single-threaded BLAS. The shared 29l2 and 29mr12 optimizers are implemented in R. NumPy through the astra environment supplies the stored-type decoder and the historical multinomial draws from 19 autosomes. Verified [the 3,000 multiplicity rows · EC2 preview](../index.html#file/29_methyl/tables/chromosome_draws.rds) and whole-chromosome reductions against the source intervals. These are regenerated draws, using the original NumPy procedure. There was no separately stored assignment file to replay.

Section logs by number

[01](../logs/chromatin/29mr01.1.log) · [02](../logs/chromatin/29mr02.1.log) · [03](../logs/chromatin/29mr03.1.log) · [04](../logs/chromatin/29mr04.1.log) · [05](../logs/chromatin/29mr05.1.log) · [06](../logs/chromatin/29mr06.1.log) · [07](../logs/chromatin/29mr07.1.log) · [08](../logs/chromatin/29mr08.1.log) · [09](../logs/chromatin/29mr09.1.log) · [10](../logs/chromatin/29mr10.1.log) · [11](../logs/chromatin/29mr11.1.log) · [12](../logs/chromatin/29mr12.2.log) · [13](../logs/chromatin/29mr13.2.log) · [14](../logs/chromatin/29mr14.1.log) · [15](../logs/chromatin/29mr15.1.log) · [16](../logs/chromatin/29mr16.1.log) · [17](../logs/chromatin/29mr17.2.log) · [18](../logs/chromatin/29mr18.2.log) · [19](../logs/chromatin/29mr19.1.log) · [20](../logs/chromatin/29mr20.2.log)

The [comparison functions](../verification/chromatin/four_marks.R) require exact discrete values and positive supports. The threshold check allows 10⁻¹² for medians. Weights and means allow 10⁻⁹, effective sizes add 10⁻¹⁰ relative for reciprocal squared sums. Interval endpoints allow 10⁻⁸ plus 10⁻⁹ relative for the t quantile and linear fit. Inspect field-level maxima and crossings in [fields](../index.html#dir/verification/chromatin/fields).

Use a fresh private EC2 directory under the translation workspace for `BAP1_FOUR_REPLAY`, a separate writable private `TMPDIR` and the completed `BAP1_UB_REPLAY`. The [replay program](../verification/chromatin/replay_29mr.py) imports original functions only from scratch copies, writing site labels and positive weights outside the delivery. It leaves the study read-only. Run the astra Python executable on the PATH. The `_2` suffix separates successful K36me3 replays from the first attempt, whose output guard caught a repeated gene roster write. The repeated roster must match byte for byte. The [historical failure log](../logs/chromatin/replay_29mr.history.1.log) contains the expected exceptions.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for part in counts direct median zero history draws
do
  BAP1_FOUR_STEP=$part python verification/chromatin/replay_29mr.py
done
export BAP1_FOUR_SUFFIX=_2
for part in tri_genes tri_main
do
  BAP1_FOUR_STEP=$part python verification/chromatin/replay_29mr.py
done
Rscript verification/chromatin/replay_29mr_labels.R
Rscript verification/chromatin/check_29mr01_02.R
Rscript verification/chromatin/check_29mr_direct.R
Rscript verification/chromatin/check_29mr03_06.R
Rscript verification/chromatin/check_29mr07_11.R
Rscript verification/chromatin/check_29mr12.R
Rscript verification/chromatin/check_29mr13_15.R
Rscript verification/chromatin/check_29mr16_18.R
Rscript verification/chromatin/check_29mr19_20.R
```

[Draws](../logs/chromatin/replay_29mr.draws.1.log) · [Counts](../logs/chromatin/replay_29mr.counts.1.log) · [Direct](../logs/chromatin/replay_29mr.direct.1.log) · [Median](../logs/chromatin/replay_29mr.median.1.log) · [Zero](../logs/chromatin/replay_29mr.zero.1.log) · [Genes](../logs/chromatin/replay_29mr.tri_genes.2.log) · [Sites](../logs/chromatin/replay_29mr.tri_main.2.log)

| R verification | Evidence |
|---|---|
| [01–02](../verification/chromatin/check_29mr01_02.R) | [Check log](../logs/chromatin/check_29mr01_02.2.log) |
| [–direct](../verification/chromatin/check_29mr_direct.R) | [Check log](../logs/chromatin/check_29mr_direct.1.log) |
| [03–06](../verification/chromatin/check_29mr03_06.R) | [Check log](../logs/chromatin/check_29mr03_06.3.log) |
| [07–11](../verification/chromatin/check_29mr07_11.R) | [Check log](../logs/chromatin/check_29mr07_11.1.log) |
| [12](../verification/chromatin/check_29mr12.R) | [Check log](../logs/chromatin/check_29mr12.2.log) |
| [13–15](../verification/chromatin/check_29mr13_15.R) | [Check log](../logs/chromatin/check_29mr13_15.1.log) |
| [16–18](../verification/chromatin/check_29mr16_18.R) | [Check log](../logs/chromatin/check_29mr16_18.1.log) |
| [19–20](../verification/chromatin/check_29mr19_20.R) | [Check log](../logs/chromatin/check_29mr19_20.2.log) |

