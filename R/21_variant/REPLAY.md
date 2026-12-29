# Recheck the archived comparisons for chapter 21

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/21_variant/REPLAY.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The lab retired the large measurement cache after the first checks. [21b](section_21b_arms.R), [21c](section_21c_contrasts.R), [21e](section_21e_balance.R) and [21h](section_21h_grid.R) do their calculations in R. Here is how to recreate the original files independently for comparison. No reader needs the retired files or a saved scratch directory from a previous run.

## Inputs on each side

| Comparison | R calculation | Source replay |
|---|---|---|
| 21b | [New lineage and peak centers](../20_fragments/site_inputs.R), 01b sites and 02b signal arrays | [Archived center list](../../investigations/asymmetry/results/centers.tsv.gz), original CG files and the same 02b signal arrays. [Check](../verification/chromatin/check_21b.R) compares the center keys separately. |
| 21c | R 21b measurements and [21a sequencing-run splits](section_21a_identity.R) | Rebuilt original anchored arms and archived [track matches](../../investigations/variant/results/bam_matches.tsv) and [library metadata](../../investigations/variant/results/bam_metadata.tsv). [Check](../verification/chromatin/check_21c.R) includes all 239 quantities per pair. |
| 21e | 21c values, R site selection and [balance](arm_balance.R) | Rebuilt original contrasts and [original estimator](../../investigations/asymmetry/balance.py). [Check](../verification/chromatin/check_21e.R) uses the archived results from both split definitions and the newly regenerated per-site weights for the run split. |
| 21h | [03b tiles](../03_regions/section_03b_measure_intervals.R), R PC1, [34 regional RNA](../34_regional/README.md), 01b and 02b for spot checks | Original 1 kb tiles, original 25 kb RNA and PC1, original CGs and 02b for spot checks. [Check](../verification/chromatin/check_21h.R) compares every width, chromosome and measurement. |

Both sides use the same genome and blacklist. [02b](../02_chromatin_signals/section_02b_signal_grid.R) reconstructed the signals from individual tracks, [checked earlier against all 194 archived grids](../verification/core/signal_bins.tsv). This isolates all operations after binning. It cannot provide another direct comparison with the retired binary signal files.

## Repeat on EC2

Run from `research/R`. First regenerate 02b, 21a–e including the overlap diagnostic and 21h using the [chapter instructions](README.md). Keep `BAP1_BINS` set to the 02b directory and `BAP1_ARM_DIR` set to the independent R arm store. Use a fresh scratch directory inside the private workspace and a fresh report label. The reference replay writes about 2 GiB. The largest Parquet files are serialized one chromosome at a time in memory.

```bash
set -e
export PATH=/data2/codex/work/environments/mariner_env/bin:$PATH
export RETICULATE_PYTHON=/data2/codex/work/environments/astra/bin/python
export RETICULATE_USE_MANAGED_VENV=no UV_OFFLINE=1 PIP_NO_INDEX=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR=/data2/bap1-r/work/chromatin
export BAP1_ARM_RUN=run2
test -d "$BAP1_BINS"
test -d "$BAP1_ARM_DIR/grid"
test ! -e "verification/chromatin/restored_arms/$BAP1_ARM_RUN"
export BAP1_ARM_REPLAY=$(mktemp -d "$TMPDIR/arm_reference.XXXXXXXX")
for i in $(seq 1 19)
do
    BAP1_ARM_CHROM=chr$i Rscript verification/chromatin/check_21b.R
    BAP1_GRID_CHROM=chr$i Rscript verification/chromatin/check_21h.R
done
unset BAP1_ARM_CHROM BAP1_GRID_CHROM
Rscript verification/chromatin/check_21c.R
Rscript verification/chromatin/trace_21c.R
Rscript verification/chromatin/check_21_balance_source.R
Rscript verification/chromatin/check_21e.R
Rscript verification/chromatin/isolate_21e.R
Rscript verification/chromatin/check_21_restoration.R
```

The [isolated copy](../verification/chromatin/replay_21_reference.py) of the [eight source programs](../verification/chromatin/restored_arms/run1/programs.tsv) redirects input and output paths and returns complete data frames to the comparator. Rebuilt source effects stay in the fresh location for [the source weight replay](../verification/chromatin/check_21_balance_source.R). A prior effect or weight store stops the replay. Rebuilding from a new location prevents earlier results from supplying the answers.

## What was recovered


The [57 source files](../verification/chromatin/restored_arms/run1/release_manifest.tsv) matched every archived byte count and SHA-256. The [earlier comparisons](../verification/chromatin/restored_arms/run1/earlier_comparisons.tsv) were repeated on these restored inputs. All 173 field and discrepancy reports agree byte for byte with the first checks. The R arm store in both comparisons was built with the supplied anchor list. [The independent center reconstruction](../logs/chromatin/check_connected_arms.1.log) also reproduced every request and exclusion. The R grid used the updated regional RNA values from chapter 34.

| Stage | Rows | Compared cells including missing | Unequal | Largest absolute difference |
|---|---:|---:|---:|---:|
| Anchored measurement | 3,450,734 | 772,964,416 | 0 | 0 |
| Paired difference | 1,524,232 | 364,291,448 | 10 | 3.73 × 10⁻⁹ |
| Genome-wide grid | 1,983,813 | 525,710,445 | 497 | 7.63 × 10⁻⁶ |

The paired and grid comparisons checked the five and four identity fields separately, before the remaining measurements. No missing value or inclusion decision changed. The [ten arm differences](../verification/chromatin/restored_arms/run1/21c_records.tsv) preserved sign. The sole grid sign difference was a [2 kb P12 control value](../verification/chromatin/restored_arms/run1/21h_records_chr3.tsv) of 2.78 × 10⁻¹⁷ versus zero at chr3 start 33,232,000, unused for any direction decision.

The original weight replay exactly recovered all [720 outcome rows](../verification/chromatin/restored_arms/run1/source_outcome.tsv) and [27,408 feature rows](../verification/chromatin/restored_arms/run1/source_feature.tsv). Each original run-split weight file was also rebuilt. Its values were checked against R and the earlier per-field comparison. These files lack individual historical byte receipts. All [48 panels](../verification/chromatin/restored_arms/run1/weight_panels.tsv) agreed on site membership and orientations. The maximum difference among 7,515,005 weights was 7.01 × 10⁻¹⁶. The largest [effect table](../verification/chromatin/restored_arms/run1/21e_run_effects.tsv) difference, 6.55 × 10⁻¹¹, was in effective sample size. No balance or interval decision changed. The [separation diagnostic](README.md#what-changed-and-why) remains a distinct analysis of an unpenalized fit.

[Source files and R measurements](../logs/chromatin/rebuild_21bh.1.log) · [Contrasts and balance](../logs/chromatin/rebuild_21ce.1.log) · [Restoration check](../verification/chromatin/check_21_restoration.R) · [Result](../logs/chromatin/check_21_restoration.2.log) · [Software](../verification/chromatin/restored_arms/run1/versions.tsv) · [Earlier comparator code](../index.html#dir/verification/chromatin/iterations/retired_inputs)

The [first summary](../logs/chromatin/check_21_restoration.1.log) stopped while printing total sizes because two exceeded the signed integer range. The completed summary uses double precision for byte totals. No measurement, tolerance or decision rule changed.

## Can R also reproduce the superseded numerical release?

The old number-based split predates the sequencing-run correction in [21a](section_21a_identity.R). The underlying Parquets were removed, but both the [old chromosome digests](../../investigations/asymmetry/results/number_splits/contrasts_manifest.tsv) and [old grid digests](../../investigations/asymmetry/results/number_splits/grid_sources.tsv) survive. This additional check tests whether elementary arithmetic explains the differences above, using the R products and two sets of split labels.

The [arithmetic comparison](../verification/chromatin/precision_21.R) recalculates responses from the measurements in R. For anchored sites it starts with the R 21b arm file, applies both-arm eligibility again and checks the same five identity fields against 21c. For grids it uses the ten widths and eligible starts saved by 21h. It sums [03b tiles](../index.html#dir/03_regions/tiles) again for DNA and chromatin, verifies both CG counts and carries forward the R GC, PC1 and RNA fields. These inputs delimit what was recalculated. The earlier verification of the 1 kb tiles, sequence exclusions, eligibility, RNA and PC1 is still required.

Two arithmetic choices are changed locally, without editing the estimates used elsewhere in the chapter.

1. Add successive tiles and columns in double precision, in their original order. The ordinary R reductions can use extra precision while accumulating the terms.
2. Evaluate the elementary `log2` function through the original NumPy library. Library membership, genotype contrasts, coverage and scale definitions stay in R. The [small writer](../verification/chromatin/encode_21_frame.py) uses pandas and PyArrow to apply the original column types and storage metadata, serializes into memory and returns a byte count and SHA-256. It reads no answer table.

For each changed quantity, `R_native` is the saved value from the primary analysis. `ordered_R` uses sequential sums and the R logarithm. `ordered_numpy` also changes the logarithm. `change` subtracts the native calculation from the last value. Preserve the distinction between reproducing the original storage bytes and independently calculating an upstream measurement.

To repeat, supply the 21b, 21c and 21h R releases under one `BAP1_ARM_DIR`. Use the R and Python setup at the beginning of this guide. Choose a fresh run label. The source-side replay above and its private workspace are unnecessary for this calculation.

```bash
export BAP1_SERIAL_RUN=run2
unset BAP1_ARM_CHROM
BAP1_SERIAL_TARGET=anchor Rscript verification/chromatin/check_21_serialization.R
BAP1_SERIAL_TARGET=grid Rscript verification/chromatin/check_21_serialization.R
Rscript verification/chromatin/check_21_serialized_history.R
```

The [per-chromosome check](../verification/chromatin/check_21_serialization.R) writes a manifest only after measuring both versions. A partial rerun can use `BAP1_ARM_CHROM=chr7,chr8` on unwritten chromosomes from the same run. The [final comparison](../verification/chromatin/check_21_serialized_history.R) requires all 19 autosomes on both paths and compares the earlier discrepancy records at their original float32 precision.

### Results on both splits

[All 76 byte counts and SHA-256 digests match](../verification/chromatin/history/serialization/run1/complete_releases.tsv), including the 38 earlier number-based files. The [stored cell totals](../verification/chromatin/history/serialization/run1/summary.tsv) count the identity fields in addition to the numerical measurements. This diagnostic leaves all native R analyses and their original tolerances in place.

| Panel | Library assignment | Changed by addition order | Additional changes from log₂ | Exact chromosome files |
|---|---|---:|---:|---:|
| Anchored | Sequencing run | 0 | 10 | 19 |
| Anchored | Replicate number | 0 | 10 | 19 |
| Fixed width | Sequencing run | 157 | 340 | 19 |
| Fixed width | Replicate number | 158 | 341 | 19 |

Inspect the [anchored differences](../verification/chromatin/history/serialization/run1/anchor_precision.tsv), [fixed-grid differences](../verification/chromatin/history/serialization/run1/grid_precision.tsv) or [largest shifts by operation](../verification/chromatin/history/serialization/run1/arithmetic.tsv). The larger grid deviations of up to 7.63 × 10⁻⁶ occurred when changing the order of sums. The logarithm changed a grid response by at most 4.66 × 10⁻¹⁰. For either split, the chr3 P12 control value described above becomes exactly zero when the sums use the original order. No other sign changes.

The [first anchor check](../logs/chromatin/serialize_21_anchor.1.log) stopped because the Parquet reader attached a `pandas.index` table attribute. The [five key vectors](../logs/chromatin/precision_identity.2.log) had identical types and contents. The complete check tests each vector explicitly. [Anchor results](../logs/chromatin/serialize_21_anchor.2.log) · [Grid results](../logs/chromatin/serialize_21_grid.1.log) · [Comparison with both original manifests and earlier direct reports](../logs/chromatin/check_21_serialized_history.1.log)
