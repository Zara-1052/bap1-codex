# Recheck the two historical signal readers

> [Mac reading edition](../../../MAC.md) · [View this page in the book](../../../index.html#read/verification/chromatin/restored_grids/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The first comparison used the former signal cache. Its files have since been retired. The R [02b arrays](../../../02_chromatin_signals/section_02b_signal_grid.R) preserve the signal values. The retired HDF5 files also contained a numeric metadata matrix with a header including a chromosome name absent from the matrix. The discrepancy matters for reproducing the two failed checks in the offset audit.

[Replay the old writer](../replay_24_28_grids.py) from the original BigWigs in a fresh workspace using the recorded [source program](../../../../code/core/bin_tracks.py). The isolated copy redirects only the output and temporary paths. The source track and chromosome choices are recorded with [each input and new file digest](run1/grid_sources.tsv). These digests identify the new files. The original HDF5 byte sequences are unavailable for a second direct comparison.

The [reader checks](../verify_24_28_grids.sh) verify [the P12 metadata failure](../check_24aa_ac.R), [the floating-point conversion](../check_24lm.R) and [every autosomal bin in twelve adult H2AK119ub tracks](../check_28r01b.R) against 02b. The new run covered 591,058,992 adult bins and all chr19 values of the selected early acetylation library. The two recorded wrong-column assertions still fail on the precise logged values. The R binary-search masks and the [resulting support counts](run1/fields/28r01b_support.tsv) agree. All [42 comparison reports](run1/new_reports.sha256) are byte-identical to the live first-run reports.

## Repeat on EC2

Run from `research/R` with `BAP1_BINS` set to the rebuilt 02b directory and `TMPDIR` in the private translation workspace. Use an unused label for the comparison and a new destination for the 13 regenerated reference grids, about 1 GiB. No original installation or file changes.

```bash
export BAP1_GRID_RUN=run2
export BAP1_SOURCE_BINS="$TMPDIR/comparator_grids_$BAP1_GRID_RUN"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/data2/codex/work/environments/astra/bin/python verification/chromatin/replay_24_28_grids.py
bash verification/chromatin/verify_24_28_grids.sh
```

[Writer log](../../../logs/chromatin/replay_24_28_grids.1.log) · [Recheck log](../../../logs/chromatin/verify_24_28_grids.1.log) · [Previous comparison code](../../../index.html#dir/verification/chromatin/iterations/retired_inputs) · [24 consumers](../../../24_consumers/README.md) · [28 red-team review](../../../28_redteam/README.md)

