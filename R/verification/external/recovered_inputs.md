# Rebuilding retired inputs for chapters 41, 42 and 80–85

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/external/recovered_inputs.md) · Run code on EC2. Laptop instructions assume the complete dataset.

These are additional checks after the earlier intermediate files left the shared volume. Use the same [02b grid](../../02_chromatin_signals/section_02b_signal_grid.R) for all 194 tracks, generated from the full chromosome set. Its independent comparison with the original files predates their retirement. It enters both implementations in these repeats. A new 02b run needs the original tracks. All counts and ordered vectors below were tested on EC2.

## Reference elements

The [first site replay](README.md#developmental-inputs-after-archiving) recovered Frank and Zic positions and windows. [41de](41de_rebuilt.tsv) and [41f](41f_rebuilt.tsv) reproduce both earlier comparison files byte for byte from those inputs.

[Lineage reconstruction](recover_42.py) uses the original CRE table, annotation and masks plus the recovered Frank elements. It runs only the inspected source calculations in a private location. The [comparison](check_42abc.R) of [metadata](42abc_rebuilt.tsv) with chapter 42 was byte-identical to the pre-retirement check. [42d](check_42d.R) recomputes each chromosome in memory. All 233 fields agree across [1,032,208 windows](42d_rebuilt.tsv), including the zero-CpG cases and every one of the 194 signal columns. The earlier chromatin matrix aggregated from individual nuclei is still missing. This test starts from the retained atlas annotation and count products. [Source log](../../logs/core/recover_42_1.log) · [R comparison](../../logs/core/verify_42d_3.log).

## The spatial profiles

1. [80c](../../80_discordance/section_80c_chromatin_libraries.R) keeps the 78 original fragment locations and resolves the [48 HDF5 inputs](80c_grid_paths.tsv) at 02b. [80d](../../80_discordance/section_80d_count_chromatin.R) uses the measured right-center convention. [The source replay](recover_80d.py) reproduces all 126 original NPZ digests. A [new R run](../../logs/core/80d_3.log) in a fresh destination agrees on all **190,932,840 profile values** and **7,684,560 grid counts**. The [field comparison](80d_rebuilt_values.tsv) is byte-identical to [the earlier one](80d_values.tsv). The source-byte indicator refers to the input file, including HDF5 encoding. See [source log](../../logs/core/recover_80d_1.log) and [comparison](../../logs/core/verify_80d_3.log).
2. [The DNA replay](recover_81.py) takes original combined EM tracks, reference, pilot counts, CpG arrays, per-pool counts, regions and masks. It holds each fresh HDF5 chromosome in memory and supplies it to both downstream calculations. All [228 ordered vector digests](81a_rebuilt.tsv) agree with the archival comparisons and independent R measurements, including positions and both genotypes for **652,623,800** observations. None of the 19 fresh HDF5 containers has its original file digest. Some byte counts differ too. The cause at container level was not identified. All [19 profile and 19 pilot Parquet files](81_restored_files.tsv) do have the original size and SHA-256. [Reconstruction log](../../logs/core/recover_81_1.log).
3. [81abc](check_81abc.R) compares all positions, intervals, counts, measurements and missing values in chromosome order. It also reconstructs each band's stable row order in memory. The complete [3,441 field comparisons](81abc_rebuilt.tsv) reproduce the [earlier file](81abc.tsv). [81f](81f_rebuilt.tsv) additionally compares all [380 pilot position digests](81_restored_positions.tsv) before aggregating. The 150,819,894 occurrences across overlapping comparisons include reused measurements. [81e](../../81_joint_sites/section_81e_individual_signals.R) was repeated with the portable file labels. All ten chromatin tables are byte-identical to the first run.
4. [80a](80a_rebuilt.tsv) uses regenerated integer-count bin means. [Regional recovery](replay_80.py) repeats the two early software failures and the missing-column check. The reconstructed 87,797 rows and 282 columns match the released Parquet exactly in memory. The earlier 281-column result excluded `kept_bp`. [The separate R comparison](80ef_rebuilt.tsv) permits 2 × 10⁻¹² for logs and arithmetic. Its largest discrepancy was 2.67 × 10⁻¹⁵. The initial staging-file comparison is preserved in [the first report](80ef.tsv). The staging file itself is no longer used. [Execution log](../../logs/core/restore_81_2.log).
5. [30 tree fits by held group](recover_80i.py) recover the [original nonlinear forecasts](80i_recovered.tsv) from the authenticated large-file object. [All 30 comparisons](80i_rebuilt.tsv) reproduce the previous check. The aggregate, omission and interrupted-run comparisons reproduce byte for byte as well. [Execution log](../../logs/core/restore_trees_1.log).
6. [82c](check_82c.R) now reads the complete saved weight table and selects the original first assignment. [All 3,402 weights](82c_rebuilt.tsv) agree. [85d](check_85d.R) recovers held blocks using the original fold labels on the released cohorts. [All checks](85d_rebuilt.tsv) of 11,646,720 estimates across 720 fitted models match the earlier comparison, including the original 10⁻¹³ tolerance on the input `Ub_size`. The forecasts themselves must agree exactly.

## Repeating the checks

From research/R use the [EC2 setup](../../documentation/execution.md), fresh private TMPDIR and the full BAP1_BINS directory. The delivered 41 replay is the default. Select a new BAP1_REPLAY_41 name only after repeating that source-side recovery. Supply the existing Astra Python path in `PY`. These are verification commands. Run them in a fresh copy of the R project to preserve earlier evidence. No new download is involved.

~~~bash
export PY=/data2/codex/work/environments/astra/bin/python
export BAP1_LINEAGE_REF="$TMPDIR/lineage"
export BAP1_DISCORD_REF="$TMPDIR/discordance"
export BAP1_DISCORD_MARKS="$TMPDIR/new_mark_profiles"
Rscript verification/external/check_41de.R
Rscript verification/external/check_41f.R
"$PY" -B verification/external/recover_42.py
Rscript verification/external/check_42abc.R
Rscript verification/external/check_42d.R
Rscript 80_discordance/section_80c_chromatin_libraries.R
Rscript verification/external/check_80c.R
Rscript 80_discordance/section_80d_count_chromatin.R
"$PY" -B verification/external/recover_80d.py
Rscript verification/external/check_80d.R
"$PY" -B verification/external/recover_81.py
"$PY" -B verification/external/check_81a.py
"$PY" -B verification/external/replay_81_pilot.py
Rscript verification/external/check_80a.R
Rscript verification/external/check_81abc.R
Rscript verification/external/check_81f.R
Rscript 81_joint_sites/section_81e_individual_signals.R
Rscript verification/external/check_81de.R
"$PY" -B verification/external/replay_80.py
Rscript verification/external/check_80ef.R
"$PY" -B verification/external/recover_80i.py
Rscript verification/external/check_80ij.R
Rscript verification/external/check_82c.R
Rscript verification/external/check_85d.R
~~~

With a separate `BAP1_DISCORD_MARKS`, 80d writes the new library digests inside that directory. Compare them with `80_discordance/tables/marks_qc.tsv`. They match exactly here. Downstream 81e reads the stable project results. To change a scientific rule, use the default 80d destination in a separate copy before continuing downstream. The [earlier verification code and receipts](../../index.html#dir/verification/external/iterations/80_retired) preserve the paths before retirement.
