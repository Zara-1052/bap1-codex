# Four dated reader checks

> [Mac reading edition](../../../MAC.md) · [View this page in the book](../../../index.html#read/verification/core/snapshots/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

These tests ask whether the released files reproduce the archived pages, plots and portable numerical checks. Use the R sections in [the biological guide](../../../README.md) for a second implementation of the calculations.

## Original review

[The two archived Git revisions](../replay_review_trees.py) were recovered exactly by the IDs in the [first release log](../../../../logs/revision_export.log) and the [later handoff](../../../../logs/complete_copy.log). Both runs reproduce the original HTML byte for byte. Each browser test used Firefox in isolated profiles with network requests disabled at the proxy and external assets excluded. Browser diagnostics about the absence of an X display and GPU did not prevent the assertions from running.

| Review | Files | Bytes | Pages | Local Markdown links checked | Reader sections checked | Results |
|---|---:|---:|---:|---:|---:|---|
| [31e0af66](revision_export_1/inventory.tsv) | 13,011 | 4,622,082,610 | 274 | 13,223 | 2,572 | [Six tests](revision_export_1/checks.tsv) · [Browser](revision_export_1/reader_test.log) · [Files](revision_export_1/delivery.log) |
| [ba8728f4](complete_copy_1/inventory.tsv) | 13,208 | 4,655,401,826 | 282 | 13,508 | 2,666 | [Six tests](complete_copy_1/checks.tsv) · [Browser](complete_copy_1/reader_test.log) · [Files](complete_copy_1/delivery.log) |

The dated delivery checks count two more files in each committed snapshot than in the live pre-commit checks. The archives were saved after those checks, including later logs. No exact contemporaneous directory listing was recorded. The two size differences are left visible. All published checksum lists, 2,385 Polycomb records and the manifest checks passed. The [earlier 48 broken links](../../../../logs/first_delivery_links.log) include paths in an archived note with a different original location. [The next test](../../../../logs/checked_delivery_links.log) left one missing methods link. Both preserved release trees now pass with no missing local Markdown targets.

## Synthesis

[The 44-file check](../replay_synthesis_small.py) uses exactly the three program digests from [the original isolation test](../../../../synthesis/logs/isolated.log). [The first attempt](../../../logs/core/synthesis_small_1.log) tried to parse a Git LFS pointer. [The completed retry](../../../logs/core/synthesis_small_2.log) used the local regional parquet with the specified size and SHA-256. The numerical program checked 41 inputs totaling 400,054,095 bytes, including every spatial effect, paired contrast, variance partition and 72 held-out fits. All twelve [figure files](../../../index.html#dir/verification/core/iterations/synthesis_archive) matched byte for byte. Swapping F1 and F2 in [a disposable copy of the position header](../iterations/synthesis_archive/position_altered.tsv) made the spatial check fail as intended.

The original Phase 2 commit IDs are absent locally. The [recovered revisions](versions.tsv) have the same numbers of files and byte totals after expanding both Git LFS pointers and excluding the conversion-only attributes file. The [restoration log](../../../logs/core/restore_snapshots_1.log) records the launch checks. All 18 and 19 recorded source digests and eleven product digests per release match. These facts establish input identity for the compared files. They do not establish the ancestry of the absent commits.

| Release | Compared tree | Preserved contents | Execution and products |
|---|---|---|---|
| Before final chemistry panel | [f5301af0](snapshot.tsv) | 19,606 members, 6,514,291,383 bytes | [10 programs](snapshot_attempt1/tests.tsv) · [11 products](snapshot_attempt1/output_versions.tsv) · [75-page reader](snapshot_attempt1/reader_test.log) |
| With final chemistry panel | [4a52d626](final_snapshot.tsv) | 19,625 members, 6,524,776,968 bytes | [11 programs](final_snapshot_attempt1/tests.tsv) · [11 products](final_snapshot_attempt1/output_versions.tsv) · [77-page reader](final_snapshot_attempt1/reader_test.log) |

Both versions rebuilt the four-page summary, Hi-C plot table, local reader and source manifest. Each kept the older reports unchanged. [The later comparison](final_snapshot_attempt1/verify_chemistry.log) adds 144 matched-site estimates and limits. The [gene viewer](final_snapshot_attempt1/explore_test.log) and [reader](final_snapshot_attempt1/reader_test.log) passed at mobile and desktop widths. Their [independent R equivalents](../../../38_gene_contacts/README.md) also test the underlying measurements. Both checks of the distributed file inventory passed with 12 PDFs and 15 pages.

## Repeating the release tests

Use the original EC2 checkout with its local Git objects and the [documented software](../../../documentation/execution.md). Use a fresh existing private TMPDIR with room for the two full copies. Identical immutable inputs share storage inside that scratch directory only. No Git checkout, network request or removal is necessary. The numerical tests read the isolated copies. The historical HTML probes use temporary profiles retained locally. Only the R parsing command in the historical delivery test has its session-reset switch omitted.

~~~bash
export BAP1_RELEASE_DIR="$TMPDIR/release_repeat"
export BAP1_SMALL=synthesis_archive_repeat
"$PY" -B verification/core/replay_synthesis_small.py
"$PY" -B verification/core/restore_snapshots.py
BAP1_PHASE=snapshot BAP1_SNAPSHOT_LOG=early_repeat "$PY" -B verification/core/check_snapshot.py
BAP1_PHASE=final_snapshot BAP1_SNAPSHOT_LOG=late_repeat "$PY" -B verification/core/check_snapshot.py
BAP1_REVIEW_ATTEMPT=_repeat "$PY" -B verification/core/replay_review_trees.py
~~~

The input catalogs are reproducible from the recorded objects. Use a fresh project copy to preserve the supplied versions. For the earlier, space-saving check that streams the first review, see [the revision notes](../revision/README.md).
