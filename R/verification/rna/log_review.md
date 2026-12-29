# Reading the archived log inventory

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/rna/log_review.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [log_review.tsv](log_review.tsv) to find the closest R section and verification evidence for a particular run. The `source` and `reference` fields are relative to the research folder. The R section and evidence are relative to `research/R`. These links are many-to-one. For broader programs, continue from `reference` into the [calculation ledger](coverage.tsv) to see every associated responsibility. The `record` field describes what survived in the log. A command line, printed calculation, failed guard and independently reproduced measurement give different kinds of evidence. Source and tool versions are tracked separately in [the historical source register](../core/history/README.md).

The inventory covers 1,564 original text and command records, including 48 each of STAR summaries, progress records and detailed alignment logs for 44 unique external libraries and four repeat mappings. An additional 32 log files are empty. No measurement is attributed to an empty log. A successful exit by itself does not imply a numerical match. Follow the linked evidence for the exact stage and the limitations in the calculation ledger.

## Cases where the first log and the eventual result differ

| Record | What can be checked |
|---|---|
| Public RNA download or decode | [The retained records](16_records.md) cover 371 decode summaries and 26 separate FANS count receipts. Four earlier libraries have rounded Q30 proportions without archived integer numerators. |
| Top1/Top2b matching | [16j2](../../16_external_rna/section_16j2_control_disagreement.R) identifies the exact feature-set switches and which already-fitted gene tests change. [An earlier guard](16e_earlier_guard.tsv) checked an inappropriate equality of two different expression estimates. |
| Initial cell reference and locus checks | [The historical comparisons](../../15_cell_identity/README.md) recover 830 omitted nuclei, the changed contrasts and two q-threshold switches. The final release already uses the corrected formula. |
| Earlier long genes and atlas measurements | [19](history.md) links rejected diagnostics and earlier reference exports. [60h2](../../60_composition/section_60h2_atac_targets.R) confirms the logged cross-study support after checking every occurrence of an ATAC peak and CpG. |
| Chromatin sample identity | [63b2](../../63_chromatin_identity/historical/section_63b2_rounded_bin_heights.R) recovers the logged 0.0021 absolute unit deviation. [63f2](../../63_chromatin_identity/historical/section_63f2_missing_libraries.R) recovers a shell status reporting error on nine failed samples without changing the three measured outcomes. |
| ATAC control files | [64e6](../../64_atac/historical/section_64e6_input_count.R) reproduces inclusion of 11 hidden files and measures how restoring the absent March control changes coverage. [64p](../../64_atac/README.md) also covers the abandoned sampling attempt. |
| GST integer checks | [65gy04b](../../65_gst_young/historical/section_65gy04b_minimum_count.R) separates the rejected diagnostic sums from the accepted integer counts. The [65ga02b](../../65_gst_runs/section_65ga02b_positive_length.R) comparison shows the distinct positive-end and unique-endpoint measurements. |
| Convergence and restarts | [GST peak checks](65_panels.md), [gene model checks](65_gene_checks.md) and [normal mixtures](../../61_state_mixture/README.md) distinguish earlier failures and alternative estimators. [The incomplete strain inputs](../../67_snp_blocks/README.md) preclude checking discarded genome-wide site lists. |

## Scope and verification

[The inventory check](check_log_review.py) selects source paths independently from the reference file list and checks unique paths, SHA-256 identities, physical line counts and exact ledger links. Run `python -B verification/rna/check_log_review.py` using the astra interpreter from `research/R`. [The log](../../logs/rna/check_log_review.1.log) records each class. No command inside any original record is run by this check.

Study-local folders include RNA, composition, cell identity, long genes, granule DNA, state mixture, histone overlap, the transfer and mixture reviews, the GST and methylation audits and chromatin identity. Explicit selections in shared directories cover the transcript panels, downstream marker, Takei and within-gene RNA analysis and the relevant parts of mixed verification studies. The shared central log directory is restricted to the corresponding analysis programs. General literature downloads, link checks, upstream image processing and other shared calculations have their own roles elsewhere in [the complete map](../map.html).
