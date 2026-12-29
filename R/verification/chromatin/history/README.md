# Earlier chromatin program versions

> [Mac reading edition](../../../MAC.md) · [View this page in the book](../../../index.html#read/verification/chromatin/history/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open the [version map](../history_review.tsv) for the changes and the corresponding R sections. It covers 32 earlier program blobs at 28 paths for which there is no byte-identical file in the present research tree. [Source identities](programs.tsv) include the original revision, SHA-256 of the earlier and current code, and a relative path to the [line-by-line differences](../../../index.html#dir/verification/chromatin/history/edits). A stored source is evidence of what the program would do. Completion requires a corresponding log, data product or independently checked calculation.

## Which differences matter?

| Question | Earlier evidence and R comparison |
|---|---|
| Why did an accession fail its input check? | [20c2](../../../20_fragments/section_20c2_input_checks.R) and [three failures](check_inputs/first_failures.tsv) distinguish the code actually loaded by a running process from a file edited subsequently. [All 68 inputs](check_inputs/file_receipts.tsv) have size and MD5 confirmations. |
| What stopped the arm-balancing analysis? | [21e2](../../../21_variant/section_21e2_first_failure.R) follows all 240 models from the numbered libraries. Compare the 660 earlier printed effects and the [840 prediction increments](check_arms/printed_increments.tsv). [Recreating the releases](../../../21_variant/REPLAY.md) explains the continued use of supplied upstream measurements. |
| Did putting all remote bins in one group change the result? | [22s–u](../../../22_ubiquitin/EARLY.md) compare nine versus twelve bands. All [24 earlier files](check_nine/all_tables.tsv) agree. The original nine-band arrays and probe file were replaced. The chromosome histograms, library receipts and downstream tables permit separate checks. |
| Did the original figure plot the mean? | [22v](../../../22_ubiquitin/section_22v_early_main.R) isolates one incorrect local-neighborhood value. The [first draft](first_main/ub_composition_main.png) placed the point at +0.12 log₂. The [four-date estimate](../../../22_ubiquitin/tables/historical/main_drafts/local_mean_correction.tsv) is +0.108379. The [second draft](second_main/ub_composition_main.png) replaced this entire row. |
| Why do some class estimates disappear? | [Early assay guide](../../../25_assays/EARLY.md), [43 source tables](check_assays/all_tables.tsv), [class-by-overlay estimates](../../../25_assays/section_25v8_class_means.R) and [the two earlier Polycomb tables](check_assays/polycomb.tsv). One provisional four-assay design has no remaining render. |
| Can the full-pair correction be recovered without the original commit ID? | [The retained chronological match](check_release/revisions.tsv) recovers all [35 modified paths](check_release/overwritten_paths.tsv), [38 copies](check_release/additional_paths.tsv), [six products](check_release/six_products.tsv) and [16 source annotation lines](check_release/numeric_labels.tsv). See [the release explanation](../../../25_assays/README.md). |
| What moved when quiet windows touching tested peaks were excluded? | [28m–m2](../../../28_specificity/README.md) reconstruct [the earlier 41 points](density/specific_losses.png), the removal of one point and the [actual number of supported splits](../../../28_specificity/tables/plots/density_support/support.tsv). |
| Did earlier normalization and carryover calculations differ? | [24a](../../../24_scale/section_24a_depth.R) recovers both the precision and label corrections. The nine [first-date perturbations](../../../24_normalization/section_24ni_readability_check.R) changed output name only. The [earlier pilot ratios](../../../28_spike/section_28u_pilot_ratios.R) precede the expansion and the added [coverage gradient](../../../28_spike/section_28s_coverage_uniformity.R). |

## Verification inputs

[The file manifest](receipts.tsv) identifies 80 small files from these revisions, including earlier tables, plots and logs. These are reference inputs for separate comparisons only. The science scripts obtain their values from measured inputs and the numbered R sections. No historical program is executed for this version review.

To inspect the saved results after transfer, start at the guides linked above. For a fresh historical check, run the following from `research/R` with the intact archived Git data, [the project-wide history inventory](../../core/history/program_history.tsv) and the R measurements in place. Use the [documented software](../../../documentation/execution.md). The recovery program reads Git data in place and refuses to replace an existing file with different contents.

```bash
/data2/codex/work/environments/astra/bin/python -B verification/chromatin/history_records.py
Rscript verification/chromatin/check_20c2.R
Rscript verification/chromatin/check_21e2.R
Rscript verification/chromatin/check_22st.R
Rscript verification/chromatin/check_22uv.R
Rscript verification/chromatin/check_25_history_release.R
Rscript verification/chromatin/check_25v3.R
Rscript verification/chromatin/check_25v4_5.R
Rscript verification/chromatin/check_25v6.R
Rscript verification/chromatin/check_25v7.R
Rscript verification/chromatin/check_25v8.R
Rscript verification/chromatin/check_25v8_console.R
Rscript verification/chromatin/check_28m2.R
Rscript verification/chromatin/check_history.R
Rscript verification/chromatin/check_reading.R
```

[Recovery script](../history_records.py) · [recovery log](../../../logs/chromatin/history_records.1.log) · [version and output checks](../check_history.R) · [branch source responsibilities](../coverage.tsv)

For a script-first route, the [section and guide index](../reading_paths.tsv) lists the chapters and notes that link to each numbered analysis in this branch. The [reader check](../check_reading.R) also verifies the paths in the branch ledger, parses the R files and checks the command headers.

The [full source and evidence table](source_evidence.tsv) joins the 32 old object IDs to each new section and its check. [The map check](../../../logs/chromatin/check_history.2.log) found 27 matched versions and five partial verifications. The five limitations concern the initial nine-band count files and probe sample, the deleted read-name dictionary, the draft with no surviving render and the missing pre-alignment inputs. Each has numerical evidence for the recoverable parts. The [read-name replay](../../../25_assays/section_25v3_read_names.R) measured 123,853,609 distinct RING1B labels on the original BAMs. The [16 compact entries](check_names/totals.tsv) agree exactly with the repaired files. For a separate set of log-only Polycomb versions, [the first non-CG measurements](check_noncg/early_values.tsv) and [stopping conditions](../../../29_protocol/README.md) establish the scope of checks available without the missing sources.

For the two split assignments in `effects.py`, the [additional storage test](../../../21_variant/REPLAY.md#can-r-also-reproduce-the-superseded-numerical-release) recovers the earlier and current byte receipts from the R measurements using ordered arithmetic and a matched log₂ primitive. All [76 comparisons](serialization/run1/complete_releases.tsv) agree, including [both sets of fixed-grid differences](serialization/run1/grid_precision.tsv). See [the complete verification log](../../../logs/chromatin/check_21_serialized_history.1.log).
