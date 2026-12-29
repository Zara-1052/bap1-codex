# Which assay comparisons were actually available?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/25_assays/EARLY.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Use [chapter 25](README.md) for the main analysis, including the three primary RING1B pairs. These historical versions explain how a ratio that appeared in one table can be missing from another. Keep a missing measurement, a warning on an available estimate and a later explicit exclusion distinct.

## Follow a single missing value

Take any P12 H2AK119ub pair in the [first pair table](tables/revisions/first_reports/early_pairs.tsv). A raw estimate for active regions is present. The adjusted estimate, `adj_active`, is missing.

- At `35ef0c8c` the [earlier background calculation](tables/revisions/first_reports/first_diagnostic.tsv) covered P12 H3K27me3, adult RING1B and the primary adult H2AK119ub reference. Its 22 records combine paired and date-level observations.
- At `5794ed59` [four P12 H2AK119ub pairs](tables/revisions/first_reports/pair_coverage.tsv) had entered the raw table. The background file still had the previous content. [25v4](section_25v4_earlier_diagnostics.R) reconstructs both populations. The Hox file contained an [adult H3K27me3 control without a corresponding mutant](tables/revisions/first_reports/early_hox_support.tsv). That control did not enter a pair estimate.
- [25v5](section_25v5_early_tables.R) isolates the missing P12 calculation. Keeping the same 18 pairs gives [28 new adjusted values](tables/revisions/first_reports/completion_changes.tsv) and raises the [summary count](tables/revisions/first_reports/completed_key_numbers.tsv) from 93 to 100. The [later partial log](../../investigations/ub_composition/other_assays/logs/snr_partial.log) contains P12 H2AK119ub values on both counting routes, before the complete adult H3K27me3 assay was included.
- At `60d02309` the [30-row paired table](tables/revisions/first_reports/all_pairs.tsv) included the five assays and two additional read-1 routes, with [202 summaries](tables/revisions/first_reports/all_key_numbers.tsv). The table still carried finite ratios even where the mark was poorly enriched in controls.

The [historical check](../verification/chromatin/check_25v4_5.R) accounts for all [43 tables from three snapshots](../verification/chromatin/history/check_assays/all_tables.tsv). Twenty-six are byte-identical to files already checked from the final version. The remaining tables were compared separately, including missing values and the original six-, five- and four-significant-digit file boundaries. See [the results](../logs/chromatin/check_25v4_5.1.log).

## How enrichment warnings changed a reported mean

Near a control enrichment of one, the observed share barely exceeds expected territory. Dividing the mutant excess by that small control excess can generate an unstable ratio. In depleted regions both excesses may be negative. A positive ratio is then possible even though the region has less signal than the uniform background predicts.

The [first warning](../verification/chromatin/history/edits/4bed184f3d.diff) required the control enrichment to be within 0.2 of one. The later rule flagged every region below 1.5. On the original 242 class-by-unit comparisons this [added 83 warnings](tables/revisions/first_reports/flag_counts.tsv), including 70 depleted cells. See the [individual decisions](tables/revisions/first_reports/flag_changes.tsv).

Actually withholding those estimates removed 24 [formerly finite values](tables/revisions/first_reports/threshold_changes.tsv), 19 from the two-mate comparisons and five from the read-1 checks. Four of the [nine affected summaries](tables/revisions/first_reports/threshold_means.tsv) lost every contributing pair. None of the other five changed sign. For example, the P12 H2AK119ub adjusted mean at active sites fell from +0.217 to +0.054 log₂ after one of four pairs failed the control enrichment requirement.

[25v6](section_25v6_earlier_figures.R) reconstructs the [four-assay design](figures/historical/first_assay_design.pdf) using the table versions at `5794ed59`. No image or evidence of a completed render from this version was found. Its 324 possible positions include 36 missing P12 ratios. In the [next figure](figures/historical/unmasked_ratios.pdf) the affected classes have hollow markers and no mean bar. Compare with the [original image](../verification/chromatin/history/all_pairs/class_shares.png), [all markers](tables/revisions/first_reports/earlier_plot_points.tsv), [means](tables/revisions/first_reports/earlier_plot_means.tsv) and [19 later omissions](tables/revisions/first_reports/earlier_plot_changes.tsv). This isolates the table change before restricting RING1B to three pairs. [The point check](../logs/chromatin/check_25v6.1.log) also recovers [two early Polycomb panels](../verification/chromatin/history/check_assays/polycomb.tsv) with four RING1B pairs.

## How many pairs support the class-by-overlay statements?

[25v8](section_25v8_class_means.R) starts with the [25g overlap calculations](section_25g_excess.R). Read [the adjusted table](tables/revisions/class_means/adjusted.tsv) with `cohort = all` and `start_rule = as_read`. Among 70 displayed assay and region combinations, eleven had no qualifying pairs. Eight used some of the available pairs. Compare `raw_mean` and `raw_supported` to see how much the selected population matters even before applying an adjustment. The largest [change in the adjusted mean](tables/revisions/class_means/coordinate_changes.tsv) after the [workbook-start correction](../92_provenance/section_92o3_overlay_coordinates.R) is below 0.000186 log₂ with no change in pair count or direction.

[Raw values and closure](tables/revisions/class_means/pair_values.tsv) · [group means](tables/revisions/class_means/raw.tsv) · [class areas](tables/revisions/class_means/readable_area.tsv) · [separate date and pair averages](tables/revisions/class_means/date_and_pair_means.tsv) · [Hox](tables/revisions/class_means/hox.tsv) · [check of the printed values](../logs/chromatin/check_25v8.1.log) · [intermediate and final console tables](../logs/chromatin/check_25v8_console.1.log)

## What can be reproduced after removal of the raw data?

[25v7](section_25v7_alignment_inputs.R) finds a historical completion record and a Bowtie marker for every adult H3K27me3 run. Neither the temporary fragment file nor the BAM is still at that location. The [first script](../verification/chromatin/history/edits/05b560d9f2.diff) would try to check a missing file. The amended version would need the original FASTQs before repeating alignment. This explains why a restart from the original command differs from recomputing the results from the retained products.

For the present calculation [both surviving copies per run](tables/revisions/first_reports/me3_files.tsv) agree with all eight archived hashes. The [sixteen mate records](../verification/chromatin/history/check_assays/me3_input_receipts.tsv) and [terminal alignment records](../verification/chromatin/history/check_assays/me3_completed.tsv) match. The removed unsorted BAMs prevent another direct count on sex chromosomes or a template-length recount. The two source paths differ but the 36 other fields of the earlier and later adult count tables match. [The study check](../logs/chromatin/check_25v7.3.log) also traces the [six original and eight later summary programs](../verification/chromatin/history/check_assays/summary_programs.tsv).

## Execution

Run from `research/R` using the command in each header. [25v4](../logs/chromatin/25v4.1.log), [25v5](../logs/chromatin/25v5.1.log) and [25v6](../logs/chromatin/25v6.1.log) run in order from saved 25f–h and 25r tables using data.table, ggplot2, patchwork and Cairo PDF output. [25v8](../logs/chromatin/25v8.1.log) needs the saved 25g tables from both start conventions, including [the repeated calculation](../index.html#dir/92_provenance/tables/overlay/assays/excess). [25v7](../logs/chromatin/25v7.1.log) uses EC2 metadata and Parquets after 20a and 25e3. Changes to the enrichment criterion require a new 25g–h, 25r and the relevant comparison sections above.

For the exact historical sources, original table hashes and reproduction commands see the [earlier chromatin version guide](../verification/chromatin/history/README.md).

## Why the identity column once took gigabytes

[25v3](section_25v3_read_names.R) follows 225,311,721 proper primary read-1 alignments with MAPQ ≥30 in the same 16 BAMs as [25c](section_25c_read1.R). The [examples](tables/revisions/prefix_dictionary/examples.tsv) show how one lexical rule behaved differently. For the P12 samples it retained the SRR accession before the period. In the adult RING1B samples there was no period, so it retained the entire instrument, tile and image-coordinate string.

The [new count](tables/revisions/prefix_dictionary/frequency.tsv) finds **123,853,609 distinct per-library RING1B keys**, each occurring once. Treating the instrument field as the prefix gives just one key per sample. The [implied JSON length](tables/revisions/prefix_dictionary/sizes.tsv) falls from 5,761,130,289 bytes to 166 bytes across the eight RING1B rows, before any enclosing TSV quoting. This is the length calculated from the observed ASCII names and the original spacing rule. The large file was deleted, so an independent comparison of its serialized bytes is unavailable.

The [compacted counts](tables/revisions/prefix_dictionary/counts.tsv) agree for all samples with both the updated parser and the earlier repair of the long names. This change affects identity reporting only. No fragment eligibility decision depended on the prefix.

Rerun on EC2 from the 20a library key and the original BAMs. A full run reads all sixteen. The [first translation](../logs/chromatin/25v3.1.log) counted the keys correctly but repeated the frequency alone in the histogram’s read total. [The correction](../verification/chromatin/history/check_names/histogram_changes.tsv) uses the number of keys times the frequency. The [next run](../logs/chromatin/25v3.2.log) stopped during the first mutant RING1B file with [status 143](../logs/chromatin/25v3.2.exit.log). The [remaining four files](../logs/chromatin/25v3.3.log) were run separately after checking all twelve completed file hashes. [Final checks](../logs/chromatin/check_25v3.2.log) compare both runs and every surviving compacted entry.
