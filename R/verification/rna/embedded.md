# Embedded calculations and earlier releases

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/rna/embedded.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [file review](embedded_review.tsv) classifies [39 indicators from 31 assigned files](embedded_coverage.tsv). For ordinary command lists the decisions are inside the named analyses and their R counterparts. The earlier [ChIPseeker conversion](94_chipseeker.md) is a format transfer. [Check code](check_embedded_review.R) · [Status](../../logs/rna/check_embedded_review.1.log).

## Which public RNA runs entered the calculation?

[The report, lines 387–399](../../../investigations/rna/REPORT.md#L387) selected RNA-Seq on a second ENA response. That response was retained only after selection. [10a0](../../10_rna/section_10a0_project_runs.R) starts from the separate all-assay report and recovers the same 24 selected runs. Twelve ATAC and 69 other genomic runs are excluded. Every shared field agrees, including the ordered mate sizes. The second report provides the original request order and RNA-specific locations and checksums. [10a](../../10_rna/section_10a_samples.R) now takes the regenerated selected file. Both ordered XML responses match. All five outputs of 10a are byte identical to the [previous direct use of the supplied RNA table](../../index.html#dir/verification/rna/iterations/embedded/10a_before_selector). No network retrieval was attempted.

- [10a0](../../logs/rna/10a0.1.log) and [10a](../../logs/rna/10a.4.log) · [Source checks](check_10a0.R), [17 fields](10a0.tsv), [log](../../logs/rna/check_10a0.1.log).
- [10a checks](check_10a.R) · [52 fields and every input row](10a.tsv) · [log](../../logs/rna/check_10a.3.log).

## Historical Salmon expression

[The printed parse](../../../investigations/rna/logs/analyze_salmon_parse.log) contains 35 expressions. [The replay](replay_10_parse.R) requires the inspected source hash and the final parse confirmation, writes only to isolated destinations and checks the round trip through R parsing. It separately runs the earlier all, p12 and adult modes with the original vM10 annotation, sample table and retained Salmon quantifications. The input genome-wide transcript estimators are supplied. The [logs](../../logs/rna/replay_10_parse.1.log) record the R installation and every invocation. This execution establishes historical program behavior. The original study kept separate early and joint program logs, without a corresponding record of an adult-only import.

Four gene-level result and normalized-count filenames for each age could be reused by more than one mode. [10d](../../10_rna/section_10d_genotype.R) separates the two early imports. [10h](../../10_rna/historical/section_10h_adult_import.R) isolates the adult import. [10i](../../10_rna/historical/section_10i_import_sensitivity.R) gives actual changes per gene and all 13 q or fold-call transitions across the four designs. Every [output file](10h_replay.tsv) is byte identical to its independent replay, 18 after joint import and seven after each separate import. The [70 further checks](10hi.tsv) found no numerical or decision differences between implementations. The two imports themselves **do** differ. [Chapter 10](../../10_rna/README.md#why-do-some-early-gene-counts-differ-by-one) explains the biological counts. The [earlier summary](../../index.html#dir/verification/rna/iterations/embedded/10i_first) preceded the additional threshold fields and Gm37070 trace.

Use the [cleave settings](README.md#software) with a fresh private location under the translation workspace. The replay and follow-up check must use the same value of `RNA_PARSE_REPLAY`. The recorded first pass used `$TMPDIR/salmon_parsed`. The intermediate copies are regenerable.

~~~bash
Rscript 10_rna/section_10a0_project_runs.R
Rscript 10_rna/section_10a_samples.R
Rscript verification/rna/check_10a0.R
Rscript verification/rna/check_10a.R
Rscript verification/rna/replay_10_parse.R
Rscript 10_rna/historical/section_10h_adult_import.R
Rscript 10_rna/historical/section_10i_import_sensitivity.R
Rscript verification/rna/check_10hi.R
~~~

[10h log](../../logs/rna/10h.1.log) · [10i log](../../logs/rna/10i.2.log) · [Comparison](check_10hi.R) · [Check log](../../logs/rna/check_10hi.1.log).

## Two inline selections

The [isolated comparison](replay_embedded_blocks.py) uses both reviewed here documents and the archived ENA row order. The two Python fragments run with temporary output paths and the original scientific selection expressions. The [seven file checks](embedded_blocks.tsv) include complete text and exact order. [Run log](../../logs/rna/replay_embedded_blocks.1.log). Use the astra interpreter with `python -B verification/rna/replay_embedded_blocks.py`. For a repeat set `RNA_BLOCK_CHECK` to a fresh output filename.

- [15g](../../15_cell_identity/section_15g_carryover.R) selects the six UBC markers with at least 350 detections and a UBC share of at least 45% of the gene's molecules. Adding Eomes, Gabra6 and Hcrtr2 gives [nine one-based rows](../../15_cell_identity/tables/codetection_targets.tsv), identical to the original retained target list. The missing complete adult atlas limits the preceding aggregate extraction.
- [65gy01](../../65_gst_young/section_65gy01_age_regions.R) reconstructs the [91,074 P13 feature rows](../../65_gst_young/tables/p13_windows.saf). Full-width IDs, one-based closed coordinates and order match the independent Python replay byte for byte. The [24 BAM inputs](../../65_gst_young/tables/featurecounts_order.tsv) used by [65gy02](../../65_gst_young/section_65gy02_end_counts.R) match the historical pattern in order. The archived per-window aligned-end count file is missing. [Later checks](65_gst.md) compare the available summaries and models.


## Earlier stops and follow-up checks

[The historical comparisons](check_logged_failures.R) tested [36 original fields](logged_failures.tsv) without disagreement. [Verification log](../../logs/rna/check_logged_failures.1.log). Run the three optional sections from `research/R` with cleave, then `Rscript verification/rna/check_logged_failures.R`. They use saved measurements and the original adult barcode metadata. The independent old-table check also needs the preserved eight state-mixture tables.

- [12j](../../12_splicing/historical/section_12j_family_specificity.R) shows an additional partial transcript at the long-associated Dnmt3a splice. [Transcript IDs and BAM counts](../../logs/rna/12j.1.log).
- [14l](../../14_perturbations/historical/section_14l_missing_libraries.R) distinguishes annotation-only records from missing single-library results and observed zeros. [Exclusions and denominators](../../logs/rna/14l.1.log).
- [15o](../../15_cell_identity/historical/section_15o_barcode_keys.R) reproduces two failed key assumptions and the final 129-library correspondence. [Regional collisions and donor labels](../../logs/rna/15o.1.log).
- [The earlier state-mixture comparison](../../../investigations/state_mixture/logs/sparse_summary.log) includes the complete checking script. The [eight-file comparison](61ah2_log.tsv) finds exactly two differences in one column. Both are 1 to 8, matching the [61ah2 reconstruction](../../61_state_mixture/historical/section_61ah2_sparse_summary.R) and the [two explicit rows](../../61_state_mixture/historical/changed_opposition.tsv).
- [The DiffBind command record](../../../reviews/opus_audit/diffbind_runs/verify/logs/commands.md) names separate width and Cre-filtered counts, the first P12 library, rebuilt-only regions and chromosome X calls. The [width and count check](check_65_versions.R), [BAM check](check_65_early_counts.R), [consensus check](check_65_consensus.R) and [partition check](check_65_partitions.R) verify these quantities independently.
