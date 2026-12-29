# What can a reader rerun from saved files?

> **Full EC2 project record.** Paths, size and execution tests below describe the complete project. [Mac edition](../../../MAC.md) · [Open in the reader](../../../index.html#read/verification/core/reading/README.md)

Open [the change guide](../../../documentation/changes.md). Use `research/R` as the working directory. For each example below the [input list](reader_j90dj9tn/inputs.tsv) gives every file copied, including R helpers, with its size and SHA-256. The [commands and logs](reader_j90dj9tn/commands.tsv) show which sections ran. Open the individual R scripts for their plain `Rscript` commands.

The check used six new folders with the same relative layout. Each started with just its listed files. Each R process had a fresh home directory, one worker, the installed EC2 libraries, and missing locations for the lab volume, repository, work directory and Python interpreter. This tests the listed starting points under Linux. It does not check an actual Mac installation. Cairo support is needed for the PDF examples. For compressed inputs read with `data.table::fread`, install R.utils as well.

| Question | Script order in its folder | Data required | Software and result |
|---|---|---:|---|
| How much total change can a gene exclude? | [09c](../../../09_endpoint_effects/section_09c_equivalence.R) | 4 files, 10.8 MB | limma, statmod, data.table. [All three margins](../../../09_endpoint_effects/tables/equivalence.tsv) |
| Which selected Brd4 genes are lost or gained? | [14c](../../../14_perturbations/section_14c_directions.R) | 9 files, 37.7 MB | dplyr, readr, ggplot2. [Four designs and figure](../../../14_perturbations/README.md) |
| Is a regional fraction always defined? | [48c](../../../48_inside_genes/section_48c_RNA_check.R), [48d](../../../48_inside_genes/section_48d_four_histone_groups.R), optional [48d2](../../../48_inside_genes/historical/section_48d2_undefined_shares.R) | 11 files, 27.4 MB | data.table, dplyr, GenomicRanges and IRanges. [Support](../../../48_inside_genes/tables/four_support.tsv) |
| Can the same-position estimates be reconstructed? | [79h](../../../79_same_sites/section_79h_laptop.R) and [79i](../../../79_same_sites/section_79i_from_bed.R) | 17 files, 100.4 MB | data.table, digest, jsonlite. [79h alone](../../external/79_portable_inputs.tsv) uses 12 data files, including two ZIPs in `research/investigations`. |
| Can the assignment and chromosome intervals be checked? | [88m18](../../../88_maturation/section_88m18_portable_checks.R) | 16 files, 3.5 MB | Base R. [Run log](reader_j90dj9tn/section_88m18_portable_checks.log) with all 528 level, 5,220 assignment and 684 conditional checks |
| How does a local change differ by age? | [96gd01](../../../96_gene_development/section_96gd01_fixed_fifths.R), [02](../../../96_gene_development/section_96gd02_age_changes.R), [03](../../../96_gene_development/section_96gd03_age_figure.R) and [04](../../../96_gene_development/section_96gd04_amount_balance.R) | 4 files, 28.0 MB | data.table, dplyr, tidyr, ggplot2 and patchwork. [Age figure](../../../96_gene_development/figures/age_effects.pdf) |

All 12 sections succeeded in [the second test](../../../logs/core/reading_isolation_2.log). The [63 outputs](reader_j90dj9tn/outputs.tsv) comprise 61 files identical byte for byte and two PDFs identical in extracted text and every rendered pixel at twice the page dimensions. PDF container bytes can include different creation times. 88m18 verifies the supplied data in memory. The [first test](reader_qmhgzafi/section_88m18_portable_checks.log) omitted the six CG, CAC and conditional files used after the chromosome calculations. They are included in the current list.

## Testing two edits

The [edit check](change_one.R) made two further working copies from these paths. No output in those folders entered the study calculations.

- The [threshold-50 example](change_72b29d77a/threshold_50.pdf) gives exactly the same memberships as filtering the threshold-10 gene IDs by control expression. The script recomputes deciles and fits. All [four sets of estimates](change_72b29d77a/thresholds.tsv) match their respective 14c sweep entries. [The first comparison](change_76b723822/diagnostic.log) found integer versus double storage for eight identical median lengths. The corrected reader declares that field numeric because a median can end in half a base. No tolerance was introduced.
- The [wider position sets](change_72b29d77a/wider_tails.pdf) keep the same gene identities and ordering. The [160 pool values](change_72b29d77a/pool_checks.tsv) agree with unweighted within-gene means followed by equal averaging over the 584 genes. The largest difference is 1.43 × 10⁻¹⁴ points or less. This alternative was used to test editing and labelling. The historical data and figure still use fifths.

[Successful run](../../../logs/core/reading_change_2.log) · [First attempt](../../../logs/core/reading_change_1.log) · [Preserved 96gd files before separating the two cutoffs](../../../index.html#dir/verification/external/iterations/96gd_before_edit). The default numerical and plot tables stayed byte-identical. See [the renewed comparison against the originals](../../../logs/core/verify_96gd0104_3.log) and [the 147 printed values](../../../logs/core/verify_96gd05_2.log).

For the isolated checks themselves, use the [EC2 environment](../../../documentation/execution.md) with private TMPDIR, astra `-B verification/core/reading/isolation.py`, then `Rscript verification/core/reading/change_one.R`. The latter explicitly uses the successful saved input manifest for reproducibility. Both tests create fresh work directories and logs. No fixture directory needs to be transferred.
## What the links and command records establish

[Each numbered section](../../sections.tsv) has a linked guide, a relative command in its first 25 lines, an entry in the [source table](../../coverage.tsv) and a SHA-256 for the current file. The reverse check includes [all helpers](../helpers.tsv). It checks local Markdown, image and table paths, heading fragments, HTML targets, line ranges and PDF page numbers. Archived assignment material, relocated handoff snapshots and preserved drafts under `iterations` retain their earlier location conventions. [Source](../reading_paths.py) · [Initial full index](../../../logs/core/paths_checked_5.log) · [Guide check](../../../logs/core/reading_paths_6.log).

[The command census](../command_index.py) locates 5,142 single-section receipts. Use [commands.tsv](../../commands.tsv) to jump to an example and [all the direct logs](../direct_commands.tsv) to distinguish multiple runs. There are 3,396 distinct numbered sections.

| Strongest individual record found | Sections | Boundary |
|---|---:|---|
| Successful exit, current script digest recorded | 1,623 | The named file matches. Imported files can also matter. Read the study comparison for the exact variant. |
| Successful exit without a current script digest | 876 | The command is recorded. Byte identity of that version is unconfirmed by the exit line. |
| Terminal date without explicit exit code | 888 | These logs identify calls and console output. The study comparisons record which saved results were tested. |
| Salmon run totals | 1 | [10b](../../../logs/rna/10b.1.log) gives 14 adult totals. The missing early FASTQs prevented requantifying those libraries. |
| Interrupted after the first counting pass | 1 | [65a](../../../logs/rna/65a.1.log) saved full intervals. The [separate 65a2–7 route](../../rna/65_runs.md) recovered the paired observations and checked the summit definitions. |
| Full strain workflow unavailable | 7 | The [input check](../../../logs/rna/67d.availability.1.log) stopped at the absent VCFs. None of the seven complete-input routes is counted as a whole-panel reproduction. [67](../../../67_snp_blocks/README.md) gives the checks possible on surviving records. |

A successful exit can include a correctly caught historical error or a branch that reports an unavailable input. For example, [45e](../../../logs/core/45e_history_1.log) prints an expected exception, identifies 405 wider highlighted regions and completes. Use the role and limitation columns for the scope of scientific agreement.

[Direct file readers](../../consumers.tsv) identify 5,337 writer–reader pairs by saved path. Multiple writers can share a destination. [All imports](../imports.tsv) include 6,655 resolved study calls. [Package names](../package_references.tsv) are direct references, including optional branches. [File calls · EC2 preview](../../../index.html#file/verification/core/file_calls.tsv.gz) retain expressions for paths that depend on loops or data values. [The static analysis](../file_calls.R) reads expressions without executing them. It resolves simple variables, imports and declared path defaults. Check any overrides in the chapter. A blank path here is an unresolved expression or an external input.

[All 49 absent local path occurrences](../conditional_paths.tsv) have a documented reason. Two reads depend on a fresh, optional cell-atlas extraction. The other read requires the missing full strain panel. The 46 write sites include optional raw analyses, a program with a separate rerun destination, and a certificate table produced only for a positive result. [Check](../conditional_paths.R) · [Log](../../../logs/core/conditional_paths_1.log).

## Working through the examples

[All 92 R blocks](walk_bf3jrf6f/blocks.tsv) in 78 guides ran in document order, with each guide in its own R process. The [Kirrel3 example](walk_bf3jrf6f/02_documentation_changes.log) recovers 40 CpGs and the four individual differences before averaging. The coordinate example in [92](../../../92_provenance/BED_COORDINATES.md) writes output. Its private rerun recovered [20 byte-identical files](walk_bf3jrf6f/overlay.tsv). [Reviewed code hashes](reviewed_blocks.tsv) · [Test](walkthroughs.py) · [Run](../../../logs/core/guide_examples_1.log).

The [current-text check](refresh.py) reran 47l, 47s and 58a from their saved upstream inputs because the direct command digests belonged to earlier drafts. [All 13 data files](refresh_5dtfzviw/repeated.tsv) are byte-identical. The activity figure has the same text and pixels. [Commands](../../../logs/core/reading_refresh_1.log). The ordinary study paths retain their earlier results.
