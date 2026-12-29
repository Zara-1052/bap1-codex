# 29mg  What was counted in supplemental Figure S5?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_merged_genes/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The identified v2 H3K27me1 table contains **20,519 merged RefSeq intervals outside chrM**, including 2,519 with no coding sequence. The earlier label “protein coding genes” misstates the unit. Correcting the wording leaves the original 458 gains and 344 losses unchanged. Restricting to intervals containing a coding member would instead leave 18,000 intervals, 454 gains and 307 losses. Those are descriptive subsets of the unchanged fitted table. Their FDR values use the original testing family.

| Original population | Intervals | Gains | Losses |
|---|---:|---:|---:|
| Non-mitochondrial | 20,519 | 458 | 344 |
| No coding span | 2,519 | 4 | 37 |
| Members on both strands | 1,820 | 51 | 51 |
| More than one member | 8,596 | 249 | 177 |

The three subgroup rows can overlap. [29mg01](section_29mg01_counted_units.R) carries out the independent [review](../../reviews/merged_genes/README.md) using GenomicRanges. It reads the raw BED coding coordinates for all 45,769 transcripts and merges only overlapping spans. Try `NR_160726.1` on chr17. Its two coding boundaries are equal. Its reported interval belongs to the gain tail.

Trace [transcript assignments · EC2 preview](../index.html#file/29_merged_genes/tables/transcript_assignments.tsv.gz) into [22,440 unions · EC2 preview](../index.html#file/29_merged_genes/tables/unions.tsv.gz), [20,526 tested intervals · EC2 preview](../index.html#file/29_merged_genes/tables/reported.tsv.gz) and [1,914 unreported unions · plain TSV](../reading/tables/29_merged_genes/tables/absent_from_report.tsv). After excluding the seven mitochondrial rows, inspect [individual classifications · EC2 preview](../index.html#file/29_merged_genes/tables/non_mito.tsv.gz), [the reported counts](tables/checked.tsv) and [the impact of restricting membership](tables/label_impact.tsv). [29c01–03](../29_coding/README.md) compare multiple releases, merge conventions and coding annotations. [29m](../29_marker/README.md) further limits the analysis to 19,633 autosomal regions. The original plotting program remains unidentified.

Run `Rscript 29_merged_genes/section_29mg01_counted_units.R` in mariner_env from `research/R` after [29c01](../29_coding/section_29c01_historical_units.R) creates [the source receipts](../29_coding/tables/h3k27me1_sources.tsv). EC2 is needed for the raw BED, laboratory v2 and manuscript. All reported and unreported rows can be inspected locally from the saved tables. [Run log](../logs/rna/29mg01.1.log)

[The isolated Bioframe replay](../verification/rna/replay_29_merged.py) ran in Astra with a copy of the exact [review script](../../reviews/merged_genes/check.py). It captured every assignment and produced a summary identical to the former file byte for byte. [Replay log](../logs/rna/replay_29_merged.1.log) · [Field comparisons](../verification/rna/29mg01.tsv) · [Check program](../verification/rna/check_29mg01.R) · [Check log](../logs/rna/check_29mg01.1.log). For a new replay run `python -B verification/rna/replay_29_merged.py` with `MERGED_REPLAY` set to a fresh directory. The verifier uses the delivered replay details and compares counts, endpoints, multiplicities, signs and FDR choices exactly, allowing 10⁻¹² absolute plus relative difference in parsed laboratory floats.
