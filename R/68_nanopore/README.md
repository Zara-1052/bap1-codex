# 68 · Can both modification states be measured on each DNA strand?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/68_nanopore/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The published nanopore BEDs encode calls on each strand separately. The two marginals at a dyad need not come from the same molecule. The study supplies four technical libraries from two control cerebella, both eight-week-old females. [The study's original record](../../investigations/nanopore/README.md) and [source limitations](../../investigations/nanopore/inputs.md) explain the role of this comparison.

## From one source row to a common laboratory position

1. [68a](section_68a_cerebellar_libraries.R) checks [sample identities](tables/samples.tsv) and [all source digests](tables/downloads.tsv) from the retained files. [68e](section_68e_archive_identity.R) links each library to its two runs and reads publication tables from the original DOCX. An early 12-run assumption missed a commercial reference archive. The [saved locality response](tables/archive.tsv) lists 13 runs, including eight for the mice. The historical range queries did not retain their input bytes. No remote restore was attempted.
2. [68b](section_68b_reciprocal_contexts.R) uses the [2bit and gap-block calculations](reference_blocks.R) to keep mm39 unknown sequence and lower-case masks distinct. The whole 8-mer must map in one block to the homologous chromosome and return on the correct strand. [53e](../53_sequence/section_53e_flanks.R) supplies source word IDs. Of 18,698,728 input CpGs, [18,695,200 have exact oriented matches](tables/mapping.tsv), including 77,362 reversals. An unmapped site stays in order with target −1 and strand zero. [68c](section_68c_mapping_check.R) reads every inversion, random matches and block-edge probes by an [independent method · EC2 preview](../index.html#file/68_nanopore/tables/checked_probes.tsv.gz).
3. [68d](section_68d_bed_counts.R) parses the paired h and m rows and checks that they report the same reads. The [count definitions](bed_counts.R) keep H, M, canonical C, deletions, confidence failures, different bases and no calls. Only the first three count toward valid coverage. CpGs already masked from the incoming data never acquire an observed percentage. [68f](section_68f_technical_totals.R) compares [reported and reconstructed totals](tables/public_totals.tsv). The [first headings](tables/public_totals_initial.tsv) made three all-depth totals look depth-specific.
4. [68g](section_68g_direct_rows.R) reads locations ending in 123 again from the four source files without assuming that adjacent rows belong together. See [the full array comparisons](../verification/external/68d_arrays.tsv) and [independent direct checks](../verification/external/68g.tsv).

The [original chromosome example](../../investigations/nanopore/reproduce.md) has a different denominator from the window analysis. [68h](section_68h_chromosome_14.R) starts with all 841,883 positions on chromosome 14. Of 527,527 visible positions, 481,099 have at least five valid calls in **each strand and each library**. Among these, 38,739 reverse orientation between assemblies. [Exact comparison](../verification/external/68h.tsv) · [Counts](tables/example_coverage.tsv).

From `research/R`, inspect a reversal on chromosome 14. The column order follows mm10. The first and second matrices are technical repeats of mouse 2.

```r
source("68_nanopore/nano_inputs.R")
map <- read_nano_map("chr14")
x <- nano_counts("chr14")
usable <- readRDS("68_nanopore/tables/chr14_members.rds")
i <- which(map$strand < 0 & usable$use)[1]
c(mm10 = map$pos10[i], mm39 = map$pos39[i], step = map$strand[i])
x[i, , , ]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/45_68_nanopore_README.log)

Use the commands in each header from `research/R`. Rebuild 68a and 68e from [the original public source set](../../investigations/nanopore/reproduce.md) on EC2. Run 68b after [04a](../04_reference/README.md) and 53e. Then 68c and 68d, followed by 68f and 68g. The per-chromosome data in [56c](../56_direction/section_56c_common_sites.R) and the [62 mixture checks](../62_mixture_critique/README.md) already use the regenerated measurements. Individual saved arrays are portable to a Mac. Follow the [common sites](../68_sites/README.md) into the age comparison.

## Continue from the counts

| Question | Section | What to inspect first |
| --- | --- | --- |
| Where can both assays be measured? | [68ns Shared sites](../68_sites/README.md) | [Raw strand examples · plain TSV](../reading/tables/68_sites/tables/example_counts.tsv) |
| What did the pilot reveal about H and its denominator? | [68nm Amount and share](../68_amount/README.md) | [Figure](../68_amount/figures/composition.pdf) |
| Do individual dyads show both signs? | [68nd Direct pairs and controls](../68_pairs/README.md) | [Counts](../68_pairs/tables/cooccurrence_counts.tsv) |
| Does the favored side change on reserved chromosomes? | [68no Orientation](../68_orientation/README.md) | [Matched figure](../68_orientation/figures/orientation.pdf) |
| Could a fixed sequence bias generate this difference? | [68od Odds](../68_odds/README.md) and [68nr Rank](../68_rank/README.md) | [Longer contexts](../68_odds/tables/technical_comparisons.tsv) |
| Which part carries across tissues and assays? | [68nt Tissues](../68_tissues/README.md) | [Cortical comparison](../68_tissues/figures/tissues.pdf) |
| What does this tell us about Bap1? | [68nb Response](../68_response/README.md) | [Prediction increments](../68_response/tables/predictive_value.tsv) |

The original [chronology](../../investigations/nanopore/history.md) distinguishes first plans from follow-ups. See the [complete output crosswalk](../verification/external/68_release_map.tsv), [launch attempts](../verification/external/68_attempts.tsv) and [source integrity results](../verification/external/68_sources.tsv) for historical versions and evidence.
