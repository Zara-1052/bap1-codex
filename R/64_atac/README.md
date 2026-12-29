# 64 • Which changes in adult chromatin accessibility recur in different animals?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/64_atac/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the direction and replication figure](figures/direction.pdf) and [the counting-unit plot](figures/unit.pdf). The two questions give different answers. At many positions a gain or loss in March has the same sign in the July samples. The balance of gains and losses depends on what we assume stayed constant across libraries.

**Follow one peak from the measurements.** The adult analysis has six control and six mutant ATAC libraries. Replicates 1–3 came from March, 4–6 from July. [64a](section_64a_libraries.R) matches names and dates to [20a](../20_fragments/README.md). All alignments here are from the later 251126 realignment. The original DiffBind BAMs are unavailable.

In the following example `rid` is the original zero-based row number from [64b](section_64b_peak_tables.R). The row with the smallest reported adjusted P lies at chr8 near 28.5 Mb. Use the two measurement tables and the fit below in R from `research/R`. A Mac can read these saved files directly.

```r
peaks <- read.delim("64_atac/tables/universe_fullpeak_autosomal.tsv.gz")
peaks[peaks$rid == 0, ]
counts <- read.delim("64_atac/tables/counts_bed_full_q15.tsv.gz")
counts[counts$rid == 0, ]
fit <- readRDS("64_atac/arithmetic/models/bed_full/RLE_peaks+date.rds")
fit$design
fit$values[fit$rows == "0", ]
subset(read.delim("64_atac/regional/ancestry_flags.tsv.gz"), rid == 0)
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/35_64_atac_README.log)

The table start is the numerical BED start. [64d](section_64d_outer_fragments.R) counts autosomal proper-pair spans that share at least one base with the region and have both ends at MAPQ 15 or higher. [64g](section_64g_depth_and_edges.R) recovers full library sizes. [64h](section_64h_fragment_models.R) assigns these counts to the animals, defines the denominators and fits the mutant-minus-control effect with or without collection date. Estimates and uncertainties come from [the shared Wald fit](accessibility_models.R). The code in [64u](section_64u_figures.R) takes the gain count divided by all significant peaks in this same fit.

## What survives the measurement choices?

| Question | Observations | Follow the calculation |
|---|---|---|
| Does a surplus of gains recur under different denominators? | In date-adjusted tests on 74,435 autosomal full peaks, gains comprise **66.9%** on the full-library scale and **45.5%** under peak RLE. Neither scale measures accessibility per nucleus. | [All seven scales](figures/balance.tsv) and [the independent edgeR tests](read_models/bed/v6_de_summary.tsv) |
| Do selected sites keep their sign? | **85.2–99.5%** on the library scale and **94.1–98.1%** on RLE. Each direction is evaluated in the other six animals. | [64i](section_64i_dates.R), [training and validation counts](figures/heldout.tsv) and [64m](section_64m_independent_models.R) |
| What if the same library collection contributes to selection and scoring? | Apparent agreement is higher. This test is selection-dependent. Only the two separate dates provide the held-out comparison. | [Original pooled selection](replication/pooled_selection.tsv) and [independently selected reference peaks](arithmetic/replication_bed/reference_positive.tsv) |
| Does the earlier peak table count fragments? | Reported concentrations are closer to those reconstructed from individual reads. Counting both mates separately gives **5.9–8.3%** more discoveries than counting assigned pairs in the four historical read comparisons. | [64j](section_64j_count_calibration.R), [64l](section_64l_read_pair_models.R), [call totals](read_models/reported/by_unit.tsv) |
| Does one analysis supply all manuscript numbers? | The 13,422 full-peak calls and 11,364 summit calls are from different fits. The stored volcano and MA titles and all four heatmap matrices point to the latter. Submitted figures remain unavailable. | [Artifact identities](tables/artifact_crosswalk.tsv), [plot titles](tables/plot_titles.tsv), [region history](regions.md) |
| Are gains promoter enriched? | In the annotated full-peak workbook, promoters comprise 24.1% of gains, 10.0% of losses and 28.9% of non-significant sites. The comparison group determines the answer. | [64b3](section_64b3_annotation.R) and [Fisher tests against both reference sets](tables/annotation_references.tsv) |
| Could the linked chromosome explain the regional signal? | Of 3,862 calls in selected 2 Mb bins, 19 overlap the later independent ancestry intervals. The fixed wider chr8 [30,72) Mb mask flags 44. This descriptive overlap cannot exclude more distant effects. | [64p](section_64p_regional_scan.R), [64r2](section_64r2_chr8.R), [mask counts](regional/mask_effects.tsv), [67](../67_snp_blocks/README.md) |

The direction figure uses the source BED boundaries and the arithmetic size divisor used by the installed package. Historical read comparisons fix the published positions. [The correction record](models.md) shows the original and corrected numbers, including the effect of a single base, the common multiplier in DESeq2 and the omitted-library tests.

## Continue from a result

- [Peak sets, artifacts and sample support](regions.md) explains the two report versions, failures of the first consensus rules and incomplete sample support.
- [Models and corrections](models.md) follows call changes, animal offsets, genomic clusters, genotype flags and uncertainty. The source studies are [the ATAC audit](../../reviews/opus_audit/atac_counts/README.md) and [the independent review](../../reviews/opus_audit/atac_counts/verify/README.md).
- [Execution and verification](../verification/rna/64.md) distinguishes the EC2 measurements from table-only steps and documents original inputs, software, replay boundaries and test evidence. [Source map](../verification/rna/coverage.tsv) lists each role separately.

