# 73 · What do the raw Purkinje reads measure?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/73_prefix_comparisons/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [deposited profiles](../72_tet_changes/README.md) show a spatial response after Tet deletion. Can we see it in a read before fitting the two chemical channels? The initial comparison sampled the first seven million R1 sequences from each of four runs. Read order and unequal coverage both matter. Start with the [quality figure](figures/quality.pdf) to see why this is a diagnostic.

## Follow one TKO call

[73a](section_73a_read_assignment.R) takes the [ordered calls from 69i](../69_strand_index/section_69i_prefix_identity.R). The raw prefix has one record per read and site. A read can hit multiple sites. The key `chr1 pc_late core` keeps the union across late Purkinje peaks, with precedence over all flanks in that class. A separate class may reuse the call. [Assignment counts](tables/assignment.tsv) distinguish multiple intervals from the same class and calls already counted within a center.

```r
source("73_prefix_comparisons/read_windows.R")
x <- prefix_data("tkOx")
i <- prefix_membership("tkOx")$events[["chr1 pc_late core"]]
x[head(i), c("read","offset","pos","strand","y","first","strict","p7oppm","wtoppm")]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/56_73_prefix_comparisons_README.log)

The first call is at chr1 BED position 187,510,751. Read 19,989, offset 36 (both zero-based), has T, hence `y = 0`. [The strand map](../69_strand_index/README.md) explains how a T can match a genomic C. A missing assay has no row.

[73b](section_73b_unmatched_reads.R) keeps eight choices in [separate sums · EC2 preview](../index.html#file/73_prefix_comparisons/tables/raw_by_chrom.tsv.gz). Look at the first event per start with and without a baseline subtraction, all events, both halves, joint track support and fitted track differences. The [unmatched contrasts · plain TSV](../reading/tables/73_prefix_comparisons/tables/raw_contrasts.tsv) compare TKO to WT1. The [missing windows](tables/missing_support.tsv) include Hox, where 24 chromosome draws give no events, and sparse central ATAC-loss intersections. A resampled chromosome repeats its events. Replication of the TKO library remains one.

## Balance the four distributions

[73c1](section_73c1_reference_strata.R) requires measured P7 and WT estimates on the other strand. Inspect [which observations were removed](tables/exclusions.tsv) and [the resulting baselines](tables/baseline_by_channel.tsv). The first-start rule precedes the optional 64-base match. The density and P7 bins use the full reference and opposite-strand values, independently of the observed base in the read.

[73c2](section_73c2_match_channels.R) computes the harmonic mean of the four counts in each [supported bin · EC2 preview](../index.html#file/73_prefix_comparisons/tables/match_strata.tsv.gz), then divides by each channel's count to obtain the per-event weight. The matching and subtraction choices vary separately. In the strict late-site cores the P7 match retains 8,712 TKO OxBS, 6,629 TKO BS, 9,295 WT1 OxBS and 10,542 WT1 BS events. All four total weights are 8,411.44. With WT subtraction the OxBS difference is +6.23 points, BS +10.72 and therefore H +4.49.

| TKO minus WT1 5hmCG, percentage points | Center | Flank | Center minus flank |
| --- | ---: | ---: | ---: |
| No matching or subtraction | +2.83 | +5.53 | −2.70 |
| Match CpG density and P7 | +3.87 | +0.52 | +3.35 |
| Same match, subtract WT | +4.49 | +0.96 | +3.54 |

The [complete comparison · plain TSV](../reading/tables/73_prefix_comparisons/tables/raw_support.tsv) gives a genomic interval of +1.24 to +5.81 points in the last row. The early-site spatial estimate with the same choices is −1.24 (−2.87 to +0.16). Matching a distribution still allows different CpGs across assays. Continue to [74a](../74_tet_reads/section_74a_target_dyads.R) for the identical-position test across all six channels.

## Does strong Bap1 loss identify a distinct Tet response?

The weak [prediction results](../72_tet_changes/section_72f_predict_Bap1.R) motivated an exploratory analysis of extremes before inspecting the full raw contrasts. [73d](section_73d_response_tails.R) starts with 764 jointly expressed long genes, ranks the adult Bap1 5hmCG response in the first fold within 48 length and expression strata, and selects 172 genes per tail. See [cut points](tables/cut_points.tsv), [ties and sizes](tables/tail_support.tsv), [gene values · plain TSV](../reading/tables/73_prefix_comparisons/tables/transfer_genes.tsv) and [means](tables/tail_means.tsv). The second fold shows −2.55 vs −0.20 points in Bap1 and +1.48 vs +2.84 points in the deposited Purkinje measurements. Average lengths still differ by about 58 kb.

[73e](section_73e_match_genes.R) solves the [minimum-cost assignment](optimal_pairs.R) for 100 [pairs](tables/raw_gene_pairs.tsv). Compare [balance](tables/raw_gene_balance.tsv) before and after. Standardized adult WT H differences fall from 0.31 to 0.07, while the lab early methylation difference remains 0.20 standard deviations. Both lab genotypes enter the matching averages. Even the closer [paired comparison](tables/paired_means.tsv) is descriptive. The two halves reuse each Purkinje library at different dyads.

## Quality and order

[73f](section_73f_quality_by_region.R) starts again from all exact 64-base events, including low-quality ones. In the TKO OxBS prefix 56.5% of C and 95.3% of T pass Q20. The observed C percentage falls 12.02 points. In BS the drop is 10.08. All four WT drops are below 0.22 points. Inspect [starts and regions](tables/quality_impact.tsv) or [cycles and alleles](tables/quality_cycles.tsv). A different molecule can become first when low-quality calls are removed.

[73g](section_73g_quality_figure.R) switches to paired R1 observations in the [full TKO summaries](../69_strand_index/section_69k_quality_selection.R) before duplicate removal. [The plotted table](tables/quality_plot.tsv) shows the loss concentrated in the earliest blocks. Neither a low score nor the archive order identifies the cause. The two assays cover different sites, so their changes in retention cannot be subtracted to infer a true 5hmCG change.

## Execution and provenance

From `research/R`, run [69d](../69_strand_index/section_69d_map_prefixes.R) and [69i](../69_strand_index/section_69i_prefix_identity.R), [71d](../71_purkinje_sites/section_71d_common_strands.R), [72a](../72_tet_changes/section_72a_center_and_flank.R) and [72d](../72_tet_changes/section_72d_active_genes.R) first if rebuilding inputs. Use 73a → b and 73a → c1 → c2. Sections d → e run independently from 72d. Section f uses 73a, [69d](../69_strand_index/section_69d_map_prefixes.R) and the retained WT2 `.qual` files on EC2. Section g needs only 69k. Other steps can run from saved files on a laptop with the listed R packages. See [verification](../verification/external/README.md#tet-prefixes-and-gene-pairs), [raw methods](../../investigations/tet_reference/raw.md), [quality notes](../../investigations/tet_reference/chemistry.md) and [the timing of each choice](../../investigations/tet_reference/checkpoint.md).
