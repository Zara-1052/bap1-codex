# 75 · Can the sequencing and Bap1 measurements be compared at the same places?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/75_shared_regions/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The raw comparisons in [74](../74_tet_reads/README.md) gave each site equal weight across a group. Here the question is about an average gene or an average accessible element. An element must contribute both a center and a flank, and all measurements refer to the same CpG dyads.

## From one observation to a regional mean

1. [75a](section_75a_shared_counts.R) starts with 5,163,171 dyads from [71d](../71_purkinje_sites/section_71d_common_strands.R). Each has lab measurements in all sixteen pools and at least one orientation present in all four deposited Purkinje profiles. The [strand example](tables/example.tsv) at chr1 BED position 3,047,479 shows why requiring raw coverage in all six assays on one strand differs from allowing coverage across a dyad. The latter admits this position. Compare [the number lost under each rule](tables/selection.tsv).
2. [75b](section_75b_shared_windows.R) applies the [channel choices](comparable_dyads.R), including the preference for R1 at a strand with R2 used only if R1 is absent. A single peak can be measured at its center without any nearby measured flank. [The pre-pairing table](tables/shared_windows.tsv) counts both observed and absent windows. Inspect the [dyads](tables/example_sites.tsv) and [window means](tables/example_region.tsv) for peak 94,595. Just one dyad contributes to its center. Its signed TKO estimate of −100 points comes from retaining C in OxBS but observing only T in BS. It illustrates the noise of a subtraction at low coverage. It cannot represent a true negative concentration.
3. [75c](section_75c_equal_regions.R) pairs the windows by anchor ID, within chromosome and support. Each retained element gets one vote. An individual dyad may appear at several elements. See [included IDs · EC2 preview](../index.html#file/75_shared_regions/tables/included_ids.rds), [the WT1 trace · plain TSV](../reading/tables/75_shared_regions/tables/wt1_late.tsv), [group support](tables/panel_support.tsv) and [estimates · EC2 preview](../index.html#file/75_shared_regions/tables/same_regions.tsv.gz). In that table `sites` counts central occurrences even on a flank row. `flank_sites` gives the paired flank count.

```r
source("75_shared_regions/region_changes.R")
x <- readRDS("75_shared_regions/regions/chr1.rds")
hit <- subset(x, id == 94595 & window != "gene" & mode == "r1_or_r2" &
                control == "both" & support == "matched6")
region_effects(hit)[, c("id","window","n","raw_h","raw_clip","pub_h","ba_h")]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/58_75_shared_regions_README.log)

For late Purkinje sites the first four-channel comparison used TKO and WT1. It showed +2.98 points in the center and −2.08 in flanks over 7,274 anchors. With WT2 alone it gives +5.57 and +2.87 over 6,608 anchors. These estimates differ in control **and** eligibility. Requiring all six assays leaves 4,744 of 48,105 original anchors, with 6,905 center and 12,549 flank occurrences. Their signed TKO-minus-equal-WT-mean estimates are +3.53 and +1.41. Use [76](../76_tet_controls/README.md) to vary control choice while holding the 4,744 sites fixed.

[75d](section_75d_equal_dyads.R) returns to a union of windows with center priority, keeping the common track and lab requirement. Inspect [the sums · EC2 preview](../index.html#file/75_shared_regions/tables/reconciled_by_chrom.tsv.gz) before [the contrasts · EC2 preview](../index.html#file/75_shared_regions/tables/reconciled.tsv.gz). Under pooled WT counts the R1-preferred spatial change is +3.80 points. This comparison gives more weight to areas with many measured dyads and can admit an unpaired center. Pooling also expands eligibility beyond the six-channel set.

## Does one perturbation identify the genes responding to the other?

In the 764 jointly active long genes the signed TKO and adult Bap1 changes in 5hmCG have [Spearman correlation · plain TSV](../reading/tables/75_shared_regions/tables/same_correlations.tsv) 0.028 at six-channel support. At 25 or more observed dyads, 668 genes remain and the correlation is 0.020. The comparison to the deposited TKO change reuses reads and cannot provide an independent replicate.

[75e](section_75e_reverse_pairing.R) tests the exploratory [response tails](../73_prefix_comparisons/section_73d_response_tails.R) and [100-pair choice](../73_prefix_comparisons/section_73e_match_genes.R) with opposite training assignments. The [tail records · plain TSV](../reading/tables/75_shared_regions/tables/transfer_members.tsv) and [pair indices](tables/alternate_pairs.tsv) show that only 34 strong and 42 weak matched members recur. In the two directions the held-out Bap1 differences are −1.91 and −2.21 points, but the six-channel TKO differences are −1.68 (−3.38 to +0.03) and +0.24 (−2.02 to +2.16). [Both tests](tables/alternate_genes.tsv) reuse the same Purkinje data. The gene ranking transfers poorly across the perturbations.

## How can H rise while its share falls?

[75f](section_75f_modified_pool.R) writes H as the product of total modification S and the H fraction of S. At the late-site centers, the increase in the modified pool contributes +5.78 points of H while its falling H share contributes −2.25. In long genes the corresponding terms are +1.71 and −1.26. For Bap1, on those same genes they are −0.08 and −1.09. This [arithmetic decomposition · plain TSV](../reading/tables/75_shared_regions/tables/composition.tsv) uses a ratio of means. [Gene-level ratios · EC2 preview](../index.html#file/75_shared_regions/tables/share_genes.tsv.gz) answer a different question. Check [the signs](tables/share_signs.tsv) at 25 dyads. Seven of 668 long genes have a negative signed H in at least one Purkinje group. Do not interpret every individual direction as a reliable biological response.

## Run order

From `research/R` use 75a after [69h](../69_strand_index/section_69h_run_support.R) and [71d](../71_purkinje_sites/section_71d_common_strands.R) on EC2. Sections b and d also need [01b measurements](../index.html#dir/01_measurements/sites) and [70b tracks](../index.html#dir/70_purkinje/grid). Section d uses [74a windows](../74_tet_reads/section_74a_target_dyads.R). With [saved regional profiles](../index.html#dir/75_shared_regions/regions), c, e and f can run separately on a laptop using [72a draws · EC2 preview](../index.html#file/72_tet_changes/tables/chromosome_draws.rds), [72d groups](../72_tet_changes/section_72d_active_genes.R) and the saved 73d–e inputs. See the [historical reasoning](../../investigations/tet_reference/genes.md), [full estimation details](../../investigations/tet_reference/full_methods.md) and [verification](../verification/external/README.md#tet-matched-regions).
