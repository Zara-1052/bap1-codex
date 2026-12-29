# 65w–x · Where could a peak have landed?

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/65_histones/05_placement/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Compare both orientations](figures/placement.pdf) of the same overlap. Developmental and adult H2AK119ub losses share 1,003 pairs. If the developmental regions move uniformly inside their own measured footprint, the expectation is 3,279. If the adult regions move, it is 844. The result changes from a deficit to an excess even though the observed number of overlapping pairs is identical.

The chromosome-prefix error in the historical tests is separate from the choice of a background population in [65t](../04_overlap/README.md). Here a query keeps its measured width. A placement is legal if it fits completely in one merged interval of the declared footprint. Sampling is uniform over integer starts across the autosomes with replacement. Overlaps between relocated queries are allowed. Multiple target hits count separately in the H2AK119ub and H2A.Z matrices. [31i](../../31_panels/section_31i_placements.R) covers the historical one-hit statistic, including the 64 adult 4M entries. Do not count the repeated 4M entries as another experiment.

## Follow the loss comparison

1. [65w](section_65w_placement_inputs.R) rebuilds the [59 staged sets](tables/staging.tsv) before and after masking. Inspect `age$fullpeak$Dev_dn` and `age$universe$Dev` separately. The [October H2AK119ub · EC2 preview](../../index.html#file/65_histones/05_placement/tables/S1G_candidate.rds) and [August H2A.Z · EC2 preview](../../index.html#file/65_histones/05_placement/tables/H2AZ.rds) inputs preserve the original interval arithmetic to isolate the placement mistake. For H2A.Z there are distinct summit and full-peak inputs. The historical late ubiquitin paths have moved. [The retained alternatives](tables/source_files.tsv) give exactly the same sorted rows as the staged inputs.
2. [65w4](section_65w4_legal_placement.R) locates every [supported H2AK119ub query · EC2 preview](../../index.html#file/65_histones/05_placement/tables/S1G_candidate_fullpeak_supported.tsv.gz). For length L and width w, a segment contributes max(0, L − w + 1) positions. For each overlapping target subtract starts that fit entirely on either side. [The arithmetic](allowed_starts.R) counts each pair separately. Inspect `example$widths` for the number of eligible starts, query multiplicity and corresponding overlap mass. [65w3](section_65w3_exhaustive_starts.R) enumerates small cases including duplicated targets.
3. [65x](section_65x_integer_rank_draws.R) makes an independent check. A rank identifies one legal start, first by segment, then by offset. [The exhaustive rank check](tables/exhaustive_ranks.tsv) covers every legal position at 11 widths. Seed 11472 then generates 512 complete reassignments of each of eight real query sets. [Each trial · plain TSV](../../reading/tables/65_histones/05_placement/tables/draws.tsv) and all [16 intervals](tables/simulated.tsv) are saved. These describe variation under the placement model. They cannot quantify replication across animals.
4. [65x2](section_65x2_expected_pairs.R) and [65x3](section_65x3_placement_consequences.R) compare the legal and historical expectations at identical supported queries. The [836 ordered cells](tables/pair_expectations.tsv) retain both the entire old query set and its supported subset. [The figure data](figures/expected_counts.tsv) give observed counts, predicted means and simulated ranges.

| Different-group comparisons | Reversed sign of observed minus expected | Reversed and originally starred | Reversed among counts ≥10 |
| --- | ---: | ---: | ---: |
| Developmental and genotype H2AK119ub | 13/24 | 12 | 9/17 |
| H2A.Z, full peaks | 149/360 | 129 | 80/113 |
| H2A.Z, summits | 76/360 | 61 | 4/22 |

Every reversal was from an apparent excess to a deficit. The post hoc floor of ten requires the observed and both expected counts to reach ten. [Membership and signs](tables/changes.tsv), [historical stars](tables/star_counts.tsv) and [the sensitivity](tables/reversals.tsv) distinguish the comparisons. None of these changes a biological genotype call. The older stars used invalid placements and can refer to a larger set. No replacement significance stars are assigned.

## Does the missing first base matter?

[65w7](section_65w7_inclusive_starts.R) uses the [original test rows · EC2 preview](../../index.html#file/65_histones/04_overlap/tables/reports.rds) and the [three default summit releases · EC2 preview](../../index.html#file/65_histones/01_runs/tables/reports.rds) to identify inclusive H2AK119ub starts. In particular, the [full-width adult overlay](../../92_provenance/section_92o1_overlay_members.R) matches all 40,852 staged adult peaks. [The 50 bp calculation](../../92_provenance/section_92o3_overlay_coordinates.R) considers a different unit. Here we subtract one from each verified start, leave the right end fixed and repeat the mask, merging, support test, expectation and 512-draw comparisons in that order. The H2A.Z family lists and original choice of which sites to test remain fixed.

- In the adult full-peak comparison, [restoring the left endpoint · EC2 preview](../../index.html#file/65_histones/05_placement/coordinates/matched_rows.tsv.gz) excludes five additional background peaks, including a gain on chr5 whose BED start is 129,455,999. This also changes which shorter summits fit inside that footprint. [Five of 744](coordinates/summary.tsv) different-group pair counts change by one. The largest change in legal expectation is 0.494 pairs.
- In a second comparison we also convert the developmental and early genotype H2AK119ub full peaks and the adult default summits. All 11,500 staged adult summits have exact coordinates and matching directions in [version 2](coordinates/summit_versions.tsv). All [89 other significant autosomal calls](coordinates/omitted_401.tsv) there meet the mask under both conventions. [Nine of 744](coordinates/changes.tsv) different-group pair counts now change by at most two. The largest change in expectation among these comparisons is 0.650 pairs.
- The excess signs, direction reversals and count-floor decisions agree throughout. The [seven example counts](coordinates/expected_counts.tsv) stay fixed while the legal means and some simulated limits change. The [sensitivity figure](coordinates/placement.pdf) displays the small shifts. [65x4](section_65x4_coordinate_effects.R) gives the arithmetic. Inspect [all masking](coordinates/mask.tsv) and [query-by-query support · EC2 preview](../../index.html#file/65_histones/05_placement/coordinates/support.tsv.gz) before interpreting a difference.

## Historical diagnosis only

The old code supplied intervals as a genome. The installed randomizer accumulated each **end** as though it were the length of another chromosome. Thus a row ending at E contributed positions throughout [0, E), including positions outside the allowed regions. Overlapping prefixes introduced repeated copies of the same bases. [65w2](history/section_65w2_prefix_draws.R) recovers 30 streams per query from seed 42. [65w5](history/section_65w5_archived_statistics.R) combines the 46 new sets of 10,000 [pair-count draws](../../index.html#dir/65_histones/05_placement/history/draws) with the [recovered one-hit draws](../../31_panels/historical/section_31i3_randomization.R). It reproduces [900 archived cells](history/statistics.tsv).

The historical colour uses odds of overlapping **bases** clipped to the nominated footprint. The star refers to the permutation count of peaks or pairs. Among distinct contrasts, the historical log₂ base odds and z-score signs disagree in 13/48 adult cells and 11/24 S1G cells. See [the two measures](tables/bp_odds.tsv) and [65w6](history/section_65w6_historical_figures.R) for the explicitly labelled [adult](history/adult_fullpeak_historical.pdf), [S1G](history/S1G_candidate_fullpeak_historical.pdf), [H2A.Z summit](history/H2AZ_summit_historical.pdf) and [full-peak](history/H2AZ_fullpeak_historical.pdf) displays. The [original diagnosis](../../../reviews/final/histone/placements.md) and [verification](../../verification/rna/65_overlap.md) distinguish the reconstruction from the corrected recommendation.

## Running

From `research/R` use each script's plain Rscript command. The primary analysis needs 65w, 65w4 and 65x under mariner_env. Run 65w3 for the independent exhaustive check. The supplied 65w tables permit starting at 65w4. Exact draws require the documented NumPy stream. The [figure](section_65x3_placement_consequences.R) can be redrawn from transferred tables with ggplot2, data.table and Cairo. EC2 used cleave.

To verify the obsolete calculations on EC2, reproduce [31i and its historical branch](../../31_panels/README.md), run 65w2 then 65w5 in mariner_env and 65w6 in cleave. With the linked [31i table](../../31_panels/tables/geometry/crosswise_fullpeak.tsv) and historical statistics supplied, 65x2 uses the saved legal calculations directly. It does not need a new permutation run.

For the start-coordinate sensitivity, first run [65c](../01_runs/section_65c_report_versions.R), [65t](../04_overlap/section_65t_tested_peaks.R), 65w and 65w7. Both available variants use the same 65w4 and 65x sections. These examples assume mariner_env with the documented NumPy installation.

```sh
HISTONE_COORDINATES=adult_full Rscript 65_histones/05_placement/section_65w4_legal_placement.R
HISTONE_COORDINATES=adult_full Rscript 65_histones/05_placement/section_65x_integer_rank_draws.R
HISTONE_COORDINATES=ub_reports Rscript 65_histones/05_placement/section_65w4_legal_placement.R
HISTONE_COORDINATES=ub_reports Rscript 65_histones/05_placement/section_65x_integer_rank_draws.R
```

Run 65x4 in cleave once the unadjusted 65x3 and both new calculations exist. It also works from the transferred tables.
