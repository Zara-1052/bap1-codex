# 59dn · Does neural Dnmt3a deletion affect the same two classes of cerebellar DNA?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/59_cerebellar_dnmt/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the library and strand figure](figures/gabel.pdf) and [the table behind it](figures/figure.tsv). In the [Bap1 comparison](../56_mixtures/README.md) the two groups of normal gains moved apart. In the Gabel experiment both groups had substantially less modified CG after neural Dnmt3a deletion. A uniform loss of writer activity cannot by itself explain the extra acquisition in the Bap1 group with lower H3K27ac.

These are two floxed control and two Nestin-Cre deletion libraries of whole cerebellum at 10–11 weeks. A chromosome interval keeps all four libraries fixed. The [study plan](../../investigations/cerebellar_dnmt/plan.md) separates earlier predictions from later controls prompted by the data. A single locus can lack a measured side. Even two measured sides can be from different DNA molecules.

## Start with the measurements

[01](section_59dn01_sparse_grid.R) joins the [Gabel CG rows](../56_gabel/README.md), [He reference strands](../56_direction/section_56d_paired_bismark.R) and [53g window assignments](../53_sequence/section_53g_populations.R). Of 11,838,557 laboratory positions in eligible windows, 11,827,266 have an exact reciprocal 8-mer. Keep 4,336,971 positions observed in at least one sparse library or on both sides of the pooled eight-week reference. A position in that last set need not have a sparse observation. [Eligibility](tables/eligible.tsv) · [Selected positions per chromosome](tables/derived.tsv)

[02](section_59dn02_common_and_single.R) starts with a single library and two observed rates at a CpG. For total modification, average its measured sides before averaging the dyads. For direct strand preference, require both sides. The normal-reference sensitivity includes singly covered sites. For a lone forward observation, double its deviation from a separate normal dyad mean. Reverse the sign on the reverse strand. The resulting estimate can exceed 100 points in magnitude.

```r
source("59_cerebellar_dnmt/sparse_measurements.R")
p <- dnmt_panel("chr19")
i <- which(p$pos == 3429752L)
p$g[i, "flox1", , ]
p$he[i, , , ]
ref <- normal_he(p$he)
rowMeans(ref[i, , drop = FALSE])
dnmt_member(p$tags, "gain", "11")[i]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/33_59_cerebellar_dnmt_README.log)

For that site the only measured side is reverse and fully protected. A normal dyad mean of 36.74% gives −126.52 points. [03](section_59dn03_sampling_adjustment.R) asks whether a constant library-level change could produce a slope merely because one side is observed more often. It estimates and subtracts that sampling component. Read [the formula](sparse_coefficients.R) beside [the minimum coverage table](tables/fitting_limits.tsv). No mean is estimated below 30 contributing units on any omission. A regression needs 100 dyads. Small observed groups still have [raw support records · plain TSV](../reading/tables/59_cerebellar_dnmt/tables/support.tsv).

## Total versus orientation

[04](section_59dn04_cerebellar_deletion.R) compares deletion minus control after averaging libraries with equal weight. For shared-side and shared-window comparisons, it averages the four possible cross-genotype pairings. Those pairings reuse libraries. Four overlapping assignments of P12 and adult controls define the normal-screen groups.

| Region | Total difference in points [95% genomic interval] |
| --- | ---: |
| Normal gain | −34.60 [−35.33, −33.87] |
| Stable | −3.72 [−4.10, −3.34] |
| Gain with higher H3K4me3 and RING1B (KR) | −32.66 [−36.72, −28.60] |
| Gain with lower H3K27ac (Aclow) | −37.23 [−39.62, −34.85] |

Both chromatin groups exclude windows that meet both criteria. The difference between them is imprecise. [All 11,326 effects · EC2 preview](../index.html#file/59_cerebellar_dnmt/tables/effects.tsv.gz) include a later adjustment of the displaced +21 term. The [earlier specification · EC2 preview](../index.html#file/59_cerebellar_dnmt/historical/effects.tsv.gz) contains 9,541 effects. The [1,785 additions · plain TSV](../reading/tables/59_cerebellar_dnmt/tables/displaced_adjustment.tsv) include the normal-gain change from +0.87 before adjustment to +0.06 after adjustment for the seven-week reference.

The direct normal-gain A slope fell 5.51 points per score SD [−9.61, −1.40] with only 247–439 paired CpGs per library and screen. A matched sequence estimate gives −4.45. The uncertainty and the assumptions differ.

- [05](section_59dn05_balance_inputs.R) distinguishes the dyad-level GC and normal reference bins from separate strand observations. [06](section_59dn06_matching_mass.R) keeps the smallest common mass in each cell. It excludes self-complementary sequences from the orientation test. [07](section_59dn07_balanced_effects.R) repeats that match on each omission. [Mass and effective sizes](tables/balanced_support.tsv) · [Matched results · plain TSV](../reading/tables/59_cerebellar_dnmt/tables/balanced_effects.tsv)
- [08](section_59dn08_only_modified_call.R) is a later check. With exactly one call on each side, the odds of the forward side carrying the only protected call have a fitted A coefficient shift of −0.378 log₂ [−0.875, +0.119] at gains. This leaves zero in the interval. The [conditional test](tables/allocation.tsv) does not settle the mechanism.
- [09](section_59dn09_reverse_lookup.R) remaps chr10 in the opposite lookup direction. [10](section_59dn10_direct_estimates.R) reads every selected gain word under screen 11 directly from FASTA and the biochemical scores from the workbook. [11](section_59dn11_expanded_words.R) checks matched estimates with both word orientations in a regression with intercept. [12](section_59dn12_deletion_figure.R) makes the two panels from saved tables.

## Could filtering reads carrying protected CH explain the deficit?

[13](section_59dn13_read_registry.R) connects the GEO and ENA records and distinguishes read pairs from the supplementary read counts. **The eight FASTQs and four full per-call tables are absent.** The summary comparisons below start from the archived exclusive class counts, support and library estimates. This limits verification of the raw filter exercise. The primary analysis above starts instead at the six measured CG releases.

[14](section_59dn14_first_read_pairs.R) uses one logged real pair per run. [15](section_59dn15_known_fragments.R) reconstructs an independent known-answer exercise. [16](section_59dn16_protection_calls.R) shows mismatches, overlapping mates, deduplication, quality and the distinction between successive protected CHs and any three. The [five calls in the real example](raw/logged_calls.tsv) have no standing as library-wide estimates. [17](section_59dn17_available_mates.R) checks for complete inputs and tests deduplication across input batches. [18](section_59dn18_raw_positions.R) reconstructs the full target grid and tests those real calls for overlap. [19](section_59dn19_filter_recovery.R) calculates the bounds, agreement rates and 540 available point contrasts from retained summaries. [Scope by library](raw/comparison_scope.tsv) · [Filters and bounds](report/filter_limits.tsv)

Excluding reads with a run of three protected CHs shifted the normal-gain contrast by −0.066 points according to the supplied library measurements. The maximum change allowed by the affected dyads was 1.93 points over the four screens. Excluding every read with any protected CH instead changed the estimate by +7.24 points. These statements concern a restricted alignment subset. Losses before archive submission are unknown.

[20](section_59dn20_report_tables.R) rebuilds the reported rows for [the main result](report/total_by_group.tsv), [support](report/screen11_support.tsv), [strand estimates](report/direction.tsv), [raw sensitivity](report/read_filter.tsv) and [read agreement](report/read_overlap.tsv). The latter intervals are labeled by source. The first deletion library's adjusted coefficient rounds directly to +0.84. [Rounding alternatives](report/rounding.tsv) illustrate why a half-up step applied to an already rounded number could instead give +0.85. The earlier formatting routine was not retained.

## Run or change a decision

Run from `research/R`. For estimates run 01 → 02 → 03 → 04. For matching run 01 → 05 → 06 → 07. Section 08 uses 01 and 03. Sections 09–11 are independent checks of the saved measurements. On a laptop start at 04 with the saved effect files, or 12 with the tables from 03, 04 and 07. Rebuilding the raw sequence checks needs the EC2 workbooks and reference genome.

For the filter sensitivity run 13–19 in order. To use restored inputs set `BAP1_GABEL_READS` to the directory containing the registered files and rerun 13, 17, 18, 19, 20. No retrieval is automatic. Changes in source labels or age masks propagate through both the genotype comparisons and the selection in 18. Changing the marker classification affects regional contrasts and the figure. Changing only the CH rule affects the filter branch.

[Original methods](../../investigations/cerebellar_dnmt/methods.md) · [Raw check](../../investigations/cerebellar_dnmt/filter.md) · [Verification](../verification/external/README.md#cerebellar-dnmt3a-deletion)
