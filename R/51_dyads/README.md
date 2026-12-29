# 51  Do the changes in 5mCG and 5hmCG occur at the same CpGs?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/51_dyads/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the four comparisons around ATAC losses](figures/starting_levels.pdf). At 3,782 elements with lower accessibility, 5hmCG rises by **5.15 points at the center** and falls by **2.34 points in the flanks**. Centers have many more CpGs below 10% modification in controls. Both windows show a 5hmCG gain in that low range. A common distribution of starting amounts narrows the 7.49-point gap to 0.57 points. This is a statistical comparison. It cannot distinguish substrate availability, saturation, cell mixture or other shared causes.

## Follow a single position

Open [51b](section_51b_same_or_different.R) at the first calculation and inspect the [40 CpGs in 1700020D05Rik](tables/same_gene_example.tsv). In one adult batch, take 5mCG in mutants minus controls. In the other take the analogous 5hmCG difference. The first product is 0.10 × −9.05 = −0.905 squared percentage points. Compare the mean of the 40 products with the product of two gene means. Now pair each CpG with a **different** one in that gene. These three comparisons are separate rows in [the result · EC2 preview](../index.html#file/51_dyads/tables/fractions_products.tsv.gz). The main analysis averages the two assignments of batches to marks.

```r
x <- read.delim("51_dyads/tables/same_gene_example.tsv")
with(x, c(same=mean(m_batch1*h_batch2), locus=mean(m_batch1)*mean(h_batch2)))
x <- read.delim("51_dyads/tables/fractions_products.tsv.gz")
subset(x, panel=="genes" & split=="adult_batch" & series=="multi",
       select=c(component,n,n_site,MH,MH_lo,MH_hi))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/21_51_dyads_README.log)

Across all 17,635 eligible coding bodies, the same-position product is −3.938 and the different-position product −2.360. In 3,514 ATAC-loss centers with at least two CpGs they are +76.55 and +62.85. The product measures direction and magnitude across positions. These observations cannot say whether two marks occupy one DNA molecule.

## Three paths through the calculations

### Choose the observations and contrast

- [51a](section_51a_regions.R) defines [30 panels](tables/populations.tsv), including 25 kb windows and the two P20 selections. Inspect [gene eligibility · EC2 preview](../index.html#file/51_dyads/tables/gene_eligibility.tsv.gz) or [all peak masks · EC2 preview](../index.html#file/51_dyads/tables/peak_eligibility.tsv.gz) before subsetting. The 100 kb group uses vM25 spans. Compare [the distinct vM10 study](../19_long_genes/README.md) before using its name or denominator. [Positions](positions.R) are the zero-based forward C. Center distances are 0–200 bp on either side. Flanks span 501–2,000 bp. Overlapping genes can contribute the same site twice.
- [51b](section_51b_same_or_different.R) builds [per-chromosome matrices · EC2 preview](../index.html#file/51_dyads/tables/fractions_matrix.tsv.gz). For equal-locus averages, each site gets weight 1/n within its locus. [The off-diagonal formula](moments.R) excludes self-pairing. [51c](section_51c_cross_pool.R) applies [17 explicit library assignments · EC2 preview](../index.html#file/51_dyads/tables/split_weights.rds), including two library-sharing tests, three label flips and individual pairs. The [disjoint version](contrasts.R) excludes a common read from the two factors. It cannot remove biases shared by libraries. Compare [library levels · plain TSV](../reading/tables/51_dyads/tables/fractions_libraries.tsv), [chromosome omissions · EC2 preview](../index.html#file/51_dyads/tables/fractions_omissions.tsv.gz) and [the direct 32-track calculation](section_51p_direct_products.R). For the 25 kb grid, the separate dyad-weighted analysis keeps all 17,586,817 positions through successive subdivisions. [Chapter 52](../52_neighbors/README.md) shows the contributions.
- [51g](section_51g_held_out_positions.R) orders sites separately within a region and [splits tied ranks](rank_sites.R) at either quarter boundary. The [worked example](tables/rank_example.tsv) shows how each position contributes. [51h](section_51h_rank_effects.R) compares the same and held-out pools. At 2,538 ATAC-loss centers with four or more CpGs, the high-minus-low difference in 5hmCG change is negative using the same pools. In [the other adult batch](tables/rank_summary.tsv) it is +2.50 or +2.75 points depending on the assignment.

### Compare the amount with the share

In this chapter S is classified 5mCG plus 5hmCG. Its complement U includes unresolved modification. In [the exact counts](../52_neighbors/README.md), S includes those unresolved calls. Compare the denominators explicitly.

1. [51d](section_51d_relative_share.R) weights both shares by the product of the two classified totals. For the same CpGs the weighted 5hmCG share falls by 6.02 points at ATAC-loss centers and 5.74 in their flanks. The absolute amounts change in opposite directions. [Three weightings](tables/share_estimands.tsv) · [Library pairs · plain TSV](../reading/tables/51_dyads/tables/share_library_pairs.tsv) · [Pair ranges](tables/share_dyads.tsv).
2. [51e](section_51e_paired_odds.R) uses [opposing products](relative.R) at identical positions. The pooled ratio and the mean of four pair ratios need not agree. [All ratios](tables/odds.tsv) · [Center minus flank](tables/odds_windows.tsv) · [All 16 pairs per comparison](tables/odds_pairs.tsv) · [Opposite-batch transfer](tables/odds_transfer.tsv).
3. [51f](section_51f_state_products.R) relates the three ratios H/U, M/U and H/M. A common set of two log multipliers would make their signed combination zero. At the ATAC-loss center the combination is +0.579. The [unrestricted reconstruction](tables/state_ratios.tsv) first recovers each measured difference. The [transfer test](tables/state_transfer.tsv) then applies flank ratios to unsigned center exposures in another batch. These exposures use information from both genotypes. [Individual strata](tables/state_pairs.tsv) show variation masked by pooling.
4. [51i1](section_51i1_composition_weights.R) forms [higher products on different pools](composition.R) and checks [144 explicit assignments](tables/distinct_pool_checks.tsv) on every 2,000th dyad. [51i2](section_51i2_location.R) separates a change in the relative weighting of sites from a change in share within sites. With both extra factors the ATAC-loss flank estimate is +5.87 from location plus −6.56 from within-position share, net −0.69 points. These are [weighted summaries](tables/composition_location.tsv) of different sampled populations.

### Compare like starting states

1. [51h baseline bins](tables/baseline_summary.tsv) estimate the starting state in a separate pair of control pools. [51j](section_51j_paired_sites.R) requires [nonempty support on both sides · EC2 preview](../index.html#file/51_dyads/tables/paired_support.tsv.gz). For each of four assignments [the calculation](baseline.R) uses the other control from each adult batch and its sex-matched mutant to measure the response.
2. [51k](section_51k_match_across_elements.R) balances the two distributions in the panel as a whole. With one-point bins, weighting by the distribution of centers gives +5.16 and +5.39 points. Targeting flanks gives −3.63 and −2.27. [Every split · EC2 preview](../index.html#file/51_dyads/tables/matched_splits.tsv.gz) · [Support before reweighting · plain TSV](../reading/tables/51_dyads/tables/matched_support.tsv) · [Averages](tables/matched_average.tsv) · [One set of position weights · plain TSV](../reading/tables/51_dyads/tables/matched_example.tsv).
3. [51l](section_51l_match_within_elements.R) requires support in the same element. Inspect [the weights](within.R) and [included positions · plain TSV](../reading/tables/51_dyads/tables/within_example.tsv). With five-point bins in 2,050–2,089 supported ATAC-loss elements, the 5hmCG gap is −0.11 points after matching versus +6.53 using all sites in those elements. A second analysis compares share extrema within one window. [Availability](tables/within_counts.tsv) · [All splits · EC2 preview](../index.html#file/51_dyads/tables/within_splits.tsv.gz) · [Summary](tables/within_average.tsv). The [later neighbor comparison](../52_neighbors/section_52b_neighbor_pairs.R) arose after this result.
4. [51m](section_51m_distance_bands.R) compares support at 15 distances including the primary center and flanks. [51n](section_51n_distance_profiles.R) reports [all seven groupings · EC2 preview](../index.html#file/51_dyads/tables/distance_libraries.tsv.gz) and [paired intervals · EC2 preview](../index.html#file/51_dyads/tables/distance_summary.tsv.gz). [51o](section_51o_starting_levels.R) redraws the [starting-level figure](figures/starting_levels.pdf) from these estimates, 51h and 51k. Its [plot data · EC2 preview](../index.html#file/51_dyads/tables/starting_levels.rds) include every contributing denominator.

## Running and checking

Run from `research/R`. The [original methods](../../investigations/dyads/methods.md) trace the study order. The [chronology](../../investigations/dyads/predictions.md) separates the initial hypothesis from the exploratory neighboring-site test. [The outside assessment](../../reviews/dyads/assessment.md) explains why a spatial change in sign is insufficient evidence for separate regulatory mechanisms.

The full 51a build uses the [47](../47_progression/README.md), [40](../40_spatial/README.md) and [41](../41_development/README.md) inputs. Rerun 51b–c together and then d–f. Sections g–h, i1–i2 and j–l independently start at 51a plus the [01 site arrays](../01_measurements/README.md). The 20 kb mask in 51m and direct BigWig read in 51p require EC2 data. For a laptop start at any linked table, 51d–f with pooled RDS, 51k–l with the paired site files or 51o with the saved summaries. [Verification results](../verification/external/README.md) distinguish direct rereads, cohort support and numerical precision.
