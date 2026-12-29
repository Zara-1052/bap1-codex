# 56sa · How much of the WGBS pilot finding survives an independent calculation?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/56_strand_audit/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the paired slopes](figures/paired_slopes.pdf). Among CpGs in normal gain windows, the association between strand modification and DNMT3A sequence preference is weaker in each mutant. The evidence is clearer in 3139 versus 3391. Mouse 3201 has both strands observed at only **0.29%** of the selected sites by screen weight. Accounting for a stable-site coverage profile changes this pair's estimate from −2.82 to −0.10.

| Change per SD of the strand score difference | Both sides observed in each mouse separately | Shared sites with only the same side observed |
| --- | ---: | ---: |
| 3391 minus 3139 | −3.12 [−4.26, −1.99] | −3.15 [−4.41, −1.89] |
| 3201 minus 3200 | −2.82 [−6.25, +0.62] | −1.43 [−3.94, +1.09] |
| Equal pair mean | −2.97 [−4.83, −1.11] | −2.29 [−3.76, −0.82] |

The entries are percentage points. Each interval deletes one autosome jointly across the comparison and holds the four male mice fixed. Neither design provides a biological uncertainty interval. The mice also occur in the evoC pools. The [independent review](../../reviews/strand_audit/README.md) used the same samples and supplied hypothesis. [Its first plan](../../reviews/strand_audit/plan.md) and [initial interpretation](../../reviews/strand_audit/initial.md) precede the explicit [comparison to 56pi](section_56sa13_reconcile_units.R). The second design above requires absence of the opposite strand in **both** mice, making it disjoint from the first within each pair.

## From counts to a signed coefficient

1. [56sa01](section_56sa01_raw_calls.R) reads all four [coverage files](tables/raw_libraries.tsv), comparing total modified and unmodified Cs to the original Bismark summaries. [56sa02](section_56sa02_gain_grid.R) matches each zero-based observation to the C or G of a shared dyad on the [53e grid](../53_sequence/section_53e_flanks.R). [Exclusions](tables/excluded.tsv) track positions that cannot enter the analysis. The 500 bp tile and wider 4 kb clearance follow [45a](../45_acquisition/section_45a_windows.R). The repeat field belongs to the [tail annotation · EC2 preview](../index.html#file/45_acquisition/tables/windows.rds). Skipping the wider clearance had added [three chr1 gains in screen 12](historical/before_wide.tsv). The comparison stopped at the mismatch.
2. [56sa03](section_56sa03_cycle_bias.R) checks [mate and cycle dependence](tables/cycles.tsv) in the extraction reports. The first eight reported bases of read 1 show higher modification than the interior. The coverage files no longer identify the original mate or cycle, so they cannot directly adjust a CpG for this bias.
3. [56sa04](section_56sa04_weighted_words.R) assigns half weight to a dyad in a gain called by only one P12 screen. Pair 1 uses the second adult batch for selection and pair 2 uses the first. [Window groups and word sums](strand_groups.R) show the modified fractions, their discordant products and both coverage indicators. The [matching weights](tables/decile_weights.tsv) balance stability against gain by chromosome and late screening decile before observing the WGBS outcome.
4. [56sa05](section_56sa05_genotype_slopes.R) follows the first pair through a linear fit with four [sequence predictors](score_designs.R). The [regression code](word_regression.R) distinguishes percentage points from log odds. [56sa06](section_56sa06_paired_intervals.R) pairs the [deletions](tables/delete_chromosome.tsv) before calculating each [contrast](tables/contrasts.tsv). [56sa07](section_56sa07_individual_sites.R) returns to sites to check the two regressions, discordant read probabilities and a known uniform logit shift.

```r
source("56_strand_audit/strand_groups.R")
d <- read_strands("chr1")
weights <- screen_weights(d,1)$weight$gain
eligible <- rep(weights,d$n)>0
n <- d$counts[,1,,"m"]+d$counts[,1,,"u"]
i <- which(eligible & rowSums(n>0)==2)[1]
c(pos=d$pos[i],word=read_preferences()$words[d$code[i]+1])
d$counts[i,1:2,,]
100*d$counts[i,1,,"m"]/n[i,]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/29_56_strand_audit_README.log)

## Interpretation and corrections

- [56sa08](section_56sa08_signs.R) counts agreement and ties in other scores before taking [oriented means](tables/signs.tsv). [56sa09](section_56sa09_coverage_odds.R) separates [recovery](tables/coverage.tsv) from modification odds. The genotype changes in oriented log coverage have opposite signs across pairs, +0.026 and −0.025. These measures cannot be subtracted as a correction.
- [56sa10](section_56sa10_ordinal_maintenance.R) tests [four encodings](tables/ordinal.tsv) of DNMT1. [56sa11](section_56sa11_same_sequence.R) restricts or balances [the precise written 8-mers](tables/matching.tsv). Holding the central six bases fixed reduces the mean two-strand A effect to −0.46 [−3.61, +2.68]. Removing most of the signal also removes much of the variation used to estimate it.
- [56sa12](section_56sa12_context_and_bias.R) separates an additive base contribution from the remaining score. In the [initial calculation](historical/unweighted_context.tsv) the normal equation used the raw A score where it needed the weighted sum. [Using the appropriate weight](strand_bias.R) changes the mean two-strand additive-minus-residual contrast from −6.27 [−14.92, +2.38] to −3.05 [−5.93, −0.16]. [Two secondary signs and two interval decisions change](historical/context_changes.tsv). The joint estimate and coverage controls are unchanged. A later [uniform-word reference](tables/context.tsv) uses the same decomposition in every mouse. It gives −3.15 [−5.97, −0.34]. The original diagnostic labels even and odd *array indices*. [The literal chromosome labels](tables/chromosome_correlations.tsv) make the reversed parity explicit. The held-out assignments do not change.
- [56sa13](section_56sa13_reconcile_units.R) explains why [the original pilot](../56_pilot/README.md) gives a different number. The SD of the strand difference is 1.654925 times the single-orientation SD for A. Then fit separate age screens, include shifted A and TM for percentage points and convert natural log odds to log2. [All 16 comparisons](tables/same_units_full.tsv) recover the original estimands to less than 4 × 10⁻¹⁰.
- [56sa14](section_56sa14_read_the_review.R) draws the [two paired panels](figures/paired_slopes.tsv) as a reading aid. It corrects a separate [historical diagnostic](historical/chromosome_maxima.tsv) that added per-chromosome maxima. For example, the highest retained site depth in 3201 was 16, while the earlier sum of maxima was 94.

Run the plain header commands from the R root. Rebuilding 01–03 and the 6c workbook check in 10 requires the EC2 sources. With the supplied RDS files and packages, 04–09 and 11–14 can run on the Mac. The two computational paths in 13 require [56pi04](../56_pilot/section_56pi04_paired_response.R) and [56pi08](../56_pilot/section_56pi08_which_side_changes.R). See the [numerical evidence and version limits](../verification/external/README.md#independent-pilot-review).
