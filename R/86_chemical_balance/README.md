# 86 · What does a rise in 5mCG mean?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/86_chemical_balance/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

A larger amount of typed modification and a redistribution between 5mCG and 5hmCG can both change 5mCG. [86a](section_86a_individual_amounts.R) starts with [one gene and all eight measured pools](tables/example_pools.tsv). [The group table](tables/composition.tsv) uses **one vote per interval**, after combining the classified counts inside each interval. This differs from the equal-position regional estimates in [85r](../85_region_review/README.md).

| Population after masking and requiring S > 0 in every pool | Intervals | Δ5mCG | Amount | Composition | Δ5hmCG | Δtotal |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gene bodies | 18,306 | +0.90 | −0.17 | +1.06 | −1.01 | −0.11 |
| Nonoverlapping coding genes ≥50 kb | 3,171 | +1.16 | −0.05 | +1.21 | −1.15 | +0.01 |
| Genes under 10 kb | 6,275 | +0.43 | −0.31 | +0.74 | −0.71 | −0.27 |
| Full H2AK119ub gain peaks | 16,127 | +2.52 | +1.82 | +0.70 | +0.60 | +3.13 |
| Peaks below the H2AK119ub cutoff | 18,717 | −0.15 | −0.22 | +0.07 | +0.08 | −0.08 |
| H2AK119ub loss peaks | 4,893 | −1.17 | −1.00 | −0.17 | −0.13 | −1.30 |

All changes are adult mutant minus control in percentage points. Round each column separately. Let M and H be the measured fractions as percentages of classified CG calls. Let S = M + H and f = H/S. For a pair of pools, **ΔM = (1 − mean f) × ΔS − mean S × Δf**. The first term measures changing amount. The second measures changing composition. Total T includes untyped modified calls, so ΔT can differ from ΔS. The identity holds for a mixture of cells as well as for a single cell type. It cannot reveal which enzyme acted. See [the original question](../../investigations/discordance/chemistry_plan.md) and [the calculation](pool_changes.R).

```r
source("86_chemical_balance/pool_changes.R")
x <- read_chemistry("genes")
i <- which(x$name=="Lypla1")[1]
x[i,c("gene_id","start","end","corrected_sites","defined","M0","amount0","composition0")]
pool_mean(x[i, ],"amount") + pool_mean(x[i, ],"composition")
pool_mean(x[i, ],"M")
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/69_86_chemical_balance_README.log)

## What changes the answer?

- [86b](section_86b_who_contributes.R) locates the [undefined shares · plain TSV](../reading/tables/86_chemical_balance/tables/undefined.tsv). At least one pool has zero typed modified calls. The original `all_clean` denominator already excluded these rows. [The revised count](tables/denominators.tsv) restores 59 genes and 253 peaks to the **before** column alone. [First summary](tables/initial_composition.tsv) · [Corrected summary](tables/composition.tsv) · [Historical check](../../investigations/discordance/logs/denominator_verify.log). The estimated effects, membership and intervals remain unchanged.
- [86c](section_86c_component_means.R) multiplies the effect in one batch by the independently measured effect in the other. Keeping the [mixed product](tables/cross_products_example.tsv) is essential. The two terms can covary. [Chromosome deletions · EC2 preview](../index.html#file/86_chemical_balance/tables/omissions.rds) hold groups and centering fixed. [86d](section_86d_select_then_test.R) instead selects intervals with M increasing and H decreasing in one batch or sex, then measures the effects in the other. The [64 selections · EC2 preview](../index.html#file/86_chemical_balance/tables/split_members.rds) use the strict 0 and 1-point rules. [Results](tables/composition_splits.tsv) · [Cutoff ties](tables/split_thresholds.tsv).
- The [within-gene study](../38_gene_contacts/README.md) has different eligibility. It asks what happens inside a gain peak versus elsewhere in the **same** gene. [86e](section_86e_same_gene_bodies.R) instead aligns full gene bodies by versioned gene ID and both coordinates. Among clean genes with defined shares, 574 lack an eligible CA match. The CAC lookup then uses the full interval. Of 17,732 genes with CA and CG observations, 8,927 have an adjusted RNA estimate. [All join exclusions · EC2 preview](../index.html#file/86_chemical_balance/tables/link_losses.tsv.gz) · [Measurements · EC2 preview](../index.html#file/86_chemical_balance/tables/chemistry_link.rds).
- [86f](section_86f_different_pools.R) re-ranks the genes after every chromosome omission. In 3,171 nonoverlapping long genes, female CA and male CG give Spearman ρ 0.596 for total and −0.002 for H share. The reverse gives 0.471 and 0.027. [All comparisons](tables/gene_associations.tsv) · [Donor map](tables/linked_pools.tsv). The two directions reuse pools. Combining individuals into one track also changes which cytosines and weights enter the comparison.

## Check the figures and text

[86g](section_86g_all_gain_peaks.R) returns to **all** full tested peaks for [the lab brief](../../Synthesis.pdf). A supported total increase occurs in 5,466/16,471 gains and 2,219/19,085 peaks below the cutoff. The [odds ratio](tables/peak_odds.tsv) is 3.78 [3.38, 4.22 over chromosome omissions]. No share is required. The [separate count of positive point estimates](tables/peak_counts.tsv) uses a 10⁻⁷ point tie margin. Of 5,559 genes called for higher M and lower H, only 179 satisfy the [±1 point total equivalence test](../09_endpoint_effects/tables/equivalence.tsv).

[86h](section_86h_reading_checks.R) checks two conventions raised in the [reading review](../../reviews/synthesis_reading/checks.md). [Reversing the contrast](tables/core_reversal.tsv) from KR minus Ac to Ac minus KR reverses the order of the limits too. In the [five-per-group RNA comparison](tables/RNA_thresholds.tsv), adding the estimated 1.5-fold criterion to adjusted significance changes the early count from 1,099 to 567. The adult median changes from 984 to 614. Twenty of 21 overlapping adult subsets now exceed the early count. A formal test against a minimum effect size is separate.

## Execution

From `research/R` run 86a with [07c](../07_regional_counts/section_07c_recount.R), [09a](../09_endpoint_effects/section_09a_retest.R), 03 annotations, 45a offsets and the [80b mask](../80_discordance/section_80b_interval_centers.R), then b before c and d. Run e and f after a with [66](../66_noncg/README.md) and [10d](../10_rna/section_10d_genotype.R). Section g needs a and [09c](../09_endpoint_effects/section_09c_equivalence.R). Section h uses only [84b](../84_spatial_recount/section_84b_two_sources_of_variation.R) and [10f](../10_rna/section_10f_equal_samples.R). Use the saved tables on a Mac. Only e requires the [decimal reader](../shared/decimal_input.R) for the text link to prior assays. [Verification](../verification/external/README.md#chemical-balance).
