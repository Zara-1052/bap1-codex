# 96gd · When does the adult 5mCG excess first appear?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/96_gene_development/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Start with the figure](figures/age_effects.pdf). At high local H3K27ac, P12 mutant and control 5mCG are nearly equal, 53.70% and 53.77%. Both are lower in adults. The mutant value declines less, by 13.56 points compared with 19.03 points in controls. Thus a **5.40-point adult excess** accompanies a developmental fall in both groups. The age-by-genotype estimate is +5.47 points because the P12 difference was −0.07.

These are different cohorts and processing series. Each of the four pools per age and genotype contains tissue from three mice. A cross-sectional difference cannot reveal when a particular cell changed. The high gene group was examined after observing the broader spatial result.

## From a CpG to a plotted point

1. [96gd01](section_96gd01_fixed_fifths.R) starts from [38f1](../38_gene_contacts/section_38f1_scale_population.R). The [full ranking · plain TSV](../reading/tables/96_gene_development/tables/genes.tsv) places Tmeff2 just below Efr3b at the threshold. The 584 genes at the top have 13,409 eligible 5 kb intervals. Within each gene take the highest and lowest fifth by [external normal H3K27ac near P20](../38_gene_contacts/section_38d2_normal_activity.R), rounding the number of intervals down. Both [tails · plain TSV](../reading/tables/96_gene_development/tables/positions.tsv) contain 2,441 positions. Neither boundary has a tie in the selected genes. The 8,527 middle positions remain visible. The [8,633 earlier exclusions · plain TSV](../reading/tables/96_gene_development/tables/excluded_positions.tsv) concern the broader 71,200-position grid.
2. [Open Kirrel3](tables/example.tsv) and sort by `from_top`. Its highest ranked interval has 40 common CpGs. [38g1](../38_gene_contacts/section_38g1_follow_Kirrel3.R) works through the same example from the cytosine records. The [grid](../38_gene_contacts/section_38c_grid.R) includes positions measured across all 16 libraries. [96gd02](section_96gd02_age_changes.R) takes the mean within a gene before averaging genes. Compare [the gene values · plain TSV](../reading/tables/96_gene_development/tables/by_gene.tsv) and [the resulting pool levels](tables/pool_levels.tsv).
3. [96gd03](section_96gd03_age_figure.R) shows [individual pools](figures/individual_pools.tsv), [group means](figures/age_means.tsv) and [nominal 95% intervals](figures/interaction_limits.tsv). The early model adjusts for sex. The adult differences compare pools of the same sex and batch. The two ages contribute separate variances. The intervals describe sampling of pools and do not adjust for trying several outcomes or ways of ranking positions.

| Change in the mutant minus control difference with age, points | Low local H3K27ac | High local H3K27ac |
|---|---:|---:|
| 5mCG | +2.61 [1.97, 3.25] | +5.47 [4.51, 6.43] |
| 5hmCG | −2.72 [−3.34, −2.10] | −0.85 [−1.36, −0.33] |
| Total modified CG | −0.11 [−0.29, 0.08] | +4.64 [4.01, 5.28] |
| 5hmCG share | −3.15 [−3.89, −2.42] | −4.49 [−5.49, −3.48] |

## Amount, share and chemical balance

[96gd04](section_96gd04_amount_balance.R) explains why the two components nearly cancel in the low group. The total includes untyped calls. Look up the [remainder](tables/amount_balance.tsv) before attributing it to a biological route. Share uses 5hmCG divided by 5mCG plus 5hmCG within each interval. The [mean share](tables/ratio_consequences.tsv) for high positions in adult controls is 44.72%. Dividing after averaging gives 43.12%. The difference is material when the denominator varies.

The [adult chromatin contrasts](tables/chromatin.tsv) show a 7.57 percentile-point larger H2AK119ub response at high positions. A larger response does not identify enzyme occupancy. The two measured chemicals give only two independent differences in the three-process balance. See [the discussion](../../discussion/5hmc-k27ac.md), [chromatin matching](../38_gene_contacts/section_38h3_common_support.R) and [the broader age projection](../47_progression/section_47f_disjoint_controls.R). The note proposes a further test relating the share trajectory to the mutant 5mC effect at individual locations. It does not present completed results for that regression.

## Which cutoff would I change?

In [96gd01](section_96gd01_fixed_fifths.R), `gene_parts` sets the upper fraction of eligible genes and `within_parts` sets the fraction of positions in each local tail. Both default to five. The [local edit check](../verification/core/reading/README.md#testing-two-edits) changed only the second number to four and kept the 584 genes fixed. Rerun 02–04 in this chapter after changing either number. The two displayed denominators in 03 follow the newly selected positions. For changes to the input grid, start with [the earlier measurements](../documentation/changes.md#if-the-position-choice-changes).

## Execution

Start in `research/R`. Run 01, 02, then 03 and 04 in either order. The saved [38a gene and sample identities](../38_gene_contacts/section_38a_sites.R), [38c grid · EC2 preview](../index.html#file/38_gene_contacts/tables/grid.rds) and [38f1 population · EC2 preview](../index.html#file/38_gene_contacts/tables/scale_input.rds) support the complete calculation on a laptop. See [agreement at each step](../verification/external/96gd0104.tsv), [all 147 printed values](../verification/external/96gd05.tsv) and [the contextual rounding note](../verification/external/README.md#gene-development).
