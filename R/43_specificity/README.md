# 43 · Does the spatial DNA pattern follow accessibility in both collections?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/43_specificity/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[The figure](figures/specificity.pdf) starts with two collections, each containing three control and three mutant ATAC libraries. Rank the sites by genotype change in March. In July, the same ranking predicts a similar gradient. Swapping March and July gives the second curve. The two rankings reuse the same DNA pools.

## Start from an externally chosen site

Open [43c](section_43c_collection_split.R) through the object `ranked`. The first eligible atlas site in the March ranking is chr1 at 3,361,059. Its ATAC log₂ change is +1.009 in March and +0.813 in July. Follow it into decile 10, then compare that group with decile 1. The ranking adds one to each genotype mean. Aggregate ratios across deciles use no offset.

The contrast is mutant minus control in **center minus flank 5hmCG**, comparing the lowest with the highest decile. It is +9.41 points using March for ranking and +9.45 using July. Read [the two thresholds and both widths](tables/split_support.tsv), [decile estimates](tables/split_effects.tsv), [ATAC library values](tables/split_libraries.tsv), [extreme comparisons](tables/split_contrasts.tsv) and [other chromatin marks](tables/split_marks.tsv). The [normalization code](atac_collections.R) uses [20d's fragments](../20_fragments/section_20d_sites.R) divided by unique autosomal depth per ten million. Positions and matched pools come from [41l](../41_development/section_41l_rounding.R) and [42f](../42_lineage/section_42f_dna.R).

## A separate comparison on the lab's ATAC peaks

[43a](section_43a_sequence.R) counts reference and shared CpGs, GC bases and the two neighboring bases of each observed CpG. [43b](section_43b_starting_context.R) adds log-transformed control signal, concurrent changes and primary DNA fractions to the [67,412 eligible peaks · EC2 preview](../index.html#file/43_specificity/tables/features.rds). [43d](section_43d_balance.R) estimates each site's probability of belonging to the group of interest. An observed case receives weight 1 − p and a reference receives p. Inspect the [design and solver](matching.R), [term balance · EC2 preview](../index.html#file/43_specificity/tables/overlap_balance.tsv.gz) and [effective sizes](tables/overlap_support.tsv).

[43e](section_43e_matched_dna.R) compares 3,782 ATAC loss sites with 24,194 nonsignificant sites with absolute fold estimate ≤0.1. Adjusting for sequence, ATAC and starting chromatin yields a +4.47 point excess spatial difference. Also matching the change in H2AK119ub gives +4.47. Also matching the change in H3K27ac gives +1.91. Each fit changes the weights and the effective population. This cannot establish how much of an effect H3K27ac mediates.

Use [the short comparison](tables/match_summary.tsv), [all models](tables/overlap_effects.tsv) or [individual pool pairs · plain TSV](../reading/tables/43_specificity/tables/overlap_libraries.tsv). The t interval uses four adult pairs. When one batch supplies matching covariates, the remaining two pairs supply a range only. The separate chromosome interval varies the genomic contribution at fixed weights and pools. The [4,000 draws · plain TSV](../reading/tables/43_specificity/tables/chromosome_draws.tsv) use the source random generator.

## Running it

The two paths meet at [43f](section_43f_specificity_figure.R). Use the saved data to run c directly or follow a → b → d → e. Rebuilding a needs 01b, [40a](../40_spatial/section_40a_nested_windows.R) and the same mm10 BSgenome. Sections b, c and e use the original NumPy arithmetic or random number generator through the [EC2 settings](../documentation/execution.md). The figure can be drawn from the tables on a Mac. See the [original study](../../investigations/specificity/README.md), [hypothesis chronology](../../memory/hypotheses.md) and [verification index](../verification/external/README.md).
