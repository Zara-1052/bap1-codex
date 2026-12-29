# 97. How can 5hmCG differences narrow between genes and widen within them?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/97_gene_discussion/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Project contents](../README.md) · [Released slides](../../discussion/astra-lab-meeting/BAP1.pdf) · [Earlier HTML](../../discussion/BAP1-lab-meeting.html) · [Numerical checks](../verification/contacts/97g.md)

Start with [the opening figure](../38_gene_contacts/figures/scale_contrast.pdf). In the top 584 genes, averaging over each gene gives an adult mutant deficit of 2.28 percentage points. Restricting to each gene's most acetylated positions gives a smaller deficit, 0.87. At its least acetylated positions the deficit is 2.66. These last two changes **widen the gap by 1.79 points** even though both are losses. Compare [the actual levels](tables/fifth_levels.tsv), [gaps](tables/slopes.tsv) and [four adult contrasts](tables/adult_pool_gaps.tsv).

| Release | Earlier discussion | Follow the calculation |
|---|---|---|
| 1, 4 | [15](../../discussion/BAP1-lab-meeting.html#s15), [16](../../discussion/BAP1-lab-meeting.html#s16) | [97g01 positions](section_97g01_ranked_positions.R) → [97g02 two slopes](section_97g02_two_slopes.R) |
| 5 | [16](../../discussion/BAP1-lab-meeting.html#s16) | [97g03 chemical amounts and shares](section_97g03_local_amounts.R) |
| 6 | [17](../../discussion/BAP1-lab-meeting.html#s17) | [97g04 overlap and reweighting](section_97g04_overlapping_activity.R) |
| 7, 28 | [13](../../discussion/BAP1-lab-meeting.html#s13), [14](../../discussion/BAP1-lab-meeting.html#s14) | [97g05 full H2AK119ub gains](section_97g05_gain_peaks.R) → [97g06 accessible sites](section_97g06_accessible_positions.R) |
| 27 | [17](../../discussion/BAP1-lab-meeting.html#s17) | [97g07 shared CpGs](section_97g07_matched_chemistries.R) |

## Two rankings answer different questions

The grid comes from [38c](../38_gene_contacts/section_38c_grid.R), where occupied 5 kb positions belong to an eligible focal or partner interval. [38f1](../38_gene_contacts/section_38f1_scale_population.R) restricts to 62,567 bins across 2,922 genes with at least six positions and an external RNA reference. [96gd01](../96_gene_development/section_96gd01_fixed_fifths.R) introduces the high gene group and [Kirrel3](../38_gene_contacts/section_38g1_follow_Kirrel3.R) follows a single gene from CpGs to the local result.

1. **Between genes.** Rank whole genes by their average normal H3K27ac near P20, then compare the highest and lowest fifths. Include all measured positions in each gene. The gap in the percentage of CpGs carrying 5hmC falls from 17.15 in adult controls to 14.47 in mutants. [Ranks · plain TSV](../reading/tables/97_gene_discussion/tables/gene_ranks.tsv) · [every gene and pool · EC2 preview](../index.html#file/97_gene_discussion/tables/gene_pools.tsv.gz).
2. **Within genes.** Rank positions independently within each gene. Keep the highest and lowest fifths, rounding the count down. Ties use the original bin order. Across the top 584 genes, 2,441 intervals enter each tail. Between the two local tails, the adult high-minus-low gap grows from 6.25 to 8.04 points. [Interval assignments · EC2 preview](../index.html#file/97_gene_discussion/tables/positions.tsv.gz) · [group sizes](tables/ranking_support.tsv) · [individual pool gaps](tables/gaps.tsv).
3. **Across age groups.** [97g02](section_97g02_two_slopes.R) calculates the local high-minus-low change per gene and averages genes equally. Use a sex-adjusted P12 contrast and four matched adult sex and batch contrasts. The top fifth changes by −0.080 at P12 and +1.792 in adults, a difference of +1.872 [1.633, 2.111] points. The other 2,338 genes average −0.007 point in adults. [All effects and pool intervals](tables/changes.tsv). The highest fifth was explored after seeing the broader pattern. These intervals condition on that choice.

## Why can the share fall more where 5hmCG falls less?

[97g03](section_97g03_local_amounts.R) calculates the share H/(M+H) and the amount M+H in each position and pool. Multiply the change in amount by the average share, then add the change in share times the average amount. This equals the 5hmCG change at that position. The change in total modification includes unresolved calls too. Applying the identity separately before averaging gives **+2.115 points from amount** and **−0.323 from composition** toward the 1.792-point widening. [Position-level terms · EC2 preview](../index.html#file/97_gene_discussion/tables/local_pairs.tsv.gz) · [each pool comparison](tables/local_pools.tsv) · [averages](tables/local_amounts.tsv) · [alternative denominators and age effects](../96_gene_development/README.md).

## Does the highest fifth define a separate response class?

[97g04](section_97g04_overlapping_activity.R) groups genes by both high and low local levels in 0.1 log₂ strata. Count top and remaining genes in every cell. Retain a cell only if both groups occur. To balance the composition, assign the smaller of the two counts as each group's total weight within that cell.

| Local and gene ranking by P20 acetylation | Top genes | Others | Extra widening in the top genes, points |
|---|---:|---:|---:|
| All eligible | 584 | 2,338 | +1.800 |
| Overlapping levels only | 134 | 219 | +0.189 |
| Same genes, balanced levels | 134 | 219 | −0.056 [−0.562, +0.450] |

The overlap requirement accounts for most of the attenuation. After weighting the effective counts are 88.6 and 101.4. This comparison cannot establish whether unmatched genes would respond similarly. [Each gene and weight · EC2 preview](../index.html#file/97_gene_discussion/tables/matching_cells.tsv.gz) · [pool contributions](tables/matching_pools.tsv) · [all matched changes](tables/matched_changes.tsv).

[38f2](../38_gene_contacts/section_38f2_other_ranking.R) supplies the P21 IP and input tracks. The note about the second ranking deserves a precise distinction. Changing both gene and local order to P21 gives +1.061 points of adult within-top widening. Using P21 only for gene order and retaining P20 locally gives +1.002 points of **extra** widening before matching, −0.142 after. Using P20 for gene order and P21 locally leaves +0.857 after matching. [38h3](../38_gene_contacts/section_38h3_common_support.R) also varies the stratum width.

## A second definition based on full peaks

[The gain-peak figure](../38_gene_contacts/figures/gene_chemistry.pdf) starts with [38l1's direct CpG measurements](../38_gene_contacts/section_38l1_integer_review.R). Its 2,351 genes have at least ten common CpGs inside H2AK119ub gains and ten elsewhere in the same gene. They need no high acetylation rank. The adult 5hmCG response is +0.357 points inside and −1.361 elsewhere. Control total modification already differs, 37.07% inside and 81.61% elsewhere. Only 2,237 genes have a positive typed sum on both sides in all adult pools. In that set share falls by 2.39 points inside and 1.89 outside. [Membership · plain TSV](../reading/tables/97_gene_discussion/tables/peak_genes.tsv) · [levels and genomic intervals](tables/peak_effects.tsv) · [typed components](tables/peak_components.tsv).

The [historical slide interval](tables/peak_age.tsv) used P12 pools paired by suffix within sex. The shift from P12 to adult is +1.713 [1.482, 1.944]. A sex-adjusted fit leaves the estimate unchanged and gives [1.481, 1.945]. The main contribution is the −1.524-point shift in the response elsewhere in the gene. [All early pairing choices](../38_gene_contacts/tables/synthesis/arm_age_intervals.tsv).

In the [same 645 eligible genes · plain TSV](../reading/tables/97_gene_discussion/tables/accessible_genes.tsv), restricting both regions to called ATAC peaks moves the response inside by +0.006 point and outside by +1.974. The gap falls from +2.090 to +0.121 [−0.099, +0.341] in chromosome omissions. Mutant measurements helped define the ATAC peaks. This sensitivity changes the CpG population and cannot establish an accessibility mechanism. [Both estimates](tables/accessible_effects.tsv) · [changes](tables/accessible_changes.tsv).

## Which chemistry did the independent assay test?

[97g07](section_97g07_matched_chemistries.R) uses [01f donor links](../01_measurements/section_01f_donors.R) and the [38j3 strand table](../38_gene_contacts/section_38j3_shared_sites.R). Restrict the earlier random EM-seq panel to sites covered on both strands in all eight deep pools. Keep genes with a CpG on both sides. This leaves 317 high and 304 low CpGs across 147 of the 584 genes. EM-seq gives +5.63 [3.81, 7.46] points for high minus low in total modification. evoC gives +6.65 [4.80, 8.50] on those positions. The chromosome intervals summarize genomic sensitivity. All four EM pool contrasts are positive. The [24 donors](tables/shared_mice.tsv) are shared, so the measurement comparison adds no new animals. EM-seq cannot test the 5hmCG share. [Selection · EC2 preview](../index.html#file/97_gene_discussion/tables/EM_selection.tsv.gz) · [paired positions · plain TSV](../reading/tables/97_gene_discussion/tables/EM_positions.tsv) · [each gene · plain TSV](../reading/tables/97_gene_discussion/tables/EM_genes.tsv) · [all estimates](tables/matched_chemistries.tsv).

## Execution

From `research/R`, run the plain commands at the top of each R file. These sections can use saved inputs on a Mac with R and data.table. Rebuilding the underlying DNA grid and strand tables requires the [EC2 inputs](../38_gene_contacts/execution.md). Changes to 97g01 affect 02–04 and 07. The peak and accessibility comparisons 05 and 06 both start at 38l1. Run [97g08](section_97g08_meeting_values.R) last to refresh [the numerical reading key](tables/meeting_values.tsv). [Verification record](../verification/contacts/97g.md) · [Partner choice and contact slides](../97_contact_discussion/README.md).
