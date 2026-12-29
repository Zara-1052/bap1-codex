# 83 · Can a loss at the center coexist with an increase nearby?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/83_local_chemistry/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Yes, especially for the KR windows that also have a measured H2AK119ub increase. This is a selected population. Start with [the unweighted counts](tables/counts.tsv) and [the position-by-position calculation](section_83f_before_calibration.R). KR means both H3K4me3 and RING1B increased without the specified acetylation loss. Ac means H3K27ac fell without both other increases. The groups use a common 500 bp grid and a control gain of at least 20 points. The [raw-count filter](../59_masking/section_59i_raw_exposure.R) additionally requires an H2AK119ub rise of more than 0.5 log₂ units and at least 18 pooled fragments. All genotype effects here are adult mutant minus control.

## How frequent is the pattern?

The **first** normal-gain screen compares the opposite adult batch, once in each sex. Average those two changes and count the signs in the same window and its own 3–12.5 kb flanks. These are individual point estimates. Many sites show neither sign combination. The four screens reuse observations.

| Before fitting weights, first screen | KR | Ac |
| --- | ---: | ---: |
| Eligible windows | 673 | 2,641 |
| Lower core and higher outer band | 353 | 242 |
| Higher core and lower outer band | 32 | 164 |
| Lower core and higher outer band separately in both sexes | 253 | 119 |
| Opposite signs separately in both sexes | 9 | 92 |
| Lower core and higher outer band, plus lower central CAC and higher CAC 1–2 kb away | 203 | 85 |
| Both profiles reversed | 5 | 28 |

[83e](section_83e_both_sexes.R) gives the earlier [selected count](tables/first_screen_counts.tsv) of 275 versus 26 among 513 KR windows with positive weights for both sexes. One sex's controls can help calibrate the other. The [review](../../reviews/synthesis_recount/design.md) therefore prompted [83f](section_83f_before_calibration.R), which obtains the larger set above before calibration. A further pass retains the first center and then requires at least 25 kb separation from the previously retained center, applying the rule to both arms together. This gives 227 versus 27 among 463 KR windows. [Every window in each screen · EC2 preview](../index.html#file/83_local_chemistry/tables/all_screen_loci.tsv.gz) · [Retained disjoint centers · plain TSV](../reading/tables/83_local_chemistry/tables/disjoint.tsv)

```r
d <- read.delim("83_local_chemistry/tables/all_screen_loci.tsv.gz")
kr <- subset(d,screen=="w11" & group=="KR")
core <- (kr$core_0+kr$core_1)/2
outer <- (kr$outer_0+kr$outer_1)/2
with(kr,table(paired=passed_f & passed_m,cross=core<0 & outer>0))
head(kr[core<0 & outer>0,c("chrom","start","core_0","core_1","outer_0","outer_1")])
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/65_83_local_chemistry_README.log)

## Does a lower starting value explain the result?

[83a](section_83a_pair_inside_loci.R) expands the [two arms of each band](paired_bands.R) into individual, commonly measured CpGs. To avoid using the outcome to match, one control batch supplies bins and the other supplies the estimated change. In `both` it matches the adult control total in five-point bins and the P12 total in ten-point bins. It uses the P12 half with the same number as the adult calibration half, independent of the older window screen. The `typed` rule adds adult control 5hmCG instead of P12 total. A 100% value enters the last bin. Within an anchor and bin, the smaller count gives the total mass on each side. [An individual locus](pairs/example.tsv) shows the two site sets and their weights.

[83b](section_83b_reexpress_change.R) compares [percentage-point changes and log₂ odds changes](tables/odds.tsv). [83c](section_83c_equal_starting_levels.R) evaluates the same retained regions before and after [within-window matching](local_effects.R). Matching both ages retains 84.6% of KR weight and 89.7% of Ac weight. Core minus outer changes are −6.62 points at KR and +1.40 at Ac. KR minus Ac is −8.02 [−9.16, −6.88] after matching, compared with −12.23 using all participating CpGs at those retained regions. The [table](tables/dynamic_range.tsv) uses this sign. The [original text](../../investigations/discordance/cores.md) expresses the difference as Ac minus KR.

[83d](section_83d_prevalence.R) contrasts [observed counts with weighted percentages · EC2 preview](../index.html#file/83_local_chemistry/tables/window_occurrence.tsv.gz). Compare [average profiles](tables/window_averages.tsv) with the visible-only, higher-depth, read-pooled, distal, limited peak density, chromosome exclusion and historical RING1B selections. Without the positive H2AK119ub condition, the KR center still loses modification but the outer gain disappears. That sensitivity limits generalization to all normally gaining KR sites.

## Execution

From `research/R` run 83a on EC2 after [01](../01_measurements/README.md) and [81d](../81_joint_sites/section_81d_panel_eligibility.R). Run b and c with [82d–g](../82_spatial_matches/README.md) and the common panel. Only c also needs the 83a results. Independently run d after 81d, e after d, and f after e with 45l, 59h, 80b and the full 81c zones. With these saved inputs the summaries can be run on a Mac. [Verification](../verification/external/README.md#within-locus-matching) includes the exact prior failed table check and its correction.

Next, [the spatial recount](../84_spatial_recount/README.md) revisits both the sites and the matched control model, then compares the remaining activity differences.
