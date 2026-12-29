# 68no · Which strand carries more modification in normal gains and losses?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/68_orientation/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Open the figure](figures/orientation.pdf) or its [source rows](figures/orientation_figure.tsv). Where DNMT3A and TET scores favor the same strand, that side has **4.21 points more** total modification in normal gains and **2.94 points less** in normal losses. The paired separation is +7.15 [6.76, 7.54] percentage points. With opposing preferences the gaps are positive in both groups (+9.38 and +2.99). Each gap compares marginal frequencies at the same dyad. The gain and loss groups use different dyads.

Both whole cerebella are controls. This comparison cannot estimate a genotype effect. The joint-score test arose after the [chromosome 1–4 pilot](../68_amount/tables/pilot_summary.tsv). Its [plan](../../investigations/nanopore/holdout.md) set chromosomes 5–19 aside for this particular comparison. Earlier work had used sites across the genome. Omitting one of the 15 chromosomes at a time holds both animals fixed.

## Start with a single mouse

1. [68no01](section_68no01_measured_strands.R) picks a strand with the [53d activity scores](../53_sequence/section_53d_strand_scores.R). Require a gap of at least one reference SD for DNMT3A and half an SD for TET on methylated C. [The 4,096 words](tables/classes.tsv) identify 782 favoring the same side and 366 opposing. Other rules have their own columns.
2. [68no02](section_68no02_trajectory_match.R) and [the weighting calculation](match_words.R) give each group the lesser count within the written 8-mer and the other mouse's ten-point T and H bands. The [first example · EC2 preview](../index.html#file/68_orientation/tables/example_assignment.tsv.gz) includes all eligible sites for one screen and mouse, including zero-weight rows. There are 46,762 matched units per arm across all words. Restricting to the same-preference class leaves a common weight of 8,645.
3. [68no03](section_68no03_unobserved_calls.R) pairs all [omissions · EC2 preview](../index.html#file/68_orientation/tables/balance_omissions.tsv.gz) before calculating the [interval · EC2 preview](../index.html#file/68_orientation/tables/orientation_balance.tsv.gz). Pick `reserved`, `other10`, `mice`, `gain_minus_loss`, `both_T`. The corresponding gaps are +7.151 in CBM2 and +7.154 in CBM3.
4. [68no04](section_68no04_independent_pairs.R) independently [joins the counts](direct_balance.R) before aggregation. Start with the 23,390 of 72,281 gain dyads and 10,241 of 13,836 loss dyads retained in [the example · EC2 preview](../index.html#file/68_orientation/tables/direct_sites.tsv.gz). These are observed sites before weighting. [68no05](section_68no05_matched_rates.R) separates those counts from their weighted effects, reconstructing both sides of the comparison. [68no09](section_68no09_orientation_figure.R) plots [the points and intervals](figures/orientation_positions.tsv).

```r
x <- read.delim(gzfile("68_orientation/tables/direct_sites.tsv.gz"))
table(x$arm,x$weight>0)
tapply(x$weight,x$arm,sum)
z <- subset(x,word==3579 & weight>0)
head(z[,c("site","region","arm","binT","binH","T_hi","T_lo","weight")])
by(x,x$arm,function(a) weighted.mean(a$T_gap,a$weight))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/46_68_orientation_README.log)

## Examine alternatives

- **Residual imbalance.** [The matching diagnostics](tables/matched_diagnostics.tsv) show that other-mouse matching leaves different levels in the measured animal. Conditioning on the measured animal itself can remove biology. The five-point self-match gives a +6.24-point separation.
- **Breadth.** [68no06](section_68no06_word_effects.R) calculates [each word's rates · EC2 preview](../index.html#file/68_orientation/tables/context_matches.tsv.gz). [68no07](section_68no07_context_exclusions.R) repeats the comparison by assay, removes one [4-mer family](tables/context_exclusions.tsv) at a time, and reports [unweighted and weighted breadth](tables/context_summary.tsv). The aligned class shows an actual reversal for 52.0% of matched weight. The gain gap exceeds the loss gap for 90.4%.
- **Shorter contexts.** [68no08](section_68no08_nested_preferences.R) fits [sequence-adjusted models](inner_sequence.R). Holding the inner six bases fixed reduces the adjusted gain-minus-loss DNMT3A slope from +3.44 to +1.54 points per oriented SD. Adding ordered outer bases leaves +0.54 [0.36, 0.72] with 19.6% of the starting conditional information. [All models](tables/nested.tsv). These post-result adjustments limit enzyme-specific interpretation.
- **Unobserved calls.** The [original report · EC2 preview](../index.html#file/68_orientation/historical/orientation_balance.tsv.gz) subtracted like endpoints. In the aligned example it gave a range from +6.60 to +6.97. Minimizing gain minus loss requires the largest possible loss, and conversely for the maximum. [The corrected range](tables/matched_bounds.tsv) spans −8.53 to +22.11 points. Assuming common missing-state rates by strand within the matched cells narrows it to +0.86 to +12.72. Including the other exclusions as well takes the common lower bound to −0.13. All [360 changed endpoints](historical/bound_changes.tsv) are separate from the measured gaps.
- **What was written.** Three entries in the mouse column of [the original strand table](../../investigations/nanopore/strand.md#what-was-compared) differ from the figure data. CBM2 with aligned preferences in loss rounds to −3.04, originally −3.05. Opposing preferences in loss gave +2.96 and +3.02 for CBM2 and CBM3, originally +2.84 and +3.14. See the [reported and corrected entries](historical/strand_report_check.tsv) and [full values](tables/strand_rates.tsv). The pooled estimates, directions, uncertainty and recorded plots are unchanged.

## Rerunning

Use the plain header commands from `research/R`. [68ns02](../68_sites/section_68ns02_common_observations.R), [53c](../53_sequence/section_53c_oxidation.R) and 53d supply all analysis inputs. Run 01–03 together. Section 04 can start independently, 05 needs 03–04, and 09 needs 05. Run 06 before 07, which also uses 04. Section 08 needs 02. Saved RDS and TSV inputs are sufficient on a Mac with the R packages and memory. Use one worker there. EC2 is convenient for rematching and the [historical checks](../verification/external/README.md#nanopore-direction-and-alternatives).

Next read the [fixed odds](../68_odds/README.md) and [word-specific detector](../68_rank/README.md) tests. [Chapter 56](../56_direction/README.md) compares total modification across other assays.
