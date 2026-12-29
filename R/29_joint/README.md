# 29 · Which active H2AK119ub gains acquire H3K27me3?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_joint/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Open the four-panel result](figures/joint.pdf). The predictor is a large P12 H3K27me3 response combined with a low adult H3K36me2 response. Of 54 sites with a newly detected peak, 41 are in that group. But only 41 of its 694 sites have such a peak. These are different questions about the same denominator table.

| Autosomes | High P12, low K36 | Other active gains | Risk ratio with 95% chromosome limits |
|---|---:|---:|---:|
| 14 training | 35 / 579 | 8 / 3,328 | 25.15 (11.24–72.93) |
| 5 held out | 6 / 115 | 5 / 730 | 7.62 (4.91–21.83) |
| All 19 | 41 / 694 | 13 / 4,058 | 18.44 (9.54–39.82) |

These are [site rates](tables/event_rates.tsv) from one study. The exploratory [selection history](../../investigations/polycomb/questions.md) preceded the held-out chromosome test. The libraries are shared across chromosomes. The five reserved chromosomes test genomic transfer. The results do not establish molecular order or distinguish deposition from retention.

## Trace one site from measurement to decision

1. The [matched panel](../29_polycomb/section_29d1_prediction_cohort.R) starts with H2AK119ub-gain summits inside control H3K27ac and outside control H3K27me3 peaks. [29j01](section_29j01_reference_thresholds.R) divides each individual me3 height by its own median over 11,393 historical reference peaks on the training chromosomes. The thresholds for the early and K36 responses come from the 3,907 matched training sites. The 845 reserved sites inherit these same two pairs of [cutoffs](tables/joint_thresholds.tsv).
2. [29j02](section_29j02_acquisition_frequencies.R) counts a new H3K27me3 peak when the mutant consensus covers the same summit. The comparison with a normal peak's lower tail uses a separate criterion. [All nine groups](tables/joint_groups_all.tsv) and [eight alternative reference thresholds](tables/joint_levels_all.tsv) let you compare the endpoints. The [primary site table · EC2 preview](../index.html#file/29_joint/tables/joint_sites_all.tsv.gz) includes the actual changes, calls and public developmental ranks.
3. [29j03](section_29j03_matched_corners.R) compares [five pairs of groups](tables/corner_definitions.tsv) with four adjustment sets. The location-adjusted change in log2(high P12, low K36 / opposite) is +1.535 in training and +0.904 on the five reserved chromosomes. [The 12 observed pairs](tables/paired_plot.tsv) and [paired intervals](tables/paired_summary.tsv) use library variation. The [separate chromosome comparison · plain TSV](../reading/tables/29_joint/tables/joint_effects_all.tsv) retains fitted weights and resamples genomic units. [Unsupported estimates · plain TSV](../reading/tables/29_joint/tables/joint_support_holdout.tsv) remain absent.
4. [29j04](section_29j04_joint_prediction.R) asks a different question. Could a linear model already using both responses benefit from their product? For the [full held-out model](tables/joint_model_holdout.tsv), Q² rises from 0.667 to 0.670. The [small increment](tables/interaction_changes.tsv) also appears with alternate early H2A.Z antibody assignments. Joint enrichment alone need not imply a strong statistical interaction.
5. [29j05](section_29j05_membership_sensitivity.R) documents [one training-site difference](tables/changed_classification.tsv). The original percentile interface placed `ub_2815` in the upper third for P12. Direct evaluation at probability 2/3 puts it at the upper edge of the middle third. It is in the **highest** K36 third either way. The case group, captured-event counts and held-out estimates are unchanged. Across the other matched comparisons the largest change is 0.00464 log2. [Membership and model verification](../logs/chromatin/check_29j01_04.2.log)

```r
library(data.table)
source("29_joint/relative_acquisition.R")
sites <- joint_sites()
sites[landmark=="ub_0",.(chrom,center,e_me3_d,early,k36me2_d,k36,me3_d,relative_new,cross)]
sites[early==3 & k36==1,.(sites=.N,new=sum(relative_new),crossing=sum(cross)),by=held]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/08_29_joint_README.log)

## Check alternative explanations

[29j06](section_29j06_gain_rates.R) varies the activity definition, measurement width, isolation and K36 score while keeping the original rule visible. Inspect [the 54 acquired sites](tables/acquired_peaks.tsv), [membership · EC2 preview](../index.html#file/29_joint/tables/event_memberships.tsv.gz) and [chromosome totals](tables/event_chromosomes.tsv). The genomic interval calculation enumerates all 3,125 ordered five-chromosome samples. For 14 or 19 chromosomes it draws 10,000 multinomial samples. Ratio limits use inverse empirical-CDF endpoints and can be infinite.

[29j07](section_29j07_assignment_checks.R) permutes genotype labels within collection blocks and also omits libraries. In the combined panel 19 of 9,072 assignments capture at least 41 peaks. This includes the original assignment. The [99 omission combinations](tables/assignment_summary.tsv) capture 37–43. Neither analysis repeats the exploratory search that suggested this predictor. [All assigned and omitted results · EC2 preview](../index.html#file/29_joint/tables/assignment_checks.tsv.gz) and [checks](../logs/chromatin/check_29j05_07.1.log)

[29j08](section_29j08_joint_figure_data.R) restores the original eight-digit handoff for the matrices and curves. [29j09](section_29j09_joint_figure.R) uses only those plotting tables to draw [the figure](figures/joint.png). The [earlier curve](figures/initial_curve.pdf) stopped at the observed range. The revised version includes both axis limits and one point per distinct signal. There were no tied signals here. [The check](../logs/chromatin/check_29j08_09.1.log) verifies all 1,352 reported steps, all group values and all 12 individual paired contrasts.

## Execution

Use the script headers from `research/R` after [29b–e](../29_polycomb/MEASUREMENTS.md), [29f07](../29_reference/README.md) and [29k12](../29_k36/section_29k12_peak_counts.R). Section 29j06 needs the laboratory consensus BED files on EC2. The rest can run from the saved measurements, including the original numerical and text decoders in astra where used. Run 29j01–04 with the default percentage conversion. To reproduce the numerical sensitivity, repeat 29j01–04 with `BAP1_TERTILE_INPUT=direct`. Unset that variable before 29j05–09. The historical precision branch is separate from the subsequent plots.
