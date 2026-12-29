# 68nm · Can 5hmCG fall while its share rises?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/68_amount/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Read the figure](figures/composition.pdf) or go to [the 90 underlying estimates](figures/composition_figure.tsv). In normal-loss windows a stronger TET score for 5mC predicts **less 5hmCG per valid DNA call** and **more 5hmCG per modified call**. The difference in denominators matters. These are associations in two normal eight-week whole cerebella. The direction of development comes from separate P12 and adult control pools in the laboratory study.

| Within normal loss | H per valid call | Contribution from total T | Remaining composition term | H share, weighted by modified fraction |
| --- | ---: | ---: | ---: | ---: |
| Different CpGs in one window | −2.69 | −3.21 | +0.52 | +1.37 |
| Opposite sides of one CpG | −1.15 | −2.27 | +1.12 | +2.94 |

Values are percentage points per score SD. The two rows have separate SDs. T is total modification and H is 5hmCG. Within each row the middle two contributions add to H. The final column is a **different fit**. It uses the modified fraction to weight both the response and the predictor covariance. An observation with no modified calls contributes to the first column and carries zero weight in the last.

## Follow one window

[68nm01](section_68nm01_amount_and_share.R) starts with chromosome 14, screen 11, mouse CBM2. [This table](tables/worked_window.tsv) includes the C at 8,039,292. There are no modified calls there in that mouse, so its share is undefined. This site belongs to a seven-site window, where its weight in the H fit is one seventh.

```r
x <- read.delim("68_amount/tables/worked_window.tsv")
one <- subset(x,start==8039000)
one[,c("pos","word","TM","T","H","share","amount","composition","weight")]
sum(one$H)/sum(one$T)
sum(one$composition)
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/44_68_amount_README.log)

The [strand rates](strand_levels.R) add technical counts before dividing. [The component calculation](amount_components.R) centers different dyads in each window. For two sides of one dyad it subtracts the minus strand from the plus strand for both score and outcome. The share weight is twice the product of the two T fractions divided by their sum, in addition to the ordinary window weight. These are marginal strand frequencies. A joint state on a molecule and rates of enzyme action remain unknown.

## From an example to all sites

| Question | Calculation | Inspect |
| --- | --- | --- |
| Does the estimate depend on depth, sequence or choice of weights? | [68nm02](section_68nm02_chromosome_products.R) applies [each definition](analysis_sets.R) to [68ns01](../68_sites/README.md). The two-site minimum is reapplied after filtering. | [Core products on chr14 · EC2 preview](../index.html#file/68_amount/moments/core/chr14.rds) and [support · plain TSV](../reading/tables/68_amount/tables/core_support.tsv) |
| Why compare both preferences together? | [68nm03](section_68nm03_pilot.R) examines chromosomes 1–4 only. The joint-orientation test on 5–19 was specified [after that pilot](../../investigations/nanopore/holdout.md). | [Pilot](tables/pilot_summary.tsv) and [original chronology](../../investigations/nanopore/history.md) |
| Which adjusted slopes are estimable? | [68nm04](section_68nm04_omit_chromosomes.R) fits the [models](estimate_slopes.R) and repeats each after every chromosome deletion. | [Condition numbers](tables/core_conditioning.tsv) and [full screen-specific strand fits · EC2 preview](../index.html#file/68_amount/fits/primary_strand.rds) |
| What pairs can be compared? | [68nm05](section_68nm05_paired_estimates.R) pairs each screen and omission in the [sample and group contrasts](split_contrasts.R). | [Core estimates · EC2 preview](../index.html#file/68_amount/tables/core_slopes.tsv.gz), [paired differences · EC2 preview](../index.html#file/68_amount/tables/core_differences.tsv.gz) and [levels](tables/levels.tsv) |
| What happens on a common score scale? | [68nm06](section_68nm06_same_units.R) uses the two [53d SDs](../53_sequence/section_53d_strand_scores.R) to rescale the dyad model before subtraction. | [Scale factors](tables/scale_factors.tsv) and [paired estimates · EC2 preview](../index.html#file/68_amount/tables/scale_contrasts.tsv.gz) |
| Which sensitivities change the answer? | [68nm07](section_68nm07_preference_sensitivity.R) separates eligibility, technical replicates, other scores, shifts, and restricted sites. | [All 2,814 rows · EC2 preview](../index.html#file/68_amount/tables/sensitivities.tsv.gz), [support](tables/eligibility.tsv), [replicates](tables/replicates.tsv) and [other scores](tables/preference_comparison.tsv) |
| Does averaging rates before fitting alter the lab result? | [68nm08](section_68nm08_unrestricted_laboratory.R) compares the unrestricted lab grid to [53j](../53_sequence/section_53j_local_effects.R). | [7,600 paired estimates · EC2 preview](../index.html#file/68_amount/tables/lab_alignment.tsv.gz) and [other 53j rows · EC2 preview](../index.html#file/68_amount/tables/lab_unpaired.tsv.gz) |
| How were the axes and intervals set? | [68nm09](section_68nm09_composition_figure.R) draws two rows with separate predictor units. | [Rendered plot](figures/composition.png) and [point positions](figures/composition_positions.tsv) |

Each interval omits the same chromosome from both arms and averages the overlapping screens before evaluating genomic variability. It holds the two mice fixed. These intervals do not quantify variation across a population of animals. Continue with [direct comparisons and failure controls](../68_pairs/README.md).

## Two historical cautions

The [early pilot · EC2 preview](../index.html#file/68_amount/historical/pilot_early.tsv.gz) displayed 4,920 lab quality entries and 3,280 nanopore untyped entries as zeros. [The corrected version · EC2 preview](../index.html#file/68_amount/tables/pilot.tsv.gz) records them as unavailable. The pilot informed the later test and is outside its reserved chromosomes.

In the palindromic control for overlapping H3K27ac loss and normal loss, only 24–30 windows survive. The additional-CpG term has [zero variance](tables/palindrome_variance.tsv) after dropping chromosome 3. One complete screen also lacks variation. The original fit stopped. The available [specificity comparisons · EC2 preview](../index.html#file/68_amount/tables/specificity_differences.tsv.gz) retain the original specification for estimable panels and provide `palindrome_reduced` without that term in **both** acetylation-loss arms.

## Rerunning

Use the plain header commands in order from `research/R`. For a full rebuild use EC2 and the [execution notes](../documentation/execution.md). Section 01's random fixtures use the original NumPy generator. Section 02 only needs the linked R counts and [53d · EC2 preview](../index.html#file/53_sequence/tables/profiles.rds). Its optional `BAP1_NANO_STAGES` accepts comma-separated core, laboratory, support and specificity. `BAP1_NANO_CHROMS` selects chromosomes for 02. Rebuild all changed chromosomes before 04 and keep the resulting products together. Sections 04 and 05 accept the same stage subset. Regenerate 06 and 09 for changed core, 07 for any change affecting the sensitivity panels and 08 for changed lab fits. On a Mac use the saved products for 03 onward or redraw 09 from the core TSV alone. [Checks and historical runs](../verification/external/README.md#nanopore-amount-and-share) include all unrounded models.
