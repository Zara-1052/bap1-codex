# 68nb · Can a strand difference in normal mice predict a local Bap1 response?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/68_response/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

**The direction was opposite the prediction.** Within normal gain windows with higher H3K4me3 and RING1B, the [regional adult deficit](tables/regional_effects.tsv) in total modified CG is 10.20 percentage points. Within such windows, stronger normal DNMT3A alignment predicts a *smaller* deficit. The adjusted coefficient is +0.496 [0.389, 0.604] points per unit of alignment. In normal loss windows with lower H3K27ac, the regional effect is +17.99 points and the local prediction increment is near zero.

Neither external mouse has a Bap1 perturbation. Only the external assay measures the two strand frequencies. The lab response combines strands. Consequently this analysis cannot identify which strand changed in a mutant. See [direct genotype measurements](../56_pilot/README.md) for the separate pilot comparison.

## Inspect the first site before fitting

[68nb01](section_68nb01_within_loss.R) displays the four nanopore runs and 16 lab pools at one CpG and exports [one chromosome's example · plain TSV](../reading/tables/68_response/tables/response_example.tsv). In [the scoring code](response_data.R), a unit of A alignment means ten percentage points more T on the strand preferred by DNMT3A at one root-mean-square difference of its biochemical scores. The TET score instead increases when **less** T occurs on the TET-favored side. Neither alignment estimates enzyme activity.

```r
x <- read.delim(gzfile("68_response/tables/response_example.tsv.gz"),check.names=FALSE)
one <- subset(x,tile==x$tile[1])
one$adult <- (one$total_adult_F+one$total_adult_M)/2
one$departure <- one$adult-mean(one$adult)
one[,c("pos","word","A_align","TET_align","adult","departure")]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/48_68_response_README.log)

[The pool table](tables/response_pools.tsv) separates the controls used to select the age direction from both members of each sex-matched genotype pair. Mutant minus control is positive for an increase. Subtracting the P12 genotype effect from the adult effect gives the interaction. The [eligibility table](tables/response_eligibility.tsv) counts singletons removed after the stricter depth, motif and failure restrictions.

## What enters the model?

1. [68nb02](section_68nb02_chromosome_designs.R) removes a tile intercept from every variable. Each tile has total weight one across retained sites. The model never uses a held-out laboratory measurement as a predictor. The chromatin labels defining the subsets were selected in the same genotype program, so the subsets are exploratory.
2. [68nb03](section_68nb03_repeated_words.R) tests the [two fixed-effect projections](local_response.R). The first 250 sites and 243 8-mers have no residual degrees of freedom under the full word adjustment. The replacement example has 479 sites and 172 residual degrees of freedom. Inspect [the two validation panels](tables/fixed_design_check.tsv). [68nb04](section_68nb04_exact_word_projection.R) then projects out the complete written 8-mer across all chromosomes together. [Each disconnected component · EC2 preview](../index.html#file/68_response/tables/word_references.tsv.gz) needs a reference level. This full-data comparison supplies split ranges only.
3. [68nb05](section_68nb05_signed_effects.R) follows one coefficient through [the adjustment sets](response_models.R). The [main fits · EC2 preview](../index.html#file/68_response/tables/phenotype_effects.tsv.gz) preserve the unadjusted, sequence, screen, chemistry, quality and separate H covariate comparisons. [Exact sequences · plain TSV](../reading/tables/68_response/tables/exact_words_effects.tsv) give +0.521 in the K4 and RING group. The [individual adult pool estimates](tables/response_adult_pools.tsv) all have the same sign there. [Residual mouse correlations · plain TSV](../reading/tables/68_response/tables/phenotype_reliability.tsv) test how reproducible the exposures are.
4. [68nb06](section_68nb06_chromosome_prediction.R) fits on four [chromosome groups](tables/fold_assignments.tsv), tests on the fifth, and repeats this with each chromosome omitted. [The prediction calculation](held_out_predictions.R) compares total squared error with and without two signed scores. The fraction of variation explained rises from 7.67% to 7.94% for the adult K4 and RING group. The [increment](tables/predictive_value.tsv) is +0.270 [0.141, 0.400] percentage points of variation. No animal was withheld by this chromosome check.
5. [68nb07](section_68nb07_absolute_differences.R) follows [the unexpected sign](../../investigations/nanopore/followup.md). Adding the magnitudes and cross-mouse agreement to the baseline leaves +0.058 [−0.014, 0.129]. Adding other preferences leaves +0.020 [−0.042, 0.081]. [68nb08](section_68nb08_site_prediction_check.R) checks this approach on [direct site residuals](tables/direct_test_errors.tsv) in the two focal groups.
6. [68nb09](section_68nb09_direct_contrasts.R) [pairs sites](response_pairs.R) with opposite alignment in the same window. Matching the same ten-point band of external T leaves a +2.35-point difference in adult genotype effect for the K4 and RING group, but also a +3.07-point difference in control T and an 11.62-point difference in oriented failure rate. [Counts](tables/response_pair_counts.tsv) and [direct results](tables/direct_response.tsv) show why a close match on one measurement does not isolate mechanism.
7. [68nb10](section_68nb10_read_the_models.R) reconstructs [the ordered coefficient panel](tables/response_key.tsv), [alternative samples](tables/inspection_quality.tsv) and [prediction comparisons](tables/inspection_performance.tsv). One of the 139 entries in the [written tables](historical/report_numbers.tsv) differs under direct rounding. The gain-with-Ac-up TET coefficient is +0.064544, giving +0.065 versus the written +0.064. The genomic interval still spans zero.

## Execution and evidence

Start with [the common sites](../68_sites/README.md), [53d preferences](../53_sequence/section_53d_strand_scores.R) and [68nm07 levels](../68_amount/section_68nm07_preference_sensitivity.R). The [original predictions](../../investigations/nanopore/phenotype_plan.md) came after the chromosome pilot. The [full scientific record](../../investigations/nanopore/bap1.md) distinguishes this study from the [normal strand test](../68_orientation/README.md).

Run the header commands in order from the R project root. The exact projection in 04 is the memory-intensive step. Use EC2, Matrix and igraph. Section 03 requires the pinned NumPy sort order at a tied word cutoff. On a Mac the saved 02 and 04 moments are sufficient to run 05–07 with one worker. Section 08 also reads the site measurements for its independent QR check, and 09 uses the site data directly. Section 10 reads just the saved tables. [Verification](../verification/external/README.md#predicting-the-local-bap1-response) includes a row-level comparison of predictor and outcome assignments.
