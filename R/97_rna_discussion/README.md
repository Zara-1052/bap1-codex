# 97 · Which comparisons support the RNA and GST slides?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/97_rna_discussion/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Use this guide beside the [30-slide release](../../discussion/astra-lab-meeting/BAP1.pdf) or the [earlier HTML deck](../../discussion/BAP1-lab-meeting.html). For the displayed numbers start with [97r12](section_97r12_meeting_tables.R) and [the supporting counts](tables/meeting_notes.tsv). For the observation that determines a result, start in the row below.

| Release | Earlier HTML | Question | Display table |
| --- | --- | --- | --- |
| 15 | [21](../../discussion/BAP1-lab-meeting.html#s21) | Which long genes lose more RNA? | [Six adult contrasts](tables/meeting_long.tsv) |
| 17 | [23](../../discussion/BAP1-lab-meeting.html#s23) | Does measured CAC track recombinant GST binding? | [Observed directions](tables/meeting_cac.tsv) |
| 18 | [31](../../discussion/BAP1-lab-meeting.html#s31) | Why did the fivefold gene enrichment shrink? | [Three denominators](tables/meeting_gst.tsv) |
| 19 | [34](../../discussion/BAP1-lab-meeting.html#s34) | Does adult Tet RNA fall? | [Gene estimates and intervals](tables/meeting_tet.tsv) |
| 30 | [35](../../discussion/BAP1-lab-meeting.html#s35) | How do the cutoff and sample size change RNA discoveries? | [Counts and ranges](tables/meeting_rna.tsv) |

## Long genes and the broader perturbation lists

[97r01](section_97r01_long_gene_contrast.R) uses the [19e biological library profiles](../19_long_genes/section_19e_common_genes.R) and [19f external weights](../19_long_genes/section_19f_matched_responses.R). Read [the full gene list](tables/long_genes.tsv), including excluded cases. The two exclusive RNA-loss sets have 65 Brd4-sensitive and 33 Etv1-sensitive genes at least 100 kb long. Balancing the means of [14 independent features](tables/long_balance.tsv) reduces effective counts to 47.7 and 26.1.

Each [library](tables/long_libraries.tsv) supplies a weighted Brd4-minus-Etv1 contrast. Compare these scores between Bap1 mutants and controls. In [the resulting estimates](tables/long_contrasts.tsv), nuclear RNA differs by −0.264 log₂, H3K27ac by −0.238 and H2AK119ub by +0.002. The corresponding per-genotype sample counts are seven animals, five libraries and six libraries. The H2AK119ub interval of −0.034 to +0.037 does not establish equivalence. For four DNA pools per genotype, the +1.69-point 5mCG and −1.60-point 5hmCG estimates give +0.09 points when summed in each pool before fitting. Here the sum includes classified M and H only.

[97r02](section_97r02_granule_state.R) checks the earlier slide's normal-state explanation using the broader [14d signatures](../14_perturbations/section_14d_library_scores.R) and [14h state matching](../14_perturbations/section_14h_specificity.R). On adult genomic RNA counts, the Etv1 gain-minus-loss estimate moves from +0.143 after background matching to +0.0003 on common maturation and specificity support. Brd4 gives +0.278 and +0.282. Compare [the contributing libraries](tables/signature_scores.tsv) and [support in each fit](tables/signature_models.tsv). Membership also changes. The external assays measured ribosome-associated RNA for Brd4 and sorted nuclear RNA for Etv1. These observations cannot identify the cause of the Bap1 response.

## Three GST questions

1. **Direction in a measured interval.** [97r03](section_97r03_cac_directions.R) reads [66l4](../66_noncg/section_66l4_GST_prevalence.R) and [96mc02](../96_matched_centers/section_96mc02_cac_and_width.R). Of 7,518 GST gains, 7,395 show higher protected CAC. Among 1,194 losses, 1,099 show lower CAC. Among 190,046 intervals below the GST threshold, 60 have no paired CAC estimate. Of the remaining 189,986, 82,599 increase and 30 tie. Compare [the complete cumulative distribution · EC2 preview](../index.html#file/97_rna_discussion/tables/cac_observations.tsv.gz) with [the exceptions · plain TSV](../reading/tables/97_rna_discussion/tables/cac_exceptions.tsv) and [the figure](../66_noncg/figures/readout.pdf). The [CAC discussion](../../discussion/cac.md) describes 401 bp windows. Three gains and two losses are wider. At exactly 401 bp the counts are 7,392/7,515 and 1,097/1,192. The percentages remain 98.4% and 92.0%. The separate 623/634 no-reference-CG result already used fixed widths.
2. **Prediction of GST.** [97r04](section_97r04_cac_prediction.R) refits the four [66l6 models](../66_noncg/section_66l6_low_GST_changes.R) displayed in the figure on [common eligible intervals · EC2 preview](../index.html#file/97_rna_discussion/tables/gst_eligibility.tsv.gz). In 196,641 regions, adding CAC to the updated model increases held-out R² from 0.281 to 0.521, a ratio of 1.855 and a 33.4% reduction in squared error. Refitting on 187,997 below threshold gives 0.098 and 0.196. [Model estimates](tables/gst_model_scores.tsv) · [Error by chromosome](tables/gst_chromosome_errors.tsv) · [Predictions and every training fit · EC2 preview](../index.html#file/97_rna_discussion/tables/gst_predictions.rds).
3. **Sequence preference within a neighborhood.** [97r05](section_97r05_neighbor_preference.R) reuses [66k1](../66_noncg/section_66k1_extreme_tiles.R) and [66k4](../66_noncg/section_66k4_match_sequence.R). The high and low deciles use change at CAA, CAG and CAT. Each [200 bp pair · EC2 preview](../index.html#file/97_rna_discussion/tables/neighbor_segments.tsv.gz) has equal CpG and combined CAC-plus-CTC counts. In each [adult library](tables/neighbor_libraries.tsv), sum the signal before dividing CAC-rich by CTC-rich. The [high-minus-low difference](tables/neighbor_shifts.tsv) in the mutant effect is +0.13835 log₂. Back-transforming gives **+10.06% [7.86, 12.31]** relative enrichment. The change is in a GST signal ratio. It does not establish endogenous MeCP2 occupancy or a direct molecular interaction.

## Assignment changes the odds

[97r06](section_97r06_gst_denominator.R) separates the [earlier gate](../65_gst_genes/section_65gg04_gene_profiles.R), [symbol eligibility](../65_gst_exposure/section_65ge03_nearest_ties.R) and [local overlap](../65_gst_exposure/section_65ge09_restore_gene_end.R). A joint call requires higher 5mCG and lower 5hmCG. Of 23,150 original master rows, 13,328 lacked a measured entry in the preselected export. They entered the comparison group. This produced the unusable odds ratio of 5.16. Restricting solely to export members gives 1.13, still conditional on that selection. Four gene labels change when the closest peak supplies both the direction and FDR.

Requiring joint measurements and one symbol gives 48/96 versus 6,014/16,790, conditional OR 1.79. A positional tie-break removes six gains with joint DNA calls. The local definition requires physical overlap and a different pool-level DNA analysis. It gives 298/574 versus 4,397/13,989, OR 2.36 [1.93, 2.88] with chromosome omissions. Inspect [membership · EC2 preview](../index.html#file/97_rna_discussion/tables/gst_assignment.tsv.gz), [the alternate definitions](tables/gst_odds.tsv), [the two Fisher solvers](tables/gst_fisher_solvers.tsv) and [the local deletions](tables/gst_local_omissions.tsv).

[97r07](section_97r07_local_dna_effects.R) connects [the denominator transition](tables/gst_selection.tsv) and the [Slx1b and Jpt1 changes](tables/gst_restored_changes.tsv) to the [65ge11 pool estimates](../65_gst_exposure/section_65ge11_restored_pools.R). The continuous 5mCG change is 1.89 points greater at local-gain genes. The 5hmCG difference is −0.09 with both [genomic and pool intervals](tables/gst_local_magnitudes.tsv) spanning zero.

## Tet and Dnmt1

[97r08](section_97r08_tet_estimates.R) matches the [11a adult workbook](../11_workbooks/section_11a_releases.R) and [10d adjusted refit](../10_rna/section_10d_genotype.R) by versioned gene ID. Slide 19 labels its first column “Transcript”. The rows are genes. Tet1, Tet2 and Tet3 aggregate [six, ten and five indexed transcripts](tables/tet_transcripts.tsv). The regenerated table labels them **Gene**. All three workbook estimates are positive with BH q above .05. All three refit intervals include zero. The [14 adult samples](tables/tet_strata.tsv) span P50–P126. [Fresh Salmon estimates](tables/tet_refits.tsv) support the same interpretation. Dnmt1 is missing from the workbook and higher in both age-specific refits. A [control-only age contrast](tables/tet_age.tsv) addresses a different question.

The earlier TET knockout note concerns [a separate Purkinje study](../70_purkinje/README.md). [97r09](section_97r09_apparent_tet_loss.R) follows [70j](../70_purkinje/section_70j_independent_denominator.R) from the shared symbols to the [14,292 apparent complete losses · EC2 preview](../index.html#file/97_rna_discussion/tables/tko_losses.tsv.gz). Of these, [14,077 contain positive knockout H](tables/tko_counts.tsv). For [Prss38](tables/tko_boundary.tsv), the printed M plus H is 0.01 while the reconstructed sum is just below that cutoff. A thresholded share of zero does not establish biological absence.

## Which results recur?

[97r10](section_97r10_equal_sample_counts.R) reconstructs the count comparison from [10f gene tests](../10_rna/section_10f_equal_samples.R) for each [five-pair choice](tables/rna_groups.tsv). With q < .05 alone there are 1,099 early and 1,543 full adult calls. The median among the 21 adult subsets is 984. Only when also requiring a point estimate exceeding 1.5-fold in magnitude do 20 of 21 adult subsets exceed the early count. The reported 567 versus 614 becomes 288 versus 448 on the same [10,333 autosomal genes · EC2 preview](../index.html#file/97_rna_discussion/tables/rna_genes.tsv.gz), with BH recomputed on the common family. Testing the fold threshold itself gives a third answer. [Both quantifications](tables/rna_summary.tsv) · [Changed memberships](tables/rna_changes.tsv) · [RNA figure](../11_workbooks/figures/11g_rna_comparison.pdf).

~~~r
sets <- readRDS("97_rna_discussion/tables/rna_sets.rds")
one <- sets[["retained adult_12345 common"]]
vapply(one,length,0L)
head(setdiff(one$q_and_1.5_fold,one$test_1.5_fold))
~~~

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/78_97_rna_discussion_README.log)

[97r11](section_97r11_repeated_rna_changes.R) uses [11f within-stratum differences](../11_workbooks/section_11f_shared_changes.R). Across distinct groups the mean product of signed genotype changes increases from 0.0299 to 0.0685 squared log₂ units. The [difference](tables/rna_recurring.tsv) is +0.0386 [0.0248, 0.0524] over chromosome omissions. The direct interaction test in [95lr04](../95_lab_review/section_95lr04_rna_claims.R) gives [398 discoveries](tables/rna_interactions.tsv). Of these, 119 have larger absolute estimates at the early age.

## Regeneration

Use the command at the top of each script from `research/R` in [mariner_env](../documentation/execution.md). Sections 01–11 can start separately with the linked saved tables. Section 04 also needs the generated 66g2 Parquet files and numerical Python environment on EC2. Section 05 reads the saved 66k4 chromosome-level observations. Section 08 reads a freshly generated 10b index list alongside the 10d fits. The other downstream tables are portable with the listed R packages. Run 12 after the selected calculations. A changed fit requires its upstream source and the corresponding sections here. In particular, changing the tested fold null requires a fresh 10f run. See the [original-cell checks and commands](../verification/rna/97_rna.md).
