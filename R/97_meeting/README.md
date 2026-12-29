# 97mt · Which result am I looking at?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/97_meeting/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open the [released slides](../../discussion/astra-lab-meeting/BAP1.pdf) beside the [slide index](tables/slides.tsv). The [earlier web talk](../../discussion/BAP1-lab-meeting.html) and the [numbered figure guide](tables/figure_guide.tsv) use different numbers. For example, PowerPoint slide 8 concerns regional CAC, HTML slide 8 concerns two sets of ubiquitin gain sites, and **figure 8** shows three histone marks and RNA.

The [earlier project summary](../../astra-bap1/BAP1-lab-summary.html) and its [presentation](../../astra-bap1/BAP1-lab-meeting.html) contain a different cross-assay comparison. Use [97d13 to recover the 213 matched pairs](../97_contact_discussion/section_97d13_midpoint_pairs.R), [97d14 for the ratios and Fieller intervals](../97_contact_discussion/section_97d14_fieller_intervals.R) and [97d15 for the plot](../97_contact_discussion/section_97d15_early_figure.R).

## Choose a comparison

| PowerPoint | Earlier HTML | Question and calculations |
|---|---|---|
| 1, 4–7, 27–28 | 13–17 | [How do the differences between genes and within genes move in opposite directions?](../97_gene_discussion/README.md) |
| 3, 10, 16, 20, 22 | 4–6, 24, 27–28 | [What survives changes to fragments, normalization and matching?](../97_chromatin_discussion/README.md) |
| 8 | 12 | [Do CAC and PC1 predict different chemical outcomes?](section_97mt03_cac_and_compartments.R) |
| 9, 11, 21, 29 | 18–20, 25–26, 36–37 | [How do partner choice, distance and detection affect the Hi-C result?](../97_contact_discussion/README.md) |
| 12–13 | 8–10 | [Why do three site comparisons give different answers?](section_97mt04_three_site_comparisons.R) |
| 14 | 22 | [Can the observed normal profiles explain the center split?](section_97mt05_shared_positions.R) |
| 15, 17–19, 30 | 21, 23, 31, 34–35 | [Which RNA, Tet and recombinant GST comparisons hold?](../97_rna_discussion/README.md) |
| | 7, 11 | [Do all methylation increases require more modified CG?](section_97mt06_genes_and_peaks.R) |
| | 29–30 | [Can fewer overlapping pairs coexist with frequent adult loss?](section_97mt07_fixed_developmental_sites.R) |
| | 32–33 | [What changes when we count pools, restore boundaries and test equivalence?](section_97mt08_pool_and_endpoint_decisions.R) |
| 2, 23–26 | 1–3, 38–40 | [Investigation history and interpretation](#where-the-claims-end) |

## Trace the change of population

1. In [HTML 8](../../discussion/BAP1-lab-meeting.html#s8), [59j](../59_masking/section_59j_matched_ub.R) starts with 500 bp windows gaining at least 20 points in separate normal controls. Groups differ in other chromatin marks. **KR** gains H3K4me3 and RING1B. **Ac** loses H3K27ac. Both gain about 0.754 log₂ H2AK119ub when the estimate from 12 adult libraries is used for matching. Selecting on the older collection leaves a 0.130 log₂ difference in the younger collection. [Three read-based selections](tables/read_match.tsv) show the uncertainty in this balance.
2. [Slide 12](../../discussion/astra-lab-meeting/BAP1.pdf#page=12) needs common measurements across bands. Of 785 KR and 2,833 Ac windows in the earlier analysis, 761 and 2,733 remain. [97mt04](section_97mt04_three_site_comparisons.R) retains the [site identities and weights · plain TSV](../reading/tables/97_meeting/tables/window_members.tsv). The two center estimates go from −7.46 and +7.36 points to −7.52 and +7.29. The Ac minus KR gap changes from 14.82 to 14.81. Of this, 14.01 points come from 5mCG. Both groups lose 5hmCG and both gain total modification in the [outer bands](tables/window_changes.tsv). See [81h](../81_joint_sites/section_81h_previous_weights.R) for the pool assignments and [84l](../84_spatial_recount/section_84l_position_table.R) for the plotted estimates with uncertainty.
3. Slide 13 uses [13,221 covered control H3K27ac peaks](tables/peak_eligibility.tsv). Four fail the count screen. Of the remainder, only a subset qualifies for each [mark group and date split](tables/peak_screens.tsv). The [paired contrasts](tables/peak_comparisons.tsv) compare a large shift in one mark with a small shift in the other. Acetylation loss carries a larger extra central increase. The original prediction of ubiquitin dominance farther out failed. See [82](../82_spatial_matches/README.md) for weight fitting and [87](../87_activity_precision/README.md) for measurement error.
4. Slide 14 goes back to KR and Ac, now on [shared CpGs across studies](../88_maturation/README.md). The 15.54 points are an adult mutant difference between groups. Subtracting the normal adult gap gives 15.02. Also subtracting the outer genotype difference gives **13.36** [12.22, 14.52]. The largest change allowed by a common mixture of the measured normal profiles is **2.35**. The [per-assignment bounds](tables/exchange_by_assignment.tsv) and [genomic intervals](tables/exchange.tsv) show the remaining 11.01 points. In the seven [external profiles](tables/normal_profiles.tsv), the largest absolute central gap is 0.640801 points. Read “at most 0.64” at slide precision. The [separate 25 kb comparison](tables/age_alignment.tsv) refers to share, with 46.5% of repeatable variation opposing maturation. That estimate uses [disjoint control halves](../47_progression/section_47f_disjoint_controls.R).

To inspect the excluded records from one assignment, start in `research/R`.

```r
w <- read.delim("97_meeting/tables/window_members.tsv.gz")
subset(w, assignment == "w11F" & arm == "KR" & !retained,
       select = c(chrom, start, screen_gain, lab_logFC, weight, total_adult))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/77_97_meeting_README.log)

## Follow the denominators

- [97mt03](section_97mt03_cac_and_compartments.R) uses 85,645 bins, one vote each. The [two-by-two correlation matrix](tables/region_matrix.tsv) and [19 omissions](tables/omitted.tsv) test constant proportionality under a stated error assumption. In the [upper CAC percentile](tables/tail_bins.tsv), 581 of 857 regions gain total and lose share. Requiring that combination in both female batches leaves [494](tables/tail_signs.tsv). These signs were investigated after seeing the curve. Start at [85r01](../85_region_review/section_85r01_independent_donors.R) for specimens and [85r14](../85_region_review/section_85r14_profile_values.R) for the [plotted points](../85_region_review/figures/profiles.pdf). The [CAC note](../../discussion/cac.md) also addresses GST, covered [separately](../97_rna_discussion/README.md).
- [97mt06](section_97mt06_genes_and_peaks.R) starts with all corrected adult full peaks in [09a](../09_endpoint_effects/section_09a_retest.R). Among 16,471 ubiquitin gains, 4,967 have supported 5mCG increases and 1,291 have decreases. The [odds](tables/peak_odds.tsv) describe a population. In [3,171 long isolated genes · plain TSV](../reading/tables/97_meeting/tables/long_gene_members.tsv), 5mCG changes by +1.16 points. The [decomposition](tables/gene_balance.tsv) gives +1.21 from balance and −0.05 from amount, calculated [within pool pairs](../86_chemical_balance/section_86a_individual_amounts.R).
- [97mt07](section_97mt07_fixed_developmental_sites.R) compares the mistaken prefix and [legal placements](../65_histones/05_placement/README.md). Among loss peaks, moving the developmental peaks gives 1,003 pairs against 3,279 expected. Moving adult peaks instead gives [844 expected](tables/relocations.tsv). A further [coordinate repair](tables/placement_coordinates.tsv) changes neither sign. [Adult fragment counts at fixed intervals](../65_histones/06_development/README.md) answer a separate question. The adult loss rates of 31.5% versus 20.4% narrow to [8.18% versus 8.38%](tables/fixed_intervals.tsv) at summits.
- [97mt08](section_97mt08_pool_and_endpoint_decisions.R) distinguishes the lab's adjusted values from applying BH again only to the autosomes. HTML 32 calls the second number “original”. The [three call totals](tables/pool_calls.tsv) are **4,951** from the supplied q values, **4,974** after autosomal BH and **1,178** with paired edgeR. [These 23 genes](tables/pool_decisions.tsv) explain the first change. The model comparison cuts the list by 76.3% using the slide baseline, 76.2% using the first. All 1,178 edgeR calls were also autosomal binomial calls. See [08d](../08_pool_models/section_08d_call_sets.R).
- Restoring one base at [early summits](tables/peak_edges.tsv) adds 22 measurable intervals. One [adult gain peak](tables/adult_changed_peaks.tsv) loses both calls. Among 5,559 adult genes with higher 5mCG and lower 5hmCG, 3,627 estimates lie within one point of zero total change. Only [179 pass equivalence](tables/reciprocal.tsv) using the [two one-sided tests](../09_endpoint_effects/section_09c_equivalence.R).

## Where the claims end

The [project history](../../astra-bap1/PROCESS.md), [first investigation](../../CONTINUATION.md), [Opus review](../../OPUS_REPORT.md), [status record](../../STATUS.md) and [last review](../../FABLE_FINAL.md) place the first launch on December 18, review handoff at 09:54 UTC December 19 and second close at 05:31 UTC December 20. The last reviewer also saw the later chemistry check. [Slide 2](../../discussion/astra-lab-meeting/BAP1.pdf#page=2) and HTML 1–3 summarize this history. These are reviews of the same observations.

Use [94](../94_claims/README.md) for statements in the scientific [synthesis](../../SYNTHESIS.md) and [manuscript recommendations](../../synthesis/papers.md). The last discussion slides propose mechanisms and follow-up questions. The data leave the order of molecular events, the contribution of unmeasured cell states, absolute histone abundance and direct recruitment open. P21 is a proposed comparison in the lab discussion. It is also an age in an external normal reference. These are distinct roles.

## Run just the relevant section

Use `Rscript 97_meeting/section_97mt01_follow_a_slide.R` from `research/R`. [01](section_97mt01_follow_a_slide.R) needs the sibling discussion files. [02](section_97mt02_panel_boundaries.R) uses 01 to redraw the [16 panels](figures/slide_panels.pdf). Sections 03–08 are independent of 01–02 and of each other and use returned upstream R tables. The full input generation in the linked chapters needs EC2. These sections can run on a laptop with the [listed R libraries](../documentation/execution.md) and the original tree. To change a measurement rule, regenerate its upstream section and dependent tables first. The historical text stays fixed. Use [the verification guide](../verification/external/97_meeting.md) to compare the resulting estimates to what the lab saw.
