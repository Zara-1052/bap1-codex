# 14  Which perturbation response does Bap1 RNA resemble?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/14_perturbations/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with the [four assignment versions](figures/14c_brd4_mapping.pdf) and the [animal-level comparison after state matching](figures/14j_matched_verified.pdf). The strongest overlap is with genes that decrease after Brd4 knockdown. This does not identify the cause of the Bap1 effect. The external studies differ in intervention and preparation. Brd4 uses ribosome-associated RNA, while Etv1 and Top1/2b use sorted nuclei. A gene absent from a selected list has unknown response in that list's comparison.

## Why matching a gene count is insufficient

[14a](section_14a_panels.R) recovers the [broad perturbation panels · EC2 preview](../index.html#file/14_perturbations/tables/perturbed_transcripts.tsv.gz) and the separate [long transcript lists · plain TSV](../reading/tables/14_perturbations/tables/long_transcripts.tsv) directly from the Zhao workbooks. The `brd4_loss` panel comes from Figure 6c. The `brd4` panel comes from Supplementary Table 3. Of the 165 Figure 6c rows, 67 lack a numerical Table 3 effect. They keep their direction but cannot contribute to a correlation of numerical effects. The optional 100 kb filter is a separate M10 span restriction.

[14b](section_14b_crosswalk.R) preserves the initial M10 transcript-parent join. The source study used M11. Follow the two [discordant long-loss records](tables/published_transcript_discrepancies.tsv) into [14c](section_14c_directions.R) and the [gene-level membership changes](tables/brd4_adult_changed_membership.tsv).

- Transcript ENSMUST00000193117 originally mapped to Gm38112. Its M11 parent is Ralyl. Only about one third of the longer M11 transcript fits inside the M10 Ralyl interval. The containment rule drops it. The reciprocal-overlap sensitivity restores it because over 99.8% of the shorter M10 gene fits within the longer transcript.
- ENSMUST00000209346 originally mapped to RP23-253I14.4. Its M11 parent A930011G23Rik contains 84.4% of that transcript and passes the containment rule. The strict comparison requires agreement with the original assignment too.

The adult comparison below uses control mean ≥10 with no additional M10 length restriction. Positive signed estimates indicate a larger decrease in selected genes. The adjusted excess uses separate length and baseline decile indicators. Intervals describe genomic variation across 498 five-megabase blocks at fixed animals.

| Assignment | Selected | Unlisted | Decrease among selected | Adjusted excess, log2 [95% interval] |
|---|---:|---:|---:|---:|
| Historical M10 | 92 | 15,178 | 65 | 0.410 [0.271, 0.549] |
| M11 parent sensitivity | 92 | 15,178 | 64 | 0.416 [0.274, 0.557] |
| M11 locus contained | 91 | 15,179 | 64 | 0.422 [0.279, 0.565] |
| Strict agreement | 90 | 15,180 | 63 | 0.408 [0.266, 0.549] |

[All versions](tables/brd4_adult_versions.tsv) · [Eligibility · plain TSV](../reading/tables/14_perturbations/tables/brd4_adult_eligibility.tsv) · [Denominators and signed effects · plain TSV](../reading/tables/14_perturbations/tables/brd4_adult_membership.tsv) · [Design columns · plain TSV](../reading/tables/14_perturbations/tables/brd4_adult_design_verified.tsv) · [Bin boundaries and covariance](gene_comparisons.R) · [288 design checks](../verification/rna/14c_designs.tsv).

## From genes to animals

| Open | Question | Inspect |
|---|---|---|
| [14d](section_14d_library_scores.R) | How much does each signature change within matched animals? | [Scores](tables/signature_library_scores_verified.tsv), [matching cells](tables/signature_library_background_verified.tsv), [fits](tables/signature_library_models_verified.tsv) |
| [14e](section_14e_normal_modules.R) | Do the selected day-4 and day-8 developmental modules show the same association? | [Transcripts · plain TSV](../reading/tables/14_perturbations/tables/zhao_published_normal_transcripts.tsv), [gene measures](tables/zhao_published_normal_genes.tsv) |
| [14f](section_14f_normal_alignment.R) | Does normal maturation explain the response across coding genes? | [All correlations](tables/sepp_bap1_correlations.tsv), [direction tests](tables/sepp_bap1_directions.tsv), [historical regressions](tables/sepp_adjusted_published_sets.tsv) |
| [14g](section_14g_normal_scores.R) | How does normal maturation appear in individual Bap1 animals? | [Library scores](tables/normal_library_scores.tsv), [effects](tables/normal_library_models.tsv) |
| [14h](section_14h_specificity.R) | Does matching by cell specificity and maturation change the inference? | [Exclusions · EC2 preview](../index.html#file/14_perturbations/tables/specificity_eligibility.tsv.gz), [library estimates](tables/specificity_adjusted_library_models_verified.tsv), [gene models](tables/specificity_adjusted_gene_models_verified.tsv) |
| [14i](section_14i_comparators.R) | Do known candidate genes and cultured Zic knockdowns support a general response? | [Candidate effects](tables/literature_candidate_effects.tsv), [Zic contrasts](tables/minto_zic_specificity_library_models.tsv) |
| [14j](section_14j_response_figures.R) | How do matching choices and age affect these comparisons? | [Maturation](figures/14j_maturation.pdf), [verified distributions](figures/14j_effects_verified.pdf), [historical distributions](figures/14j_effects_historical.pdf) |
| [14k](section_14k_mapping_consequences.R) | Which results are sensitive to the correction? | [Changes by analysis](tables/mapping_consequences.tsv), [individual intervals](tables/mapping_state_gene_coefficients.tsv) |

[14d](section_14d_library_scores.R) first balances fixed sets against other genes within each joint length and expression decile. The adult Brd4 gain-minus-loss score rises by 0.278 [0.222, 0.334], versus 0.143 [0.085, 0.201] for Etv1. [14h](section_14h_specificity.R) instead places both arms on common support within length, expression, specificity and maturation cells. The adult estimates become 0.282 [0.200, 0.364] and 0.0003 [−0.065, 0.065]. The populations differ. [Library models and weights](library_scores.R) · [State matching](state_adjustment.R).

**The transcript reassignment does affect two early sensitivity intervals.** In the gene-level Brd4-long minus Etv1-long loss comparison, normal-state adjustment alone gives [−0.485, 0.011] historically and [−0.558, −0.012] after locus verification. Adding specificity gives [−0.532, −0.020] historically and [−0.564, 0.014] after verification. Both point estimates remain negative. No tested animal-level score changes sign or interval inclusion of zero. These overlapping sensitivity tests warrant caution near a threshold.

A separate [flag audit](tables/mapping_parent_flag_audit.tsv) resolves one stale `changed_parent` value after restoring Gm26953 in the parent sensitivity. [Corrected metadata · plain TSV](../reading/tables/14_perturbations/tables/published_transcript_crosswalk_parent_id_refreshed.tsv) retain all exact IDs, directions and effects used by the models.

## Running and boundaries

From `research/R`, use cleave for 14a–e,g–i,k and mariner_env for 14f,j. Run 14a–d in order with [chapter 10](../10_rna/README.md) tables. The original Excel files and M11 annotation are on EC2. 14c,d and 14k run from saved tables on a Mac. 14f–i also need [15a–c](../15_cell_identity/README.md), and 14i needs the external Minto workbook. The NumPy integer stream reproduces block sampling in 14f. The calculations of the blocks, assignments, statistics and intervals are in R. Individual original draws were not stored, so the comparison there is against archived summary estimates. 14j uses the original plotting jitter stream. [Original study and history](../../investigations/perturbation_rna/README.md) · [Software](../verification/rna/README.md) · [Original and corrected row checks](../verification/rna/14b.tsv) · [All 11 historical and sensitivity tables](../verification/rna/14c.tsv) · [Matched model checks](../verification/rna/14h.tsv).

## Why the first library check halted

[Historical section 14l](historical/section_14l_missing_libraries.R) repeats the [attempted completeness rule](../../investigations/perturbation_rna/logs/sample_scores.log) on the saved adult genomic and early transcript estimates. In the adult release, 24,393 of 48,440 annotation rows have no normalized measurement in any library. None has a mixture of present and missing values. Excluding only the wholly missing rows leaves all 15,270 adult genes eligible by chromosome, effect and control abundance. All 16,296 early candidates have complete data. Compare [missingness per gene · EC2 preview](../index.html#file/14_perturbations/historical/library_missing.tsv.gz) and [eligibility by stage](historical/library_support.tsv). No unmeasured gene is assigned a zero score. The [14d calculation](section_14d_library_scores.R) uses the resulting complete matrices. [Check](../verification/rna/logged_failures.tsv).
