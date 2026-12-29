# 87t · Does the age interaction imply a change of mechanism?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/87_activity_history/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [one control and the two group means in 87t07](section_87t07_age_interaction.R). For H3K27ac the two ends of the first contrast are distal DNase sites with reproducible normal acetylation peaks only at P60 or only at P7. In controls their average log₂ late/early ratio changes from −1.160 at P12 to +2.893 in adults. Mutants bring both ratios closer to zero. The mutant change is **+0.355 at P12, −0.518 in adults**. The adult-minus-P12 interaction is −0.873 [−1.090, −0.655]. The sign reversal alone says little about why this happens.

[The second comparison](../37_nuclear/README.md) asks whether two *different* descriptions of normal activation distinguish the response at the same ages. Frank ranks P7-to-P60 change in cerebellum at a similar Zhao score. Zhao ranks P10-to-P20 change in sorted granule cells at a similar Frank score. Both condition on P14 activity. Each ranking defines its own two tails. For each library subtract the Zhao contrast from Frank. With fixed external overlap weights, [the difference](tables/history_effects.tsv) is −0.239 at P12 and −0.495 in adults. The adult components are −0.220 for Frank and **+0.275 for Zhao**. For Zhao the adult ratio moves *away* from zero. That observation motivates [a separate test](../87_activity_limits/README.md) of whether a common response curve can produce the measured ratios.

## Reconstruct the measurements

Run from `research/R`. The first block of each script gives a command. These two commands suffice to inspect the central comparison with the returned tables and the packages in [execution notes](../documentation/execution.md).

```sh
Rscript 87_activity_history/section_87t07_age_interaction.R
Rscript 87_activity_history/section_87t13_age_uncertainty.R
```

1. [87t01](section_87t01_normal_histories.R) joins the [Frank peaks](../41_development/README.md), [atlas](../42_lineage/README.md), [normal scores](../37_nuclear/section_37r1_activation_scores.R) and [collection metadata](../22_ubiquitin/README.md). Inspect [eligible panels](tables/panels.tsv) and [all 38 libraries](tables/libraries.tsv).
2. [87t02](section_87t02_fragment_matrix.R) counts every midpoint in the closed ±500 bp interval. Even spans use the left center. Deduplicate after requiring MAPQ ≥30. The [core and outer counts · EC2 preview](../index.html#file/87_activity_history/tables/matrix.rds) are in panel and source-index order. A nearby center can count the same pair. These are EC2 inputs. Read [20](../20_fragments/README.md) for extraction and alignment limitations.
3. [87t04](section_87t04_all_frank_windows.R) reconstructs [three windows · EC2 preview](../index.html#file/87_activity_history/tables/frank_windows.rds) for 111,795 Frank sites before selection, using [20d](../20_fragments/section_20d_sites.R) and the paired files. [87t05](section_87t05_normalized_tracks.R) uses [02b grids](../02_chromatin_signals/section_02b_signal_grid.R), [20f fingerprint assignments](../20_fragments/section_20f_identity.R) and both summation precisions. [Track ratios](tables/track_ratios.tsv) differ by at most 7.04 × 10⁻⁸ log₂ units. The observed bases are contiguous.
4. [87t06](section_87t06_reference_groups.R) re-derives the two replicate rules and conditional tails. [37s2](../37_nuclear/section_37s2_conditional_history.R) and [37t2](../37_nuclear/section_37t2_withhold_controls.R) fit the weights. Compare [positive counts and effective sizes](tables/reference_support.tsv). Inspect the sites that were left out in [reference_selection.rds · EC2 preview](../index.html#file/87_activity_history/tables/reference_selection.rds).

## Which choice could change the interpretation?

| Question | Executable comparison | Result to inspect |
| --- | --- | --- |
| Average intensities or their logs? | [87t07](section_87t07_age_interaction.R), [ratios](history_ratios.R) and [age model](age_effects.R) | [Each library](tables/library_values.tsv), [fragment effects](tables/effects.tsv) and [normalized tracks](tables/track_effects.tsv). For Zhao alone the age difference falls from +0.101 to −0.011 using the mean of log₂(count + 1). |
| Does tail assignment matter? | [87t08](section_87t08_rank_sensitivity.R) | [27 unweighted definitions](tables/group_sensitivity_raw.tsv). The adult Frank-minus-Zhao estimate stays negative. |
| Does one sample decide the sign? | [87t09](section_87t09_library_omissions.R) | [Each omission](tables/leave_one_out.tsv) and [ranges](tables/omission_ranges.tsv). All five Frank estimators retain direction after individual omissions. |
| Does lower enrichment explain the result? | [87t10](section_87t10_local_enrichment.R) | [Library summaries](tables/background_library_values.tsv) and [effects](tables/background_effects.tsv). Including enrichment reduces the estimates by 33% and 40%. Enrichment may itself respond to genotype. |
| Which uncertainty matters? | [87t11](section_87t11_library_and_site_uncertainty.R) and [87t14](section_87t14_genomic_omissions.R) | [Library bootstrap](tables/library_bootstrap.tsv), [site draws](tables/site_resampling.tsv), [block and chromosome estimates](tables/history_jackknife_summary.tsv) and [Cre sensitivity](tables/omitted_regions.tsv). The adult direct SE is 0.042 by library, 0.065 by chromosome, 0.059 by 10 Mb block. No weighted history site enters a padded Cre interval. |
| Do mutants lose a constant fraction? | [87t12](section_87t12_fraction_lost.R) and [87t13](section_87t13_age_uncertainty.R) | [Bootstrap](tables/compression.tsv), [unrounded](tables/compression_full.tsv), [small-sample intervals](tables/kappa.tsv). The estimated P12 minus adult fraction is +0.127. A z interval excludes zero, a t interval [−0.012, +0.266] includes it. Fitting a common fraction on the same two ages gives no independent prediction. |
| What is a plausible background? | [87t15](section_87t15_uniform_background.R) | [Readable sequence sweep](tables/kappa_background_sweep.tsv) and [limits](tables/background_limits.tsv). The sparsest territory limits the uniform fraction to 0.522. The difference stays positive but unresolved up to that limit. Far flanks contain regional signal. Subtracting them gives −0.026, dividing by them gives −0.386. |

After the EC2 stages, the saved inputs support 87t06–13 and 87t15 on a laptop. The two resampling scripts use NumPy solely for the specified random streams. The genomic omission script also reads the lab Cre BED. For the approximate [combined intervals](tables/combined_intervals.tsv), site variation increases the fragment interval width by a factor of 1.84. Applying the same site SE to the track Welch interval gives 1.44. Both calculations may count some sampling noise twice and hold fitted weights fixed.

## What changed in review?

- The [original audit](../../reviews/opus_audit/astra_timing/README.md) used a second, incomplete P12 extraction as a check. [87t03](section_87t03_older_extraction.R) reads the archived half-pair files on EC2. [87t16](section_87t16_collection_labels.R) shows that restoring both orientations changes the all-proper-pair P12 estimate from +0.3533 to +0.3554. Keep [this history](tables/half_pair_effects.tsv) outside the main run.
- The text described one residual degree of freedom after deleting a P12 collection. Four remaining libraries and two fitted coefficients give **two**. The fitted table used two. Only dropping 15 August 2023 gives a P12 interval spanning zero. [Both fits and the hypothetical one-df intervals](tables/collection_wording.tsv) show the consequence.
- The [verifier](../../reviews/opus_audit/astra_timing/verify/README.md) replaced the [whole-genome denominator](tables/full_length_sweep.tsv) with readable autosomes and added Satterthwaite intervals. At four of the 21 shared fractions the [corrected subtraction](tables/background_comparison.tsv) leaves a nonpositive mean. All four are beyond the feasible cap. The original P12 history estimates were already in [37u3](../37_nuclear/section_37u3_direct_comparisons.R).

[Agreement, replay commands and first failures](../verification/external/README.md#age-and-reference-history)
