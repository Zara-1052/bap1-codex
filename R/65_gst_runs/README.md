> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/65_gst_runs/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.


# 65g • Which libraries and regions determine a GST change?

The February and August adult MeCP2-GST tables use the same 14 underlying libraries. The February table reports recentered windows. August reports a smaller set of whole peaks. Treat them as alternative measurements of the same material. Absolute occupancy per cell is not measured in either table.

Follow the [original comparison](../../reviews/opus_audit/gst_runs/README.md) and [independent review](../../reviews/opus_audit/gst_runs/verify/README.md) from the inputs below. The checks were developed after seeing the results. The [earlier gene and peak audit](../65_methylation_panels/README.md) uses the February definition. See [verification](../verification/rna/65_gst.md) for input, site and numerical checks.

## Trace one library before comparing genotypes

[65ga01](section_65ga01_libraries.R) links the [30 alignments](tables/libraries.tsv) to [62 signal tracks](tables/normalization_files.tsv). It starts with [the track inventory](../02_chromatin_signals/tables/chromatin_tracks.tsv), [66n1](../66_noncg/section_66n1_GST_fragments.R) and the original BAM headers. The [reference exports](tables/inputs.tsv) have two genotype groups for the within-age comparisons. The separate age tables each have one genotype.

| Collection | Recorded stage | Pools per genotype | Comparison |
|---|---|---:|---|
| July 2025 | Adult, P90 | 2 | Both adult tables |
| September 2025 | Adult | 5 | Both adult tables |
| February 2026 | P13 | 5 | Early comparison and age tables |
| April 2026 | P12 | 2 | Early comparison and age tables |
| April 2026 | Adult | 1 | Age tables and adult sensitivity |

[65ga02](section_65ga02_depth.R) distinguishes mapped ends, [MAPQ-filtered counts](tables/bam_flags.tsv) and [proper autosomal fragments](tables/library_size.tsv). In S48mut1, 15,788,575 ends map and 13,876,378 are properly paired. Just this file lacks the explicit proper-pair step in its [header](tables/headers.tsv). Its 14,293,669 ends with mapping quality at least 15 correspond to 7,146,834.5 on the DiffBind scale. A half-integer denominator is possible because the filter acts on each end.

[65ga02b](section_65ga02b_positive_length.R) follows the September adult control 1 on chromosome 19. The [positive-template-length count](tables/chr19_positive_lengths.tsv) includes 185,950 proper pairs. Of these, 178,100 have MAPQ at least 30 on the positive end. That end is read 1 for 89,089 passing pairs and read 2 for 89,011. Requiring a distinct endpoint pair leaves 157,589. The [alignment check](../verification/rna/65ga02b.tsv) distinguishes these three quantities.

```r
source("65_gst_runs/input_tables.R")
sizes <- read_gst("library_size.tsv")
sizes[sizes$sample_number==48,c("track","bam_mapped","diffbind_libsize","frag_q15")]
cells <- read_gst("read_rule_counts.tsv.gz")
head(subset(cells, label=="aug S48", select=c(region,exported,pairs_proper,both_mapped,fragment)))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/36_65_gst_runs_README.log)

- [65ga03](section_65ga03_regions.R) chooses [2,000 autosomal regions per table](tables/identity_loci.tsv) and recovers [integer count steps](tables/normalized_factors.tsv). The smallest positive normalized number is **two counts** for S4mut2, S6mut3 and S10mut5. Applying the one-count assumption to those columns gives half-integers. [65ga06](section_65ga06_export_scale.R) shows [the initial failures](tables/initial_scale_failures.tsv) and [the sample names predicted by the run records](tables/export_columns.tsv).
- [65ga04](section_65ga04_bam_names.R) counts template names overlapping each region in all 30 BAMs, using [a coordinate join](indexed_reads.R) to restore query order. [65ga05](section_65ga05_read_rules.R) compares [individual ends, pairs, names and spans](tables/read_rule_summary.tsv). Among 300 high-count S48 windows per setting, using both mates mapped gives 94.7% exact matches in August and 99.0% in the age contrast. Requiring proper pairing gives only 57.0% and 84.7%. Assignment rules matter even with identical input filenames.
- [65ga07](section_65ga07_column_matches.R) ranks [all 1,320 candidate pairings](tables/column_candidates.tsv) by the variation in log ratios of reported normalized values to observed counts. All [44 winning files](tables/identity_columns.tsv) agree with the predicted sample identities. The two adult sixth columns in the age tables map to April indices 21 and 22. February has no per-sample columns. Of [five proposed library sets](tables/feb_candidates.tsv), the 14-library set best predicts the observed difference in log₂ concentrations, with correlation 0.99948 and mean absolute error 0.02393.

[65ga07b](section_65ga07b_mapped_depth.R) checks the [two mapped-depth denominators](tables/depth_scopes.tsv). The review describes 0.49% variation for all 15 mutant age columns. The calculation omitted P90_mut1, the S48 library. It gives 0.488% on 14 columns and 0.564% on all 15. The corresponding 15 control columns give 0.783%. S48 lies [just below the range of the other products](tables/depth_positions.tsv) in both exports. Substituting the April P12 index 17 for the actual adult index 21 would move [the adult control estimate](tables/april_alternative.tsv) to 24.75% above the mean. No sample assignment or model fit changes when the CV denominator is labeled correctly.

## Reuse the same molecules across interval definitions

[65gy01](../65_gst_young/section_65gy01_age_regions.R) defines the three fixed age-specific region sets and the 237,715 components of their union. [65ga08](section_65ga08_region_counts.R) overlays the positive-span pairs from [66n1](../66_noncg/GST_fragments.R). [The interval code](fragment_sets.R) counts an overlap when the fragment starts before the right edge and ends after the left edge of a half-open region. The gene analysis instead counts a midpoint. [Bap1 midpoint counts](tables/bap1_midpoints.tsv) and [the independent first-read counts](tables/bap1_first_reads.tsv) use the same core and two 10 kb flanks.

The February table has **199,515** autosomal regions. Among MAPQ 30 unique-endpoint fragments, summing region overlaps includes some molecules more than once. Across 30 libraries this gives 39,414,874 assignments including 22,595 repeated assignments. [The library-level totals](tables/interval_totals.tsv) keep the original count sum separate from the number of templates with at least one overlap.

## Running the measurement sections

Run the plain commands at the top of each section in `research/R`. The direct laboratory BAM, peak and normalized-export analyses require EC2. Use mariner_env for 65ga01–08, with the astra Python decoder configured by [shared/formats.R](../shared/formats.R). Run 65gy01 before 65ga08. 65ga02 and 04 can use `GST_WORKERS=3` for independent libraries. [Input settings](input_tables.R) group the laboratory, software and output paths. The 65p06b [gene membership table · EC2 preview](../index.html#file/65_methylation_panels/tables/quadrant_members.rds) supplies stable ordering of the minimum-q gene representatives.


## Which peaks change?

Start with [the figure](figures/adult_calls.pdf), then trace the [16 plotted cells](tables/adult_stacked.tsv) back through [65gb05](section_65gb05_measured_calls.R) to [65gb02](section_65gb02_call_overlap.R). A gain has higher mutant signal and FDR below 0.05. The top pair of bars asks where the February gains and losses went. The lower pair asks what evidence February supplied for each August call.

- [65gb01](section_65gb01_consensus.R) reconstructs the union of sample BED peaks and counts each library at most once per component. At support two, joining touching intervals gives 210,147 regions and matches 36,750 August keys directly. The [early calculation](tables/first_center_rule.tsv) assigned the start of a query first and reused that new start when calculating its end. This made the test span about 101 bases to the right of the putative center for a typical 401 bp window. [Testing just the midpoint](tables/consensus_check.tsv) places 202,514 of 202,650 centers in the supported union. [These 136](tables/centered_calls.tsv) include one autosomal gain and one loss. Both remain in the February table. This origin check did not select the tested windows.
- [65gb01b](section_65gb01b_overlap_requirement.R) independently requires at least one shared base in the BED inputs. This gives 210,027 regions at support two and **all 36,804 August keys**. Each of [the 54 earlier exceptions](tables/touching_intervals.tsv) is a smaller interval inside the touching union. The [two rules](tables/strict_consensus_summary.tsv) put exactly the same February centers inside a supported region. These results constrain how the table could have formed. An original August command is unavailable. The [minimum observed mean](tables/aug_filter_limits.tsv) is 16.000047 across 14 normalized columns. The archive cannot show whether all omitted regions fell below 16.
- [65gb02](section_65gb02_call_overlap.R) compares adult tables using closed DiffBind intervals, one base of shared sequence and optionally the Math1-Cre mask. [Window to peak](tables/run_overlap_states.tsv) chooses the longest overlap. [Peak to windows · EC2 preview](../index.html#file/65_gst_runs/tables/overlap_status.tsv.gz) counts every hit, retaining both the first release's minimum-q and average effects. The [slope and sign checks](tables/run_sign_concordance.tsv) compare those summaries with the August estimate. The [14 opposite estimates](tables/single_call_signs.tsv) among 8,323 regions called by either table all lack a February call. **None of the 5,529 regions called in both reverses direction.**
- [65gb03](section_65gb03_restricted_tests.R) explains why 3,071 February calls are untested. [Their log₂ signal](tables/feb_calls_by_aug_status.tsv) is lower. Gains still outnumber losses by 6.56 to one outside and 6.22 to one inside the August universe. Among August calls, 1,031 of 1,757 losses and 1,615 of 6,418 gains have no corresponding same-sign February call. The different fraction of new losses contributes to the lower gain-to-loss ratio.

For the [restricted multiple-testing comparison](tables/bh_by_mapping.tsv), use February p values from the 36,538 distinct covered windows. Reapply Benjamini–Hochberg once per window and restore every window–peak pair. The original calculation dropped a repeated edge where a single February gain touched two August regions. It kept the 6 bp overlap and lost the 336 bp one. Restoring that [one pair](tables/bh_differences.tsv) raises both corresponding counts from 4,802 and 5,402 to 4,803 and 5,403 of 6,408 jointly tested August gains. The loss counts stay at 726 and 1,074. The independent review read both starts as BED starts and retained all edges. [Four single-base overlaps](tables/coordinate_changes.tsv) were absent until conversion, including one gain.

### How much depends on S48?

[65gb04](section_65gb04_adult_omissions.R) takes the August count matrix and tests genotype with all 14 samples or after omitting one. First inspect [the initial fit and S48 deletion](tables/aug_s48_sensitivity.tsv), then [all 14 deletions](tables/aug_drop_one.tsv). The original analysis centered the remaining size factors and reported 7,366 calls. The independent check left the size factors on the initial scale and used the complete DESeq driver. It reported 7,349. [Changing one setting at a time](tables/s48_normalization.tsv) localizes all 17 switches to the size-factor centering step. Changing the count multiplier reconstruction or the DESeq driver independently causes no switches here.

The independent model retains 7,186 of 8,248 original calls with the same sign after omitting S48. The other omissions retain 87.8–95.1%, compared with S48's 87.1%. Only [65gy07](../65_gst_young/section_65gy07_adult_run_term.R) uses the measured MAPQ exposure to reconstruct [every August p and q value](../65_gst_young/tables/lab_depth_tests.tsv). Rounded factors can produce the same calls while shifting q by as much as 0.00322.

```r
source("65_gst_runs/input_tables.R")
z <- read_gst("adult_overlap.rds")
z$pairs[z$pairs$feb_id==7823,]
sensitive <- read_gst("s48_normalization.tsv")
sensitive[1:3,]
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/36_65_gst_runs_README.log)

## Is an age difference identifiable apart from run?

[65gc01](section_65gc01_age_models.R) and [65gc02](section_65gc02_age_evidence.R) introduce the controlled comparison. Each genotype supplies eight adults and seven early libraries. The raw age tables report young minus adult. Positive numbers in the analysis below indicate greater adult signal. The independent checks reuse the same biological material.

| Design | Positive group relative to comparison | Control calls | Mutant calls |
|---|---|---:|---:|
| Laboratory release | Adults versus P12 and P13 | 13,752 | 33,763 |
| M0, original refit | All adults versus P12 and P13 | 13,752 | 33,767 |
| M1, add run | April adult versus April P12 | 3,556 | 14,203 |
| A | September adult versus April P12 | 5,158 | 12,044 |
| B | P13 versus P12 on different dates | 0 | 0 |
| C | September adult versus July P90 | 6,958 | 1,033 |
| D | September adult versus P13 | 6,326 | 14,749 |

See [control](tables/age_run_models_ctrl.tsv) and [mutant](tables/age_run_models_mut.tsv) effects with [exclusions](tables/age_omissions.tsv). M1 uses the other dates to estimate variation, but only one adult and two P12 libraries per genotype identify its age coefficient. In C, [5,152 control and 982 mutant](tables/age_refits.tsv) P90-higher calls are also adult-higher laboratory calls. Age and sequencing date remain inseparable over most of this design. The precise day for the September adults is unknown.

[65gc06](section_65gc06_age_orientation.R) resolves the [four additional mutant calls](tables/age_exceptions.tsv) in the older M0 refits. Directly measuring MAPQ-filtered library depth restores the reported total of 33,763, but two identities still differ. Fit the laboratory coefficient as young relative to adult, then reorient it for interpretation. With that ordering and the measured depth, [both releases](../verification/rna/65gc06.tsv) agree for every p, q and call. [The six sensitive positions](../verification/rna/65gc06_altered.tsv) identify where one or both settings mattered. [65gc07](section_65gc07_recover_fold.R) recovers the displayed posterior effect separately. [65gc08](section_65gc08_release_summary.R) records [the effect changes and numerical settings](tables/shrinkage.tsv). All reported signs and call labels agree. One OpenBLAS thread for the August fit and two for age were chosen after comparing both settings. [Numerical sensitivity](../verification/rna/65_gst.md#shrinkage-and-numerical-sensitivity) explains why a single setting did not match all reported Fold values to the requested precision. The laboratory thread count is unknown.

### Independent library comparisons

[65gc03](section_65gc03_disjoint_samples.R) forms log₂ ratios of normalized means after adding one count. D compares September adults with P13. W compares April adults with P12. These ratios use disjoint libraries. The original mean-count threshold of 10 uses all 15 libraries. [Alternative filters](tables/age_slopes.tsv) include a discovery-only screen, an unused P90-pair screen and no threshold.

| At D greater than one | Control | Mutant |
|---|---:|---:|
| Positive W among selected regions | 6,223/6,488 | 13,018/13,033 |
| Positive W across all screened regions | 46.6% | 80.5% |
| Expected after P90 strength matching | 88.4% | 97.9% |

[65gc04](section_65gc04_strength.R) makes the comparison within [deciles of P90 strength](tables/age_deciles.tsv). The [matching table](tables/age_matching.tsv) includes [young-higher regions](tables/age_replication.tsv) and cutoffs one and two. The high baseline in mutants explains much of the raw sign agreement. For controls, average W moves from −0.75 to about +2.04 across the P90 deciles. An age-associated change in concentration could affect many regions at once.

[65gc05](section_65gc05_other_genotype.R) removes within-decile means from both ratios, then compares the slope to [all 60 same-age peer contrasts per genotype](tables/peer_slopes.tsv). Each peer comparison sets aside three libraries and recomputes D from the remainder. The [original null](tables/age_null_w.tsv) used one library minus two for both ages. The partial-null check reversed the P13 sign to make the singleton play the younger role. Both conventions are available.

The unadjusted W-on-D slope is 0.918 for controls and 0.992 for mutants. [Removing P90 strength](tables/partial_slopes.tsv) gives 0.448 and 0.616. After grouping by the other genotype at overlapping windows, the slopes are 0.797 and 0.934. Each exceeds its maximum same-age comparison. Restoring the first base of each age interval adds [13 control and 14 mutant matches](tables/strength_changes.tsv) and changes no partial slope by 0.0002 or more. Directional agreement survives the control. Replicated age effect sizes and a biological explanation for the global shift remain unresolved.

[65gc05b](section_65gc05b_peer_ranges.R) reconciles the [largest positive same-age slopes](tables/peer_maxima.tsv) with the reported range. In controls, the original summary gives 0.177–0.194. Including the seven young mutant libraries as the third strength definition changes the [lower endpoint to 0.142](tables/peer_ranges.tsv). The mutant range is 0.242–0.464. The observed slope exceeds its same-age maximum for every proxy and each endpoint convention.

Run 65gb01 through 05 with mariner_env except 65gb04, which uses diffbind. For 65gc01 and 06 use diffbind. The remaining calculation sections use mariner_env, with the exception of 65gc07, which uses diffbind after [65gy07](../65_gst_young/section_65gy07_adult_run_term.R). Start from [65gy01](../65_gst_young/section_65gy01_age_regions.R) and the [remaining early comparisons](../65_gst_young/README.md) to contrast genotype responses by age. Return to [the verification notes](../verification/rna/65_gst.md) for precision, model exceptions and the original report links.


## Does the gene assignment change between releases?

[65gd01](section_65gd01_peak_annotation.R) annotates a sample of 20,000 February windows, the complete August table and all 202,650 February windows. The [sample gate](tables/annotation_gate.tsv) compares seven fields separately. ChIPseeker 1.42.1 with the installed knownGene reference reproduces the original gene IDs and TSS distances on the complete February input. [71 symbols · EC2 preview](../index.html#file/65_gst_runs/tables/annotation_differences.tsv.gz) change. The sample-only call changes 42 symbols, compared with nine in the same sampled rows after full-table annotation. [The full agreement table](tables/annotation_agreement.tsv) shows that annotation strings differ much more frequently. Inspect the relevant field before interpreting agreement as stable gene assignment.

Use mariner_env with its `astra-R` directory on the library path. [The exact software call](../logs/rna/65gd01.1.log) and the [complete August object · EC2 preview](../index.html#file/65_gst_runs/tables/annotation_aug.rds) are available alongside the [February reannotation · EC2 preview](../index.html#file/65_gst_runs/tables/annotation_feb.rds).


### What changes if only one peak set is used?

Start with [the release comparison](figures/release_odds.pdf). Moving from February to August changes both the measurement and the genes available for comparison. The four rows of each panel compare all February genes, February within the shared set, August in that same set and finally all August genes. In the local gene-body comparison, 57.2% of the decrease in log odds occurs at the first restriction.

[65gd02](section_65gd02_nearest_release.R) shows the tied assignments at **Patj**. Both peaks hit a TSS. Source order picks a gain with FDR 0.0000039. Genomic position instead picks a below-threshold peak with FDR 0.967. [All tie choices · EC2 preview](../index.html#file/65_gst_runs/tables/gene_releases/nearest_choices.tsv.gz) and [the six definitions](tables/gene_releases/eligibility.tsv) are available. [65gd03](section_65gd03_profiles.R) preserves [every H2AK119ub gene · EC2 preview](../index.html#file/65_gst_runs/tables/gene_releases/master.rds) and its [descriptive profile](tables/gene_releases/profiles.tsv). Eight genes in that master gain an assignment in the complete February reannotation. None enters the joint comparison.

[65gd04](section_65gd04_joint_release.R) uses the [paired unique DNA loci](../65_methylation_panels/section_65p01_pair_intervals.R). The first two odds compare **archival** joint changes in DNA against nearest or any assigned GST gain. [All four Fisher comparisons](tables/gene_releases/pairwise.tsv) and the [exclusive three-way table](tables/gene_releases/exclusive.tsv) preserve neuronal membership as well. These are nominal intervals treating genes as independent.

| Version | Peak assignment | Nearest gain odds ratio | Any gain odds ratio |
| --- | --- | ---: | ---: |
| H1 | February, original order | 1.79 | 1.96 |
| H2 | February, genomic tie rule | 1.57 | 1.96 |
| H3 | February, new annotation | 1.79 | 1.96 |
| H4 | February restricted to genes also measured in August | 1.46 | 1.70 |
| H5 | August, original order | 1.39 | 1.56 |
| H6 | August, genomic tie rule | 1.35 | 1.56 |

The [historical summary](../../reviews/opus_audit/gst_runs/README.md) reports the two August totals as if they were retained February genes. The [actual intersections](tables/gene_releases/common_gene_counts.tsv) contain **9,277** of 16,886 assigned genes and **7,406** of 14,563 local genes. The larger August totals of 9,363 and 7,508 include 86 and 102 August-only genes. The original calculations used the correct subsets. The interval for the nearest assigned gain OR in H4 spans one [0.94, 2.27]. Both unrestricted release estimates remain above one with intervals excluding one. [The two measurements on shared genes](tables/gene_releases/shared_only.tsv) give 1.46 for February and 1.39 for August.

[65gd05](section_65gd05_local_assignments.R) starts at [65ge09's restored loci and count-based DNA calls](../65_gst_exposure/section_65ge09_restore_gene_end.R). A peak must pass the mask, overlap the gene and be assigned to it. Of 7,406 jointly measured genes, [468 gain under both definitions](tables/gene_releases/local_gain_label_crosstab.tsv), 86 only in February and 115 only in August. The [7,157 tested only in February](tables/gene_releases/local_universes.tsv) include 2,027 joint DNA calls and just 20 GST gains.

[65gd06](section_65gd06_local_effects.R) recomputes [the original and shared-only estimates](tables/gene_releases/local_estimates.tsv). For these local comparisons, joint DNA calls come from the corrected eight-pool tests. The intervals omit autosomes. The whole-population odds ratio changes from 2.36 to 1.82. After balancing measured genes on local peak count, width and CpG opportunities, it changes from 2.13 to 1.89. The difference in mean 5mCG change decreases from +1.89 to +1.58 percentage points. The 5hmCG contrast is small in both.

[65gd07](section_65gd07_boundary_check.R) reproduces a one-base discrepancy in the [independent review](../../reviews/opus_audit/gst_runs/verify/README.md). Its mask used converted BED starts. Its actual overlap used the inclusive number as a BED start. The repair restores [five February pairs and one August pair](tables/gene_releases/left_edge_pairs.tsv). Only **Slx1b** was otherwise absent, and its peak has no gain. [65gd08](section_65gd08_common_support.R) repeats the [original](tables/gene_releases/v_g3_local.tsv) and [corrected](tables/gene_releases/v_g3_local_restored.tsv) Woolf intervals. The assigned February odds change by +0.000246, unaltered at three decimal places. Dropping the matching-symbol rule admits additional local peaks. The [unrestricted overlap comparison](tables/gene_releases/geometric_populations.tsv) has 8,373 shared genes.

[65gd09](section_65gd09_release_figure.R) displays [all four comparisons](figures/release_odds.tsv). The [partition of log-odds changes](tables/gene_releases/release_changes.tsv) depends on the chosen sequence of restrictions. Differing background measurements or detection limits can contribute. Peak geometry and region filtering changed together.

Run 65gd02–08 under mariner_env, then 65gd09 under cleave. With the supplied 65gd01, [65p01](../65_methylation_panels/README.md), [66q1 and 66t1–3](../66_noncg/README.md), [70h](../70_purkinje/README.md) and [65ge09](../65_gst_exposure/README.md) tables, the remaining EC2 dependencies are the two exclusion masks for 05 and 07. The other sections work on the transferred tables with their listed packages. [Verification](../verification/rna/65_gst.md#alternative-gene-populations) includes all 54 original gene products, both versions of the coordinate rule and every joint-effect omission.

