# 29pr · Which version of a Polycomb result am I reading?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_protocol/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

**An identical command can produce a different table after a code change.** Start with [the two ridge releases](section_29pr09b_versioned_outputs.R). Both used the command for training the active-site ridge models. The first requested removal of a mutant H3K27me1 variable that the full model never included. This left one comparison unchanged. A second nominal ten-variable removal actually removed nine. [The revised specification](../29_polycomb/section_29d2_predictors.R) dropped both labels. [The change in predictive performance](tables/ridge_release_changes.tsv) for the second label was 0.053 in Q² for the main H3K27me3 response, attributable to those nine variables together. The two labels accounted for ten rows. All 410 shared model and outcome rows stayed unchanged.

The [original numerical audit](../../investigations/polycomb/reproduction.md) checked the final programs against the top-level results. [All 48 tables matched](../verification/chromatin/early_protocol/pass1/all_tables.tsv) after decompressing their contents. To check an earlier release, one must also recover its program versions and use the corresponding result files.

## Recovering the earlier releases

1. [29pr01](section_29pr01_study_inputs.R) identifies the [study files](tables/sync.tsv) and [separately retained inputs](tables/retained.tsv). Every file named in both final historical inventories has the expected bytes. One later desktop metadata file appears outside that list. [The two Zic inventories](../verification/chromatin/fields/29pr01_changes.tsv) differ in eight files and four additions. The earlier and current loop tables match. See [the contact study](../29_contacts/README.md).
2. [29pr02](section_29pr02_execution_records.R) distinguishes 1,078 completed calls, 67 failures and 22 without a terminal record. In [the execution table](tables/executions.tsv) filter `normalized` for `models.py training ridge`. Then inspect `ridge` and `ridge_reduced` in [the entry-script hashes](tables/entry_scripts.tsv). The two programs differ. Each original header also includes nearby code files, whether imported or not.
3. [29pr03](section_29pr03_source_versions.R) first reproduces [the 42 entries listed as unavailable](tables/source_revisions_unavailable.tsv). The original search included `code/` and `earlier/`. Looking in `logs/` as well recovers [29 exact versions](tables/expanded/recovered.tsv), including `initial_models.py.txt`. Of [13 remaining rows](tables/expanded/still_missing.tsv), nine are failed releases, three are old figure layouts and one is a version of the non-CG flank test used in two calls. [Complete headers](tables/expanded/launch_support.tsv) are recoverable for 943 of 1,167 jobs. A missing program in a header does not establish that the calculation used it.
4. [29pr09](section_29pr09_early_replay_sets.R) names the [48 numerical targets](tables/early_tables.tsv). [29pr09b](section_29pr09b_versioned_outputs.R) assigns [the appropriate release](tables/early_targets.tsv) to each early command. All seven complete launch snapshots reproduced [their 40 tables](../verification/chromatin/early_protocol/archived2/recovered.tsv) byte for byte. Four match the first ridge files under `screen_first/`. The two non-CG comparisons could only be checked with the revised programs. Their eight later tables agree. These limited replays used supplied upstream data and independently written destinations.

| Follow the biology | Inspect the calculation |
|---|---|
| Gene timing | [29gt02–04](../29_gene_timing/README.md) |
| Paired flanks and non-CG change | [29s01–03 and 29s18–19](../29_sides/README.md) |
| Ridge, response groups and forecasts | [29d and 29e](../29_polycomb/MEASUREMENTS.md) |
| Held-out H3K36 replicates and count scales | [29k13–16](../29_k36/README.md) |

## What the serial instructions can establish

[29pr04](section_29pr04_recorded_plans.R) reconciles [2,054 actions](tables/rebuild_audit.tsv) in [five transcripts](tables/plan_totals.tsv) with actual calls. [29pr04b](section_29pr04b_driver_changes.R) follows [17 driver files](tables/driver_versions.tsv), including one final duplicate. The [changed lines](tables/driver_line_changes.tsv) show how the list of default analyses and its additional options evolved.

[29pr05](section_29pr05_step_evidence.R) finds [421 direct matches among 444 final actions](tables/final_commands.tsv). The remaining 23 have [other execution evidence](tables/indirect_matches.tsv). For instance, SRR37101551 finished before an interrupted adult job stopped. Its [fragment receipt](../29_raw/tables/adult_sources/raw_me3_summary.tsv) and alignment log independently identify the saved sample. [29pr06](section_29pr06_nested_stages.R) separates [the original failures and retries](tables/individual_jobs.tsv). The held-out H3K27me3 response lacked common support under one context match. The successful repeat still records that [unsupported fit](../29_polycomb/tables/matching/branch_holdout_support.tsv). [29pr06b](section_29pr06b_completed_inputs.R) checks [ten completed acetylation libraries](tables/acetylation_release.tsv) that determined when the ESC pilot could use additional workers.

[29pr07](section_29pr07_checkpoints.R) identifies [503 calls within nine repeated stages](tables/checkpoint_support.tsv). Only four series printed a final `finished` marker. A separate preparation series reported `more` twice. The [paired mapper test](../29_visibility/README.md) then used 5,000 pairs from that first sample. Other series stopped at named sample boundaries. A command match alone does not demonstrate a complete series.

[29pr04c](section_29pr04c_sample_boundaries.R) makes the consequences explicit.

- The [paired neuronal comparison](tables/populations/paired_reference.tsv) has 13 complete profiles but only 12 in the [age comparison](../29_visibility/section_29v20_age_at_equal_depth.R).
- The [depletion series](tables/populations/depletion.tsv) has six original and three alternate mappings. See [29sh12](../29_shipman/section_29sh12_paired_references.R).
- The [ESC alternatives](tables/populations/esc_endpoints.tsv) range from 13 to 61 files. Only 14 were measured. Under the 13-file plan, the second WT H3K27me3 profile had no KO partner. The [revised guard](tables/populations/joint_guard.tsv) reserved the two-pair [joint decomposition](../27_esc/section_27n_starting_levels.R) for 14.
- The additional `ub` and `complete` phases are [newly exercised alternatives](../29_coding/UB_REPLAY.md) outside the final 33-phase schedule. Their later consequences include [position estimates](../29_position/README.md) and [marker comparisons](../29_marker/README.md).

## Starting from a program, table or document

Use the [final actions and additional options](../verification/chromatin/driver_history/final_to_R.tsv), [earlier calls](../verification/chromatin/driver_history/earlier_to_R.tsv), [alternative ESC branches](../verification/chromatin/driver_history/esc_to_R.tsv) or [actual entry versions](../verification/chromatin/driver_history/entries_to_R.tsv). Each lists candidate R sections for the source. Choose the corresponding responsibility in [the source map](../verification/chromatin/driver_history/roles.tsv) by reading the command's arguments and its scientific question.

[29pr08](section_29pr08_source_links.R) checks [local reference links](tables/documents/document_links.tsv). [29pr08b](section_29pr08b_program_receipts.R) reproduces the earlier [directory error](tables/documents/directory_test.tsv) and starts the revised procedure in a fresh location. No scientific computation or data transfer is implied by a syntax check.

Run from `research/R` using each file's opening command. For the full order, EC2-only inputs, outcomes and known limitations see [VERIFICATION.md](VERIFICATION.md). A Mac reader can use the saved inventories and findings directly. Changing a source version calls for rechecking 29pr02–04, 29pr09 and the analysis identified by the affected program. A change to a measured input also requires rerunning its dependent scientific sections.

## Measurements first recorded in commands

[29pr11](section_29pr11_consensus_versions.R) returns to the [initial file search](../../investigations/polycomb/logs/me1_consensus_search.txt). Read [the four contig counts](tables/control_assemblies.tsv) and [the twelve source names](tables/control_files.tsv) before identifying the H2AK119ub control file. The two control versions have 32,986 and 27,635 autosomal rows, with only [1,554 full intervals identical · EC2 preview](../index.html#file/29_protocol/tables/control_versions.tsv.gz). The shell excerpt in the search describes a minimum of two inputs. [29m02](../29_marker/section_29m02_recover_rosters.R) identifies which [replicate and width rules](tables/control_recovery.tsv) produce each observed autosomal result.

[29pr12](section_29pr12_window_support.R) translates the [earlier window check](../../investigations/polycomb/logs/closeout_windows_check.log). The seven [panel summaries](tables/mask_comparison_sizes.tsv) use 4,752 centers plus six intervals for each of 4,437 sites with complete flanks. On each side of the 1 kb tile containing a summit, the three interval widths are 2,000, 8,000 and 40,000 bp. Compare [the exact join · EC2 preview](../index.html#file/29_protocol/tables/mask_comparison_windows.tsv.gz) with the [mask analysis](../29_visibility/section_29v12_subsample_profiles.R).

Use the header commands from `research/R`. 29pr11 needs the EC2 BEDs after [65n](../65_histones/03_adult/README.md) and 29m02. 29pr12 uses the transferred 29m1, 29s01 and 29w03 tables. [Verification of both sections](../logs/chromatin/check_29pr11_12.1.log) checks all twelve paths, counts, exact overlap keys and 31,374 windows. [Other early commands](../verification/chromatin/check_29pr13.R) confirm the empty-vector profile boundaries and [29kc04](../29_k36_context/section_29kc04_context_check.R) crossover. All [four effective sample sizes](../29_k36_context/tables/p21_support.tsv) and 1,075 sites above both P21 medians agree. [Log](../logs/chromatin/check_29pr13.1.log)


## What survives from the missing entry scripts?

The two non-CG calls used a version of `side_noncg_test.py` for which only the source hash remains. The [earliest group tracks](../../investigations/polycomb/logs/side_nonCG_analyze_combined.log) and [pilot log](../../investigations/polycomb/logs/side_nonCG_analyze_pilot.log) include numerical results. [29s19](../29_sides/section_29s19_non_cg_on_each_side.R) recovers [all 21 printed rows](../verification/chromatin/history/check_noncg/early_values.tsv), including missing intervals and the unsupported WGBS CAC group, at the original precision. The [comparison](../logs/chromatin/check_29pr14.1.log) cannot establish equality of unprinted rows or unrounded earlier values.

For [four other interrupted calculations](../verification/chromatin/check_29pr15.R), the surviving inputs help distinguish different failure modes.

- [Landmarks](../verification/chromatin/history/check_stops/anchor_identity.tsv) retain source row positions before summit exclusion. The [first error](../../investigations/polycomb/logs/anchors.log) identifies a missing key. The step that lost it is unknown.
- [All twelve H3K36me3 columns](../verification/chromatin/history/check_stops/dba_labels.tsv) agree as character values. The [first equality check](../../investigations/polycomb/logs/k36me3_source.log) failed on a names attribute.
- The [earlier gene classification](../29_k36/section_29k07_gene_classification.R) reached 483 complete records before a subsequent interval check stopped at the [first of 438 wider intervals](../verification/chromatin/history/check_stops/wide_intervals.tsv). Both [recovery errors](../verification/chromatin/history/check_stops/residuals.tsv) were well within the original bounds.
- The [three training cohorts](../verification/chromatin/history/check_stops/representatives.tsv) reproduce the counts before the [weighting failure](../../investigations/polycomb/logs/gene_link_train.log). One [later regional adjustment](../verification/chromatin/history/check_stops/later_unsupported.tsv) among those cohorts was unsupported. The original term list was not preserved.

[Verification results](../logs/chromatin/check_29pr15.2.log) · [all missing program versions](tables/expanded/still_missing.tsv)
