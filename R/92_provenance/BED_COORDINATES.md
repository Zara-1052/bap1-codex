# 92o · Which full-width coordinates should a downstream analysis use?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/92_provenance/BED_COORDINATES.md) · Run code on EC2. Laptop instructions assume the complete dataset.

**For the adult H2AK119ub overlay use [these corrected intervals · EC2 preview](../index.html#file/92_provenance/tables/overlay/intervals.bed.gz).** They agree with the [converted paper BED4](../../paper/fullpeaks/adult_H2AK119ub.bed.gz). The correction leaves the primary class shifts unchanged. It affects a small number of decisions when fitting genetic contrasts at individual sites. [Comparison evidence](../verification/contacts/92_coordinates.md).

## Start from the spreadsheet

[92o1](section_92o1_overlay_members.R) compares the first three fields of each reported peak file with `Peak_Chr`, `Peak_Start` and `Peak_End`. The adjacent 401 bp annotation in the workbook describes a summit. The inclusive width of the actual test is `Peak_End − Peak_Start + 1`. All 40,852 autosomal rows of the three adult BEDs match those **inclusive** coordinates as written. Using the start as a conventional BED start drops the first base. Subtract one from this field alone. Apply this rule only to the files identified by [the coordinate check · EC2 preview](../index.html#file/92_provenance/tables/overlay/full_peak_keys.tsv.gz). The rule must not be applied to the already converted files.

Keep the released populations distinct. [The three classes](tables/overlay/overlay_check.tsv) come from FDR below 0.05 and the sign of mutant versus control, with non-significant tests classified as invariant. [The unmatched rows](tables/overlay/unmatched.tsv) include 17 additional autosomal laboratory tests absent from the workbook, five significant. Those enter a different comparison in [31a](../31_panels/section_31a_peak_sets.R). None was added to the overlay.

[92o2](section_92o2_tested_universe.R) asks whether the original adult genotype run can be reconstructed from the laboratory sheets. The [six-per-genotype sheet](tables/overlay/sheets.tsv) names peaks but its twelve BAM paths are absent. Two additional normalized-count files identified in [the directory survey](tables/overlay/normalized_candidates.tsv) compare control ages. A two-library minimum applied across the twelve sets gives 41,337 intervals, close to the 41,371 autosomal and X [exported tests](tables/overlay/library_rules.tsv), but just 872 match both boundaries within one base.

The [original summary](../../reviews/opus_audit/upstream/README.md) identified `K119ub_consensus.bed` as the closest Epi file. Its base Jaccard is 0.787592. The [v3 file](tables/overlay/nearest_sources.tsv) narrowly leads at 0.787652, with more near matches but no exact matches. No proposed source reproduces the tests. Compare the [coordinate decisions · EC2 preview](../index.html#file/92_provenance/tables/overlay/test_memberships.tsv.gz) before using row counts to infer identity.

## Which bins and measurements move?

[92o3](section_92o3_overlay_coordinates.R) repeats the priority rule from [22a](../22_ubiquitin/section_22a_domains.R). A correction can reach a new 50 bp bin when the printed start is a multiple of 50. Of 49,254,916 nominal autosomal bins, **807 change** and 254 of those are readable. [All changes · plain TSV](../reading/tables/92_provenance/tables/overlay/shifted_bins.tsv) are from no overlay to gain (342), loss (108) or invariant (357). Control classes and active elements stay fixed. Splitting and joining adjacent intervals reduces [the number of segments · EC2 preview](../index.html#file/92_provenance/tables/overlay/segments.rds) from 2,707,764 to 2,707,686. Segment numbers from the two runs therefore cannot be used as a crosswalk.

- [92o3b](section_92o3b_overlay_counts.R) recalculates [class, overlay and segment measurements](../index.html#dir/92_provenance/tables/overlay/counts) for 77 libraries, plus the six paired whole-reference remappings. The early positive-TLEN records remain a separate input to [the 23 comparisons](../23_peak_coordinates/section_23co02_active_territory.R).
- [92o3c](section_92o3c_assay_inputs.R) changes only the overlay bits of [the Hox masks](../index.html#dir/92_provenance/tables/overlay/assays/masks) and rebuilds [the 25d table · EC2 preview](../index.html#file/92_provenance/tables/overlay/assays/all_counts.rds). Readable depth and all primary counts are invariant. [92o3d](section_92o3d_midpoint_ties.R) tests the separate choice between the two central bases of even-length fragments. Inspect the [observed boundary ties · plain TSV](../reading/tables/92_provenance/tables/overlay/midpoint_examples.tsv).
- [92o4](section_92o4_overlay_effects.R) compares like denominators. Across the 77 primary MAPQ-30, endpoint-unique counts, 6,805 fragments move into overlays, 6,033 on readable bins. The [largest readable change](tables/overlay/consequences/library_effects.tsv) per million is 7.52 for the H3K4me3 Ctrl4 invariant category. The largest absolute adult H2AK119ub [date effect change](tables/overlay/consequences/adult_date_effects.tsv) is 0.000015 log₂ units. [Exact rather than binned overlap](tables/overlay/consequences/geometric_effects.tsv) changes the size slightly.
- [92o5](section_92o5_reports.R) compares [model estimates and plotted points](tables/overlay/consequences/reports_summary.tsv). None of 138 intervals crosses zero. None of 1,551 [enrichment decisions](tables/overlay/consequences/enrichment_flags.tsv) or 52 [historical statements](tables/overlay/consequences/report_rows.tsv) changes. One direct processing comparison starts from a small two-million-spot prefix. The public read subset is absent, so its [corrected overlay contrasts](tables/overlay/assays/routes/route_parity_effects.tsv) remain missing. Its laboratory subset was remeasured.

## Why do the fixed-site calls change?

[92o6](section_92o6_filter_consequences.R) follows the 91 filter experiment through the same correction. [The resulting calls](tables/overlay/consequences/filter_calls.tsv) are a **public-library emulation**. The laboratory labels remain the reported ones. Every tested fragment overlapping two sites is discarded from both counts. Extending a peak leftward can therefore remove a count at a neighboring site. All seven filters use their original library depths.

At MAPQ 15 without duplicate collapse, 1,241 of the 40,852 autosomal peaks have a changed count. Six enter and three leave the FDR set, changing 21,006 calls to 21,009. Over all seven filters, [56 decisions change at 41 distinct sites](tables/overlay/consequences/filter_decision_changes.tsv), with no shared significant effect reversing sign. Ten decisions move at unchanged local counts after refitting dispersion trends and adjusting probabilities.

```r
library(data.table)
p <- "92_provenance/tables/overlay/consequences"
d <- fread(file.path(p, "filter_decision_changes.tsv"))
d[setting == "Q15" & chrom == "chr12", .(start, end, changed_libraries, q_old, q_new)]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/74_92_provenance_BED_COORDINATES.log)

The site with printed coordinates chr12 85,867,634–85,870,781 has no count change. Its adjusted probability moves from 0.050028 to 0.049999. Compare the [per-library changes](tables/overlay/consequences/filter_sample_counts.tsv) and [all site estimates · EC2 preview](../index.html#file/92_provenance/tables/overlay/consequences/filter_sites.tsv.gz).

## Redraw or regenerate

The resulting [ubiquitin figure](figures/ubiquitin/ub_composition_main.pdf), [distance sensitivity](figures/ubiquitin/distance_profile.pdf), [expression sensitivity](figures/ubiquitin/expression_tiers.pdf), [read and distance choices](figures/ubiquitin/me3_minus_quiet_sensitivity.pdf), [class comparison](figures/assays/class_shares.pdf) and [Polycomb plot](figures/assays/polycomb_classes.pdf) have their own [main-panel data](../index.html#dir/92_provenance/tables/overlay/main_figure), [sensitivity data](../index.html#dir/92_provenance/tables/overlay/sensitivity) and [assay plot data](../index.html#dir/92_provenance/tables/overlay/assays/plots). The [earlier figure variants](../index.html#dir/92_provenance/figures/assays/historical) keep their other historical assumptions while applying the coordinate change. Compare the [earlier density comparison](figures/ubiquitin/historical/ub_composition_main.pdf) separately.

For a local read, use the supplied tables and run 92o4–o6 with R and data.table. For a full EC2 rerun, start at `research/R` in the [recorded software environments](../documentation/execution.md). Run the plain Rscript commands in the headers of 92o1–o3d with the same 91b mate files as 92a. For the recalculated 22, 25 and 91 chapters select the alternative explicitly, either before each Rscript command or before sourcing any sections in an interactive session.

```r
Sys.setenv(BAP1_PEAK_START = "workbook")
source("22_ubiquitin/section_22e_shares.R")
source("25_assays/section_25f_share_changes.R")
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/74_92_provenance_BED_COORDINATES.log)

| Question | Next sections in execution order |
| --- | --- |
| Domain shares, uncertainty and figures | [22e](../22_ubiquitin/section_22e_shares.R), [22j](../22_ubiquitin/section_22j_sensitivity.R), [22k](../22_ubiquitin/section_22k_expression_distance.R), [22l](../22_ubiquitin/section_22l_matching.R), [22n](../22_ubiquitin/section_22n_exact_boundaries.R), [22o](../22_ubiquitin/section_22o_boundaries_compared.R), [22p](../22_ubiquitin/section_22p_sensitivity_figures.R), [22q](../22_ubiquitin/section_22q_outcome_filter.R), [22r](../22_ubiquitin/section_22r_composition_figure.R). For 22r supply the corrected [density comparison](../23_peak_coordinates/tables/24_scale/heldout/summary.tsv). |
| Other assays and control definitions | [25e1–e2, 25f–h, 25i1–i3, 25k–p, 25r–s, 25u](../25_assays/README.md). Use 20b paired data via `BAP1_PAIR_DIR` for 25i1. The original 25a Hox counts, 25q region selections and 25t revision tables are unchanged dependencies. |
| Filter experiment | [91c](../91_alignment/section_91c_fragment_filters.R), [91d](../91_alignment/section_91d_class_changes.R), [91e](../91_alignment/section_91e_megabases.R), [91f](../91_alignment/section_91f_site_filters.R), [91i](../91_alignment/section_91i_fixed_models.R) in DiffBind R, [91j](../91_alignment/section_91j_call_changes.R). Seven changed fits and the 35 unaffected original fits enter comparison. |
| Consequences | [92o4](section_92o4_overlay_effects.R), [92o5](section_92o5_reports.R), [92o6](section_92o6_filter_consequences.R). |

Use `Sys.unsetenv("BAP1_PEAK_START")` in R or `unset BAP1_PEAK_START` in the shell to return to the as-read release. [Path definitions](overlay_paths.R) separate the results. Chapter 23 also traces the [active regions](../23_peak_coordinates/section_23co03_active_effects.R), [scale correction](../23_peak_coordinates/section_23co04_scale_overlay.R) and [antibody gate](../23_peak_coordinates/section_23co05_antibody_gate.R).
