# Earlier H2AK119ub comparisons

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/22_ubiquitin/EARLY.md) · Run code on EC2. Laptop instructions assume the complete dataset.

For the closing results use [22k–l and 22p–r](README.md). These optional analyses recover earlier versions where the comparison itself changed. The [source versions](../verification/chromatin/history/programs.tsv) connect each restored data release to the earlier code.

## How much distance matching was possible with a single remote group?

The original distance analysis at `35ef0c8c` placed **87.4% of H3K27me3-only territory** in one group beyond 50 kb from a control H3K27ac peak, alongside 74.6% of quiet bins. Compare [the six classes](tables/historical/nine_bands/matched_territory_by_distance.tsv). Matching inside this broad group allows domains and their quiet comparators to have different distributions of the longer distances.

1. [22s](section_22s_distance_codes.R) starts with the control peak BED and every 50 bp bin, assigning touching and right-closed flanking intervals. Trace code 262 in the [cell key · plain TSV](../reading/tables/22_ubiquitin/tables/historical/nine_bands/code_key.tsv). Four current codes collapse to one original H3K27me3-only cell. Each library is kept separate when adding counts, before dividing by readable fragments or taking logarithms.
2. [22t](section_22t_first_matching.R) scales quiet counts by domain bins divided by quiet bins at each common distance. [Weights](tables/historical/nine_bands/matched_weights.tsv), [unrepresented territory](tables/historical/nine_bands/matched_notes.tsv) and [date estimates](tables/historical/nine_bands/matched_date_effects.tsv) show what entered each contrast. The early remapping check kept MAPQ ≥30. The later one also examined MAPQ ≥1.
3. [22u](section_22u_first_figures.R) redraws the [distance profile](figures/historical/nine_bands/distance_profile.pdf), [twelve settings](figures/historical/nine_bands/me3_minus_quiet_sensitivity.pdf) and [RNA tiers](figures/historical/nine_bands/expression_tiers.pdf) using the [profile](tables/historical/nine_bands/plot_distance.tsv), [filter](tables/historical/nine_bands/plot_filters.tsv) and [expression](tables/historical/nine_bands/plot_expression.tsv) tables. The earlier restricted profile retained active bins and flanks. In [22p](section_22p_sensitivity_figures.R) the restriction instead uses quiet bins outside all tested H2AK119ub peaks.

[Changing only the distance subdivision](tables/historical/nine_bands/distance_changes.tsv) changed the domain-minus-quiet mean from +0.0310 to +0.0322 log₂ when matching distance and from +0.0300 to +0.0267 when matching distance and genic status. No corresponding date reversed sign. In quiet gene bodies the high-minus-low RNA contrast adjusted for distance changed from +0.0303 to +0.0480 for normalized counts and from +0.0286 to +0.0464 for TPM. Both switched sign on [14 May 2025](tables/historical/nine_bands/distance_changes_by_date.tsv) from slightly negative to slightly positive.

## Which comparisons appeared in the main figure?

[22v](section_22v_early_main.R) keeps the [scale and distance measurements](../index.html#dir/22_ubiquitin/tables/main_figure) fixed through these drafts.

| Version | What was plotted |
|---|---|
| [First](figures/historical/main_drafts/first.pdf), `00021e35` | The [earliest image](../verification/chromatin/history/first_main/ub_composition_main.png) gives +0.08 to +0.16 for a ±250 kb comparison and describes the central point as a mean. The [script filled in +0.12](../verification/chromatin/history/edits/efdc8676cb.diff) directly. It also supplied the two rounded ESC values and reused the H3K27ac controls for ranking. |
| [Isolated correction](figures/historical/main_drafts/mean_corrected.pdf) | The [independent report](../../reviews/opus_audit/code_delegates_1/logs/c1_specific_aggregate.log) and [28h](../28_specificity/section_28h_selection_dates.R) identify 14,303 H3K27me3 domains with sufficient local support. The [four date values](tables/historical/main_drafts/local_dates.tsv) average +0.108379 log₂, or **+0.11** at the original precision. The figure's mean was high by 0.011621. The endpoints round as plotted. Every date remains positive. The separate mask correction in 28h gives +0.108376. See [all three statistics](tables/historical/main_drafts/local_mean_correction.tsv). |
| [Second](figures/historical/main_drafts/second.pdf), `93f0b33a` | The [revised image](../verification/chromatin/history/second_main/ub_composition_main.png) uses a [signal-fraction comparison](../25_assays/section_25g_excess.R) of −0.5727 with a range of −0.8285 to −0.4728. This tests quiet DNA as the background component. The [change in activity ranking and readout](tables/historical/main_drafts/activity.tsv) keeps H3K27ac controls separate. [ESC points](tables/historical/main_drafts/esc_pair_values.tsv) now use the unrounded source. |
| [After the audit](figures/ub_composition_main.pdf) | Neither of these [two optional rows](tables/historical/main_drafts/changed_row.tsv) enters the closing version. The separate change in the density range is covered in [22r](section_22r_composition_figure.R). |

The two questions about quiet DNA have different denominators. A rise relative to nearby quiet chromatin can coexist with a decrease after assuming all quiet signal estimates background. The ±250 kb contrast includes all eligible H3K27me3 domains, whereas the primary class contrasts focus on regions outside control activity.

## Reproduction and limits

From `research/R` use the header commands for 22s–u in order after [22a–d and 22j–l](README.md). Only 22s needs the EC2 control BED. Start directly at 22t on a Mac with the saved 22s tables, data.table and R.utils. The figures use ggplot2, Cairo and patchwork. Run 22v after 22r, [25h](../25_assays/section_25h_pair_table.R) and [28h](../28_specificity/section_28h_selection_dates.R). It uses their saved tables.

The [original file recovery](../verification/chromatin/history_records.py) read the historical blobs without executing their code. [Checks for 22s–t](../verification/chromatin/check_22st.R) recover [24 original tables](../verification/chromatin/history/check_nine/all_tables.tsv), 24,186 rows and every logged per-chromosome frequency and library tally. The missing original nine-band count files limit direct checks of the 236,301 cells. Each came from summing verified 22j counts after proving the bin conversion on every autosome. The same 20,000 seeded probes recover the earlier labels from coordinates. No old probe file survives to confirm all 20,000 original draws. [Results](../logs/chromatin/check_22st.1.log)

[The plot check](../verification/chromatin/check_22uv.R) compares all 234 dated values in the three older figures, their means and displayed labels. It also verifies the [14 version-specific inputs](../verification/chromatin/history/check_plots/main_inputs.tsv), both [activity curves](tables/historical/main_drafts/activity.tsv), [comparator dates](tables/historical/main_drafts/domain_dates.tsv) and [ranges](tables/historical/main_drafts/matched.tsv). [Results](../logs/chromatin/check_22uv.1.log)

[22s console](../logs/chromatin/22s.1.log) · [22t](../logs/chromatin/22t.2.log) · [22u](../logs/chromatin/22u.2.log) · [22v](../logs/chromatin/22v.1.log) · [28h comparison](../logs/chromatin/check_28hij.1.log)
