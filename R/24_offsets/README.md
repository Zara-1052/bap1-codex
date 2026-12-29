# 24p–ze · Which signals share a normalization scale?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/24_offsets/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

A scaling factor affects every region in a library. The numbers below are **log2 ratios of mean mutant to mean control integrated signal**. They describe the scale of the processed tracks. Inferring an amount of histone modification per nucleus would require an independent calibration.

Start with [the track-by-track table](tables/corrected/p99.tsv), the [47 group summaries](tables/corrected/summary_by_set.tsv) and [the within-date estimates](tables/offsets.tsv). Each row names the proposed run and its membership. Multiple memberships reuse the same physical tracks. For example, the adult GST files share a 99th percentile of 9.58 when all sixteen are pooled. CTCF instead agrees within each preparation pair. Eight inputs to the last H2AK119ub run already carry an earlier normalization, so its final step cannot explain the whole offset.

## How much do the early H2A.Z labels matter?

[The two possible antibody identities](../63_chromatin_identity/section_63p_antibody_profiles.R) motivate a separate sensitivity analysis. [The plot](figures/early_offsets.pdf) shows why reassigning already scaled tracks can give a different answer from rerunning normalization under the proposed assignment.

| Early assay | As filed | Exchange after scaling | Exchange before scaling | Exclude after scaling | Exclude before scaling |
|---|---:|---:|---:|---:|---:|
| H2A.Zac | +0.461 | −0.313 | −0.124 | −0.170 | −0.161 |
| H2A.Zub | −0.247 | +0.342 | +0.061 | −0.019 | −0.019 |

These are sensitivities. The [02d alternatives](../02_chromatin_signals/section_02d_early_Z_identity.R) preserve every filename and the observed replicate numbers. They do not infer donor pairings. Each leaves four controls. Exclusion leaves three mutants per mark. The H2A.Zac offset changes sign under both alternatives. H2A.Zub changes sign under exchange and approaches zero under exclusion. All immediate-input comparisons are within 0.029 log2 of zero.

1. [24za](section_24za_early_identity.R) compares the [recorded files](tables/identity/fixed_scale.tsv) after only the membership change. [All leave-one-out estimates](tables/identity/fixed_leave_one_out.tsv) expose influential libraries. The [unmasked consumer offsets](tables/identity/downstream_offsets.tsv) use the denominator in [24ac](../24_consumers/section_24ac_rescaling_factors.R).
2. [24zb](section_24zb_early_bins.R) retrieves the actual input height of each recorded 50 bp bin. Within a library, the number of zeros contributing to the percentile changes with the other libraries in the run. Follow [the added and removed bins](tables/identity/support.tsv) by chromosome.
3. [24zc](section_24zc_early_percentiles.R) calculates a new 99th percentile for each input. The first control supplies the target within each mark. Every height is divided by the factor, rounded to two decimals and stored at BigWig precision. This reproduces [all 842,808,672 recorded heights](../logs/chromatin/check_24za_zc.1.log) exactly under the original assignments. Inspect [per-library estimates](tables/identity/repeat_tracks.tsv) and [fixed versus recalibrated means](tables/identity/repeat_offsets.tsv). The controlled reconstruction validates this calculation without resolving which antibody the sample actually received.
4. [24zd](section_24zd_early_offsets_figure.R) redraws the [18 plotted measurements](tables/identity/figure.tsv). [The lookup](early_heights.R) converts individual 02b signal heights under each proposed assignment. Use it before computing a window mean. Every one of the [45,288 lookup keys](../logs/chromatin/check_24zd.1.log) has a unique output. This property was verified for these particular tracks.

## Recover one offset

From `research/R`, a Mac reader with data.table can open the [adult H3K27ac measurements](tables/measurements/adult_ac.tsv) and recover the mean across three dates.

```r
library(data.table)
source("24_offsets/set_offsets.R")
x <- read_panel("24_offsets/tables/measurements/adult_ac.tsv")
by_date <- x[which=="plotted", .(log2_change=depth_offset(T_read,condition)), by=batch]
print(by_date)
mean(by_date$log2_change)
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/07_24_offsets_README.log)

The result is +0.152. A pooled ratio of mean library totals gives +0.204 because the dates contain unequal numbers of libraries. For H2AK119ub in July 2024, [24y](section_24y_independent_offsets.R) instead contrasts two ways of aggregating within a date. The ratio of means is −0.1722 log2 and the mean of replicate-pair log ratios is −0.1695.

| Step | Scientific decision and output |
|---|---|
| [24p](section_24p_scale_groups.R) | Start from the [02a catalog](../02_chromatin_signals/section_02a_tracks.R) and [20a identities](../20_fragments/section_20a_libraries.R). Inspect [220 tracks](tables/sets.tsv), [26 alternative assignments](tables/sets_joint.tsv), [18 proxies](tables/sets_proxy.tsv) and [omissions](tables/skipped.tsv). The 260522 panel retains its [independent quality concerns](../28_prc2/README.md). |
| [24q](section_24q_mask.R) | Count accessible bases in the actual reference. The primary denominator includes 50 bp bins with ≥25 non-N bases in the lab FASTA. The alternative 22a classifier also excludes assembly gaps. The inclusive lab mask removes [157 extra bins](tables/mask_counts.tsv) against a half-open interpretation. |
| [24r](section_24r_audit_tracks.R) | Build the nonzero union across a proposed run on autosomes and chrX, then exclude the manual mask. [Height frequencies](height_distributions.R) recover the two neighboring order statistics of the type-7 percentile exactly. Only the autosomes enter totals. |
| [24s](section_24s_exact_copies.R) and [24t](section_24t_signal_signatures.R) | Compare [physical copies](tables/md5_copies.tsv), [chr19 value spacing](tables/signatures.tsv) and [118 proxy matches](tables/proxy_identity.tsv). Matching means alone cannot establish byte identity. |
| [24u](section_24u_read_depth.R) | Compare [five actual BAMs](tables/depth_check.tsv) to the input track after accounting for later proper-pair filtering. Each mapped read counts once per touched 50 bp bin even when its alignment is split. |
| [24v](section_24v_run_offsets.R) and [24w](section_24w_offset_evidence.R) | Compare [input and plotted levels](tables/offsets.tsv), the [estimated run membership](tables/rule_diagnostics.tsv) and the [proxy averages](tables/proxy_totals.tsv). Preserve control-only sets with missing effects. |
| [24x](section_24x_independent_totals.R) and [24y](section_24y_independent_offsets.R) | Recount independently using the [02b grids](../02_chromatin_signals/section_02b_signal_grid.R) and hard-mask runs. See [per-library values](tables/independent/per_library.tsv) and [140 effects](tables/independent/offsets_verify.tsv). |

## Historical details

- [24z](section_24z_historical_membership.R) is historical only. The original H3K27me3 numbered labels reversed the two single-pair dates. The [corrected registration](tables/historical/registration_effects.tsv) shifts each by 0.220 log2 in opposite directions while leaving the mean unchanged. The preliminary <1% spread rule also called the two H3K27me3 proxy percentiles identical. Their values are 26.95 and 27.16. [The revised test](tables/rule_diagnostics.tsv) requires agreement at two decimals.
- [24ze](section_24ze_proxy_correlation.R) separates the two candidate rankings for the H3K27me3 control proxy. The [original report](../../reviews/opus_audit/offset_marks/README.md) stated that correlations were at most 0.82. That holds for the two best candidates by ratio consistency. Among all [eight comparisons](tables/corrected/proxy_rankings.tsv), two exceed 0.82, with a maximum of 0.859235 for plotting control 3. Even the best ratio agrees within 1% in fewer than 9% of eligible bins. No source identity is established. The correction changes only the [historical annotation](tables/summary_by_set.tsv). All numerical results and downstream assignments are unchanged.
- [29 paths](../verification/chromatin/24s_moved.tsv) in the original BigWig inventory moved under `dev`. All old names and sizes match after relocation. Twelve had recorded MD5s and all twelve match. The other seventeen had no checksum in that audit. The [36 added paths](../verification/chromatin/24s_added.tsv) include 34 new candidate pairs that match registered files and the [two IgG copies](../26_igg/README.md).

## Running and checking

Use the ordinary Rscript command in each header. The heavy sections 24p–u, 24x and 24zb require EC2 data and [the documented environments](../documentation/execution.md). Set `BAP1_BINS` to the 02b grid location. [22a](../22_ubiquitin/section_22a_domains.R) supplies the 24q mask check. [24a](../24_scale/section_24a_depth.R) supplies the original single-precision branch. For a changed run, select only its membership with `BAP1_OFFSET_GROUPS=adult_gst_250917,gst_adult_all16` in 24r. Repeat 24v, 24w and 24ze after updating any individual set. The fixed-label and recalibration sensitivities have separate inputs and require no changes to the registered tracks.

The [registration and mask checks](../logs/chromatin/check_24pq.1.log), [450 track-layer measurements](../logs/chromatin/check_24r.1.log), [copy checks](../logs/chromatin/check_24s.3.log), [signature tests](../logs/chromatin/check_24t.1.log), [read-depth replay](../logs/chromatin/check_24u.1.log), [summaries and annotation check](../logs/chromatin/check_24vw.3.log), [independent totals](../logs/chromatin/check_24xy.1.log) and [earlier versions](../logs/chromatin/check_24z.1.log) compare keys and values against their corresponding original outputs. The two H3K27me3 dates also enter [the downstream review](../24_consumers/README.md), whose autosomal denominator differs slightly from the readable-bin denominator here.

