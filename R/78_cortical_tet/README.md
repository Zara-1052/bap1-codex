# 78 · Do the same CpGs respond to Bap1 loss and cortical Tet1 perturbation?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/78_cortical_tet/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open the [held-out comparison](documented/transfer.pdf). Each row uses one perturbation to select low and high fifths of the training response. In each column we compare the same two groups in different mice or pools. A negative difference means the training order recurs. On the Bap1-selected row it recurs in Bap1, with little separation in the Tet1 comparisons.

| Adult Bap1 training, control matching | Tet1 HxD test | Tet1 KO test | Bap1 test |
| --- | ---: | ---: | ---: |
| Test half 1 | +0.06 | −0.16 | −1.87 |
| Test half 2 | −0.02 | −0.25 | −1.70 |

Units are percentage points of 5hmCG. The [individual samples and t intervals](documented/transfer_plot.tsv) matter. The Bap1 test in half 1 includes zero. The two splits exchange the training and test animals. They do not constitute two independent replications.

## From a deposited array to a shared target

[78a](section_78a_probe_measurements.R) reads the adult cortical GSE271375 series, eight mice each for WT, catalytic mutant HxD and knockout. The two assays per mouse have different meanings. bACE reports H, BS reports S, and M = S − H. This couples measurement errors in M and H. The [sample table](tables/samples.tsv) lists the deposited HxD labels and processed Hxd names. Compare [missing values](tables/beta_summary.tsv), [unmatched assay IDs · plain TSV](../reading/tables/78_cortical_tet/tables/unmatched_betas.tsv) and [unused manifest entries · plain TSV](../reading/tables/78_cortical_tet/tables/unmatched_manifest.tsv).

[78b](section_78b_map_CpGs.R) uses a full probe ID and a two-base mm10 CG interval. The [methods](../../investigations/tet_reference/cortex.md) specify a unique target **after** the autosome, CG and mapping-quality filters. The code calculated duplicates on the entire initial join. In [this list of affected targets · plain TSV](../reading/tables/78_cortical_tet/tables/changed_probes.tsv) the partner of `cg37123557_BC21` has mapping quality 8. Once it leaves the set, the other probe at chr1 position 78,433,669 is unique. [The two sets](tables/selection_counts.tsv) differ by 27 at this step, 21 after requiring all arrays and 17 after masks. The matched lab panels contain 178,687 probes historically and 178,704 under the written rule. Inspect [all decisions · EC2 preview](../index.html#file/78_cortical_tet/tables/probe_selection.tsv.gz) and [the 17 restored probes · plain TSV](../reading/tables/78_cortical_tet/tables/added_probes.tsv).

```r
source("78_cortical_tet/comparing_assays.R")
x <- array_probes("documented")
i <- match("cg37123557_BC21", x$Probe_ID)
x[i, c("chrom","start","end","type","WT1_BS","WT1_bACE","lib8_h")]
values <- assay_percentages(x)
values$WT_h[i, ]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/60_78_cortical_tet_README.log)

## Check identities before holding out mice

[78c](section_78c_scanner_fields.R) recovers [both channels](tables/scanner_records.tsv) from the original scanner archive using [version 3 byte offsets](scanner_records.R). [78d](section_78d_chip_identity.R) checks the residual pattern of each type II probe after centering first by probe and then by sample. Green divided by green + red + 1 is a first-order identity check. All quantitative comparisons use the deposited values.

- Of 24 raw profiles per treatment, 17 prefer their own number. High correlations support six renumberings within genotype. The two processed HxD6 profiles lack a high-correlation match. Compare [all correlations · plain TSV](../reading/tables/78_cortical_tet/documented/array_label_check.tsv), [the raw-to-processed choices](documented/raw_matches.tsv) and [the processed-to-raw decisions](documented/eligible_samples.tsv). No genotype labels were changed.
- The [first split](historical/first_chip_split.tsv) would put chip 206102340002 in both halves through HxD8 and KO1–4. Removing both HxD8 profiles along with HxD6 gives [44 retained profiles](documented/array_correspondence.tsv). Only two HxD mice remain in the second half. [WT and KO do not share a chip](tables/chip_counts.tsv), so the KO comparison cannot separate genotype from chip.

## Three questions and the correction

[78e](section_78e_region_means.R) compares means at all eligible probes and in 38 overlapping sets. Each probe counts once within a group. Its whole CG interval can overlap a region boundary. See [the estimates and sample values · plain TSV](../reading/tables/78_cortical_tet/documented/cortex_groups.tsv), [group sizes](documented/group_support.tsv) and [methods and degrees of freedom · plain TSV](../reading/tables/78_cortical_tet/documented/group_methods.tsv). The [early exports](historical/section_78e2_label_and_pooling.R) called two different groups `all`. Use `all_sites` for the whole array and `all` for eligible gene bodies. At P12 the final unselected comparison adjusts for sex. Switching from the arbitrary pairing changed [nine nominal intervals](historical/early_interval_changes.tsv), with unchanged effects. Keep this original model change separate from the new probe correction.

[78f](section_78f_odd_even.R) reproduces the original alternating split, including HxD6 and HxD8. It examines [all sites or long active genes · plain TSV](../reading/tables/78_cortical_tet/documented/cortex_transfer.tsv) and [baseline balance](documented/cortex_balance.tsv). The full adjustment groups S octiles as 3, 3 and 2. [78g](section_78g_chip_split.R) uses disjoint chips, distinct Bap1 batches and genuine thirds for S. It compares [all three matching rules](documented/array_heldout.tsv) and keeps [sample inclusion](documented/chip_samples.tsv), [boundary ties](documented/chip_edges.tsv) and [stratum sizes · plain TSV](../reading/tables/78_cortical_tet/documented/chip_strata.tsv). In [the selection objects · EC2 preview](../index.html#file/78_cortical_tet/documented/chip_selection.rds), a negative index marks the low fifth, positive the high fifth and zero the middle or an unused probe. Its absolute value gives order within that fifth.

[78h](section_78h_filter_consequences.R) checks every [membership change · plain TSV](../reading/tables/78_cortical_tet/tables/changed_members.tsv) and [contrast · plain TSV](../reading/tables/78_cortical_tet/tables/estimate_changes.tsv). Across 1,062 estimates no sign changes. The largest change in the 162 disjoint-chip tests is 0.0041 points. One earlier alternating test changes nominal interval status. For all probes with Bap1 training and testing, H-only matching and test fold 0, the upper bound moves from −0.0065 to +0.0034. See the [sensitivity summary](tables/inference_summary.tsv). [78i](section_78i_held_out_figure.R) draws the [historical](historical/transfer.pdf) and [documented](documented/transfer.pdf) panels. The control-matched Bap1 row has the same two-decimal interpretation under both.

## Execution

From `research/R` use 78a → b → c → d for chip identity. The first three use the [70a input inventory](../70_purkinje/section_70a_reference_files.R), mm10 masks and [01b lab measurements](../index.html#dir/01_measurements/sites) on EC2. Section d uses NumPy's single-precision reduction. The remaining work can run on a laptop from the saved inputs. Use b → e → f with [71c anchors](../71_purkinje_sites/section_71c_accessibility.R) and [72d genes](../72_tet_changes/section_72d_active_genes.R). Section g uses b and d. Section i needs g and section h compares both full sets. Only the audit needs e2. The [evidence](../verification/external/README.md#cortical-array) separates numerical fidelity, the assay design and the change of probe set.
