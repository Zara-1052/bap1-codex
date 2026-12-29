# 50  Why does a methylation control track genotype?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/50_assay_controls/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Look at [the same pUC19 positions under two chemistries](figures/spike_in.pdf). In evoC this control should be unmethylated. EM-seq expects CpG methylation. The short interval highlighted in orange contributes apparent excess modification in the first assay and loss of protection in the second.

**Thirty-three mutant evoC alignments account for 61 of 87 apparent 5mCG calls.** Removing those reads leaves 26 calls among 79,102 measured mutant CG bases and 25 among 79,393 controls. The reads share boundaries and the clipped bases recur in four mutant pools. Their source remains unresolved. Both ends can contribute to the sequence check, while each read contributes once to the read count.

## Follow the measurements

1. [50a](section_50a_control_calls.R) maps both strands of the 173 reference CpGs. Inspect [counts · plain TSV](../reading/tables/50_assay_controls/tables/puc19_cg.tsv) and [release totals](tables/vendor_sums.tsv). Separate the four earlier libraries in each previous run from the eight in the current release.
2. [50b](section_50b_junction_reads.R) reads the BAMs in order and [decodes modification tags](read_calls.R). For a reverse read, it counts the stored G bases from the right. Each [recounted strand total · plain TSV](../reading/tables/50_assay_controls/tables/recounted_cg.tsv) must agree with the BEDs. Inspect [alignment counts · EC2 preview](../index.html#file/50_assay_controls/tables/puc19_reads.tsv.gz) and [sequence agreement by length](tables/clip_hashes.tsv). The project stores digests of the adjacent sequence. Raw read sequences stay at the source.
3. [50c](section_50c_exclusions.R) changes the control x-value for each pool, holding the measured autosomal non-CG response fixed. Compare [seven exclusions](tables/puc19_samples.tsv), [regression points](tables/regression_values.tsv), [the fits including every single-library omission](tables/regression.tsv) and [their figure](figures/regression_check.pdf). For CHG, the implied genotype gap drops from +0.0323 to +0.00076 points, with +0.0315 observed. R² goes from 0.709 to 0.015 for CHG and from 0.492 to 0.033 for CHH. A contaminated CpG control cannot certify genomic non-CG measurements.
4. [50d](section_50d_opposite_control.R) reconstructs the unique integer methylation count consistent with each [two-decimal EM-seq percentage · plain TSV](../reading/tables/50_assay_controls/tables/em_control_calls.tsv). The mutant-minus-control difference is −13.28 points across all strand positions. Removing bases 237–308 leaves one partner of the CpG beginning at 236. Removing [all eight touching dyads](tables/em_mask_summary.tsv) instead gives −0.82 [−1.71, +0.07] points. Adding 10 bp on each side gives −0.22 [−0.81, +0.36]. The extra margin was chosen after inspection. [Coverage relative to other controls](tables/em_coverage_excess.tsv) is 3.16–6.38 times expectation at the seven contained pairs in mutant libraries. This check has no read-level linkage information.
5. [50f](section_50f_control_figures.R) draws both figures from [strand, alignment and pool summaries · EC2 preview](../index.html#file/50_assay_controls/tables/spike_plot.rds) and [regression data · EC2 preview](../index.html#file/50_assay_controls/tables/regression_plot.rds). Its cross-assay check uses the supplied [non-CG study junction summary](../../investigations/noncg/results/puc19_summary.tsv). Compare [47u](../47_progression/section_47u_control_rates.R) for an explicit sensitivity to transferring these rates to tissue.

## Historical comparison

[50e](historical/section_50e_atlas_comparison.R) reproduces [the old fit](historical/conversion_confound.pdf), all [274 atlas subclass ranks](historical/atlas_ranking.tsv), and the [historical floor subtraction](historical/atlas_floor.tsv). The atlas measurement covers mCH, whereas the subtraction in evoC uses CHH. The [original keyword screen](historical/atlas_historical.tsv) also matched the trailing “CB” in “SI-MA-ACB Ebf1 Bnc2 Gaba”. None of those 142 cells has CB as its major region. Requiring the [CB token](historical/atlas_exact_token.tsv) removes that one row. A separate [CBX sensitivity](historical/atlas_include_cbx.tsv) includes three more subclasses. The global ordering, the exact 3,729-cell granule lookup, the regression and all figure coordinates stay fixed. The historical screen is a label search and cannot establish anatomical membership.

Run 50a–d then 50f from `research/R`. Only 50a–b, 50d and the historical 50e need EC2 source files. See [library and file digests](tables/inputs.tsv), [EM inputs](tables/em_inputs.tsv), [the original assay record](../../investigations/assay_qc/README.md) and [verification evidence](../verification/external/README.md). Use `BAP1_EM_META` and `BAP1_JUNCTION_SUMMARY` for a separately regenerated non-CG input pair. `BAP1_CONTROL_TABLES` selects the EM and plotting-data folder and `BAP1_CONTROL_FIGURES` selects the figure destination.

## Rerun with the regenerated inputs

The [connected EM and figure calculation](../index.html#dir/50_assay_controls/connected) uses [66 library metadata](../66_noncg/tables/deep_meta.tsv) and [independently recounted junctions](../66_noncg/tables/puc19_summary.tsv). Every saved data table and both full-precision plot objects have [the same file digests](../verification/external/50_connected.sha256) as with the original inputs. [Library counts](../verification/contacts/66a1.tsv) and [junction evidence](../verification/contacts/66p12.tsv) record the earlier stages. The 12 ATAC libraries were rescanned. The eight H3K27ac FASTQ pairs were removed and only their candidate pairs and initial scan counts were available. The downstream comparison is conditional on that earlier search.

```bash
export BAP1_EM_META=66_noncg/tables/deep_meta.tsv
export BAP1_JUNCTION_SUMMARY=66_noncg/tables/puc19_summary.tsv
export BAP1_CONTROL_TABLES=50_assay_controls/connected/tables
export BAP1_CONTROL_FIGURES=50_assay_controls/connected/figures
Rscript 50_assay_controls/section_50d_opposite_control.R
Rscript 50_assay_controls/section_50f_control_figures.R
```
