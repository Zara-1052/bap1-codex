# 29sp · Can H3K36me3 coverage be interpreted independently of H3K27me3?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_specificity/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[29sp05](section_29sp05_reference_component.R) is an entry point for the [three-mark comparison](../29_residue/README.md). It uses the upper and lower tenths of P21 H3K27me3 among 1,477 RNA-poor, gene-free windows. The [empirical scale](tables/specificity_empirical.tsv) compares each adult K36 track with H3K27me3 in the corresponding genotype. A high-over-high ratio allows the entire high-reference signal to be attributed to a hypothetical component. This scenario cannot establish a cross-reactive fraction.

1. [29sp01](section_29sp01_reference_windows.R) uses both the coding subset and every annotated gene when testing isolation. [Ten body segments and four anchor windows · EC2 preview](../index.html#file/29_specificity/tables/measurement_windows.tsv.gz) follow the direction of transcription. The original RNA check samples start, center and last base in 25 kb bins. [Inspecting all overlapping bins · plain TSV](../reading/tables/29_specificity/tables/all_bin_sensitivity.tsv) changes 445 maxima and removes five genes from the putative quiet group. The primary results retain the original test.
2. [29sp02](section_29sp02_lab_coverage.R) measures 76 laboratory signals by exact base overlap with each interval. [29sp03](section_29sp03_common_positions.R) instead places [the reference positions · EC2 preview](../index.html#file/29_specificity/tables/common_positions.tsv.gz) onto four consecutive 1 kb tiles and re-evaluates eligibility. The [TRAP measurements](../29_gene_timing/section_29gt01_normal_transcripts.R) select 124 of 135 candidate genes at both positions.
3. [29sp04](section_29sp04_common_profiles.R) combines [original and laboratory data · EC2 preview](../index.html#file/29_specificity/tables/public_windows.rds) with [the additional profiles · EC2 preview](../index.html#file/29_specificity/tables/laas_windows.rds). It uses [29f02](../29_reference/section_29f02_chip_tiles.R) measurements, including retained tiles where the original BigWigs are absent.

All commands run from the project root. The second step requires EC2 and the rebuilt `BAP1_BINS` directory from 02b. It ran with five workers. Step four uses the retained 1 kb profiles. Other steps can start from transferred tables and RDS files. [The first check](../verification/chromatin/check_29sp01_05.R) compared [4,031,496 unrounded heights, 1,524,408 rounded-window heights and all 44 calibration rows](../logs/chromatin/check_29sp01_05.1.log). In the first translation attempt the coding-only annotation omitted noncoding neighbors. The corrected eligibility calculation and coverage rerun use [03a all genes · EC2 preview](../index.html#file/03_regions/tables/all_genes.tsv.gz). The separate Laas comparisons and specificity sensitivities are detailed below.

## Is the signal confined to transcribed regions?

Start with [the comparison figure](figures/specificity.pdf). The reference consists of the same 124 gene bodies across assays. The laboratory CUT&RUN signal in 200 RNA-poor, H3K27me3-rich windows averages 1.39 times that reference among controls. In P21 and P7 ChIP the ratios are 0.39 and 0.25. These data compare different tissues or cell preparations, ages, assay protocols and antibodies. A discrepancy alone cannot identify its cause. The [original discussion](../../investigations/polycomb/specificity.md) explains why the comparison arose.

| Comparison | Follow the calculation |
| --- | --- |
| From the gene start to the last tenth | [29sp06](section_29sp06_gene_body_controls.R) keeps each laboratory track separate across [14 positions](tables/specificity_profiles.tsv). Check the [48 library-specific expression associations](tables/specificity_gene_checks.tsv). Requiring every 25 kb RNA bin to be empty in the missing-expression group reduces it from 156 to 151. The largest [mean change](tables/gene_quiet_sensitivity.tsv) across those profiles is +0.182 in RING1B control 2. |
| Within historical H3K27me3 windows | [29sp07](section_29sp07_rna_poor_regions.R) asks how [correlations](tables/specificity_quiet_corr.tsv) depend on the restriction, then ranks by two H3K27me3 libraries and measures [the other two](tables/specificity_quiet_gradient.tsv). [29sp08](section_29sp08_reference_bounds.R) estimates [two illustrative components · plain TSV](../reading/tables/29_specificity/tables/specificity_admixture.tsv) outside all overlapping 4,001 bp active windows. A severe subtraction reverses the mean apparent change among the 17 sites with both acquisition and reproducible RING1B support. |
| Public and laboratory assays at identical 4 kb windows | [29sp09](section_29sp09_compare_assays.R) defines [the 200 sites · EC2 preview](../index.html#file/29_specificity/tables/laas_all_regions.tsv.gz) using the upper H3K27me3 quartile in the first two control tracks and the first two P21 IPs. [29sp10](section_29sp10_quiet_ratios.R) averages [individual ratios · plain TSV](../reading/tables/29_specificity/tables/laas_all_libraries.tsv), with [whole-chromosome intervals · plain TSV](../reading/tables/29_specificity/tables/laas_all_ratios.tsv) and a [paired input comparison · plain TSV](../reading/tables/29_specificity/tables/laas_all_control.tsv). The P21-only, both-age K36me3 and all-mark source versions have separate tables. |
| Direct RNA and peak support | [29sp11](section_29sp11_quiet_rna_reads.R) starts with [29z08 RNA identities](../29_contacts/section_29z08_rna_sources.R) and checks [read names with aligned bases · EC2 preview](../index.html#file/29_specificity/tables/quiet_rna_counts.tsv.gz) in all 14 adult STAR alignments. Of 200, only 173 windows have no aligned RNA under the broadest criterion. [29sp12](section_29sp12_native_peak_support.R) links [native peak evidence · EC2 preview](../index.html#file/29_specificity/tables/specificity_strict_regions.tsv.gz) and [29sp13](section_29sp13_stricter_controls.R) recalculates [three RNA restrictions · plain TSV](../reading/tables/29_specificity/tables/specificity_strict_ratios.tsv). Pooling the control tracks before dividing yields 1.357 under the strictest rule. [29v27–28](../29_visibility/README.md) separately match for visibility and sequence. |

## What changes if the K36 ranking changes?

[29sp14](section_29sp14_rerank_after_subtraction.R) evaluates the [assumed component](tables/specificity_components.tsv) before recomputing upper and lower quarters. The score is signed log2(1 + absolute residual), preserving negative values. Under the 30% assumption, the [held H3K27me3 effects](tables/specificity_rank.tsv) for H3K36me3 ranking approach zero in both splits. Those based on H3K36me2 remain negative. The H3K36me2 comparison here uses five historically primary pairs. [29sp15](section_29sp15_uniform_component.R) uses separate [held libraries · plain TSV](../reading/tables/29_specificity/tables/specificity_holdout_bounds.tsv) to test whether a single scale transfers across sites. The 30% assumption is exploratory.

[29sp16](section_29sp16_normal_ranks.R) calculates [within-age ranks and changes · EC2 preview](../index.html#file/29_specificity/tables/normal_ranks.tsv.gz), keeping panel ranks fixed during [chromosome omissions · plain TSV](../reading/tables/29_specificity/tables/normal_omissions.tsv). [29sp17](section_29sp17_public_prediction.R) compares [23 models](tables/laas_models.tsv) on exactly the same sites. Adding public profiles to the earlier two-response model moves held H3K27me3 Q² from 0.555 to 0.567. The shared public ranking scale uses the eligible set, including held chromosomes. The original investigators had already seen the assay outcomes. [The early antibody alternatives](tables/laas_alternative_antibodies.tsv) leave the public measurements fixed.

[29sp18](section_29sp18_assay_figure_data.R) prepares [the two-split curves](tables/specificity_plot_curves.tsv), [ratios](tables/plotted_means.tsv), [individual points](tables/plotted_libraries.tsv) and [gradients](tables/plotted_gradients.tsv). [29sp19](section_29sp19_assay_figure.R) can redraw the figure from those four files alone.

## Verification

Sections 11–12 require the EC2 RNA BAM and peak paths. The remaining analyses from 06 onward can start from transferred tables with the same packages and numerical environment. Sections 07, 09 and 14 also use saved raw profiles. The [first- and second-stage checks](../verification/chromatin/check_29sp06_10.R) recover [all six gene-class profiles and all three normal-assay releases](../logs/chromatin/check_29sp06_10.1.log). [The read checks](../verification/chromatin/check_29sp11_13.R) match [25,410 direct sample-window rows](../logs/chromatin/check_29sp11_13.1.log) with all original filter counts and ordered retained Parquets. A pandas mixed-type warning on sparse gene labels did not change any key, missingness or score.

The [isolated source replay](../verification/chromatin/replay_29sp.py) captures each selected position, the public percentile matrix and prediction trace in a fresh directory. [All 114,048 weighted selections and 437,184 individual predictions](../logs/chromatin/check_29sp14_17.1.log) agree. Exact binary32 target summaries are compared separately from the R double-precision output. The [figure check](../logs/chromatin/check_29sp18_19.1.log) covers all four panels and the rendered PDF was inspected. From the project root, in the documented environment, use the following commands.

```bash
export TMPDIR=/data2/bap1-r/work/chromatin
export BAP1_SPECIFIC_REPLAY="$(mktemp -d "$TMPDIR/assay.XXXXXXXX")/capture"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/data2/codex/work/environments/astra/bin/python verification/chromatin/replay_29sp.py
Rscript verification/chromatin/check_29sp01_05.R
Rscript verification/chromatin/check_29sp06_10.R
Rscript verification/chromatin/check_29sp11_13.R
Rscript verification/chromatin/check_29sp14_17.R
Rscript verification/chromatin/check_29sp18_19.R
```

## External depletion and recovery

The [depleted-cell control](../29_shipman/README.md) asks why a product can recover structured signal in samples with a mass spectrometry reading of zero. [The input DNA comparison](../29_shipman/figures/recovery.pdf) reveals strong differences in recovery across selected sites. Both the cell lines and the processing differ from this neuronal study. Keep the product-level warning separate from an estimate of the off-target fraction in the laboratory material.

[29rg](../29_reagents/README.md) connects the 39255 and 61101 reagent questions to the literature screen and identifies the missing calibration evidence.

## Earlier versions of these checks

[29sp20](historical/section_29sp20_earlier_checks.R) is an optional historical calculation. It needs the saved R inputs above, the [gene location inputs](../29_gene_timing/README.md) and the EC2 gene annotation. None of the four stopped programs supplied an estimate for the stage that failed.

| Earlier version | What the revised calculation changes |
|---|---|
| [Missing held-chromosome field](../../investigations/polycomb/logs/specificity.log) | The first four tables had been produced. 29sp05 reconstructs [845 reserved sites among 4,752](historical/held_chromosomes.tsv), enabling the active-site check. The four earlier tables are identical. |
| [TRAP taxon assertion](../../investigations/polycomb/logs/laas_windows.log) | The annotation contains [56 records from four other taxa](historical/other_taxa.tsv). None of their numeric IDs appears in the measured counts. [29gt01](../29_gene_timing/section_29gt01_normal_transcripts.R) selects the intended taxon before matching. |
| [Calibration lookup](../../investigations/polycomb/logs/k36_uniform.log) | A held-half scale was checked against the selection half. All six first values failed. The corrected [opposite-half references](historical/calibration_lookup.tsv) agree for each of the 24 track and split combinations. The formula measuring the scale is unchanged. |
| [Mixed label warning](../../investigations/polycomb/logs/verified_quiet_rna.log) | Optional Ensembl and symbol fields were blank for 19,788 of 20,058 intervals. The explicit full-column import removes a warning. [All 1,815 ordered keys](historical/rna_windows.tsv) and [14 assignments](historical/rna_assignment.tsv) agree. Neither the counts nor either summary changes. |
| [Two absent interior fields](../../investigations/polycomb/logs/location_check.log) | [Pair 4](historical/missing_interior_pair.tsv) was missing from the five-pair interior product. [29gt05–06](../29_gene_timing/section_29gt06_promoter_and_interior.R) obtain those signals on the same tiles. Of 760 genes, 739 have at least five interior tiles and 701 also have a disjoint promoter. |

The [isolated replays](../verification/chromatin/replay_29sp20.py) recovered [eleven exact source versions](../verification/chromatin/29sp20/run1/launches.tsv), including both the separate and joint promoter/interior models. All [39 resulting products](../verification/chromatin/29sp20/run1/products.tsv) match after decompression. The first RNA version recounted the 14 indexed STAR alignments in an empty directory. The second checked those fresh files before reusing the counts. [Source log](../logs/chromatin/replay_29sp20.1.log) · [R comparison](../verification/chromatin/check_29sp20.R) · [Results](../logs/chromatin/check_29sp20.1.log)

To repeat these checks after the normal R calculations, use the [project EC2 environment](../documentation/execution.md) and an unused receipt folder.

```bash
export BAP1_EARLY_CHECK=run2 JOBLIB_MULTIPROCESSING=0
Rscript 29_specificity/historical/section_29sp20_earlier_checks.R
/data2/codex/work/environments/astra/bin/python verification/chromatin/replay_29sp20.py
Rscript verification/chromatin/check_29sp20.R
```
