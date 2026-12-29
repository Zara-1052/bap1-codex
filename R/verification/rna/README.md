# RNA reproduction notes

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/rna/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [source map](coverage.tsv) lists the code, output, stage boundary and verification record for each responsibility. [Numerical criteria](PRECISION.md) distinguish table agreement from raw-reader and fresh-estimation tests. Open a per-column report to see the number of rows, missing-value differences, decision changes, maximum error and an example key. A blank numerical maximum denotes a text field. The isolated [iteration records](../../index.html#dir/verification/rna/iterations) and [run logs](../../index.html#dir/logs/rna) include checks that first exposed an ordering, formatting or programming issue.

## Software

Run from `research/R`. Each numbered section has a plain Rscript command for that directory. The three existing R installations used here are shown below. Select the appropriate one in each shell or as the VS Code R executable. No activation of the historical pipeline or modifications to those installations are required.

| Environment | Executable | Main use |
|---|---|---|
| cleave | `/home/ubuntu/miniconda3/envs/cleave/bin/Rscript` | R 4.5.3, DESeq2 1.50.2, tximport 1.38.2, Rsamtools and cigarillo |
| R_env | `/home/ubuntu/miniconda3/envs/R_env/bin/Rscript` | R 4.4.2, original adult genomic count and historical workbook fits |
| mariner_env | `/data2/codex/work/environments/mariner_env/bin/Rscript` | R 4.4.2, original workbook reader, marker fits and reticulate file access |

For example, on EC2 in a fresh shell with the following variables set, the last line checks all 41 stage and joint input and output tables independently of the fit code.

```bash
cd /data2/codex/research/R
export TMPDIR=/data2/bap1-r/work/rna
mkdir -p "$TMPDIR"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export READR_NUM_THREADS=1 VROOM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export RETICULATE_PYTHON=/data2/codex/work/environments/astra/bin/python
export PATH=/home/ubuntu/miniconda3/envs/cleave/bin:"$PATH"
Rscript verification/rna/check_10d.R
```

A Mac can substitute its own writable temporary directory, package library and Python environment for the sections that need only the returned tables. Package differences may change numerical results. The original [software inventories](../../../environments/verified) and direct fit logs for [10d](../../logs/rna/10d.1.log), [10e](../../logs/rna/10e.1.log), [10f](../../logs/rna/10f.1.log), [11a](../../logs/rna/11a.1.log), [11e](../../logs/rna/11e.1.log) and [12f](../../logs/rna/12f.1.log) give the versions used.

## Independence and reruns

The R calculations do not load archived effect tables as answers to a fit. Supplied measurements, historical estimates that define a separate branch and any unavailable earlier inputs are identified in each chapter. Scripts that start with `check_` compare calculated results with the original record. Reproduce on a fresh destination in a separate writable copy when keeping both runs. 10b and 17c refuse to reuse raw software destinations. In 10d, 10f and 12f the optional environment variables named at the top allow a fresh adult Salmon input while preserving the retained-result branch.

[10a](check_10a.R) found that the final retrieval queue changed the order of nine early rows relative to the analysis table. Ordering by accession within stage recovers the original model order. All keyed metadata agree. The [11ab comparison](check_11ab.R) records an equal-expression tie in a displayed omission list. In [13d](check_13d_draws.R), the original workbook columns represent whole-number block labels as decimals after a missing-value join. Both the names and the membership codes now agree, including `.0` where the archive used it.

Two isolated verification programs instrument the original calculations to expose previously unsaved intermediate values. They require the archived study source and astra Python. They keep the copied programs in scratch, direct trace outputs to the verification tree and never change the original study. The recorded traces travel with the project. Use fresh scratch and verification destinations to repeat the instrumentation.

- [13d stream capture](replay_13d.py) and [R comparison](check_13d_draws.R) check every block identity and frequency across 6,000 replicates. These traces regenerate the original PCG64 stream. The archived point and bootstrap results provide a separate [end-result check](check_13d.R).
- [14c matrix capture](replay_14c.py) records the selected and background rows entering the historical regressions. [The R check](check_14c.R) compares the full binary design, signed responses and block assignments in all 288 fits with [per-fit evidence](14c_designs.tsv).

## Independent adult quantification

The raw quantifier ran once per available FASTQ pair in [10b](../../10_rna/section_10b_reads.R). See [quantifier commands](../../logs/rna/10b.1.log) and [per-run comparison](check_10b.R). The adult estimates in [quantified](../../index.html#dir/10_rna/quantified) are new. Ten early quantifications were supplied for both branches. The public study discussed in 16 is a separate dataset.

In a new shell with the cleave settings above, use the following block to rerun only this sensitivity. Use a new output location for a new trial. The first command below checks already generated quantifications. The six calculation files also run directly without configuration for the retained-estimate analysis.

~~~bash
Rscript verification/rna/check_10b.R
export RNA_ADULT_QUANT=10_rna/quantified
export RNA_MODEL_DIR=10_rna/requantified/models
export RNA_EQUAL_DIR=10_rna/requantified/equal_samples
export RNA_ISOFORM_DIR=10_rna/requantified/isoforms
Rscript 10_rna/section_10d_genotype.R
Rscript 10_rna/section_10f_equal_samples.R
Rscript 12_splicing/section_12f_transcript_families.R
Rscript 10_rna/section_10g_influence.R
Rscript 11_workbooks/section_11f_shared_changes.R
Rscript 11_workbooks/section_11g_age_figure.R
Rscript verification/rna/check_requantified.R
Rscript verification/rna/check_requantified_equal.R
Rscript verification/rna/check_requantified_age.R
unset RNA_ADULT_QUANT RNA_MODEL_DIR RNA_EQUAL_DIR RNA_ISOFORM_DIR
~~~

[The read-based refit](../../logs/rna/10d.requant.1.log), [equal-size models](../../logs/rna/10f.requant.1.log), [transcript groups](../../logs/rna/12f.requant.1.log), [influence](../../logs/rna/10g.requant.1.log), [cross-products](../../logs/rna/11f.requant.1.log) and [figure](../../logs/rna/11g.requant.1.log) completed. The comparisons report changes in [all measurement fields](requantified/field_changes.tsv), [all equal-size calls](requantified/equal_sample_changes.tsv) and [age and candidate scores](requantified/age_and_influence.tsv). A contrast with a nonzero coefficient can lose its q value simply because the BH family or filter changed. Compare the eligible rows and missingness alongside the estimate.

## Numerical and random reproducibility

- [16 stage records](16_stages.tsv) verify all 270 file digests in the three archived snapshots. They also identify 33 provisional and 27 confirmed files whose current bytes differ. The four-library implementation check ran all three measurements within one process. Independent processes were used in the studies. Preserving this distinction restored the intervals after an initial stream-reset mismatch. [Original draw instrumentation](replay_16mn.py) and [comparison](check_16mn_draws.R) reproduce 5,022 sets of 1,000 genomic draws, ordered genes and block IDs. Exact membership order follows original model creation order. Later directory enumeration after transfer differs.
- [Joint-model replay](replay_16op.py) verifies each [design](16op_designs.tsv), [draw and split](16op_draws.tsv). [Depth replay](replay_16r.py) also checks all 100 stored sample assignments and 100 count-matrix digests under the original implementation. Other draws with no historical assignment file are regenerated using the historical numerical generator. Their agreement is judged by the archived estimates and traceable procedure. None is represented as a previously stored draw.
- [16g rank changes](16g_rank_changes.tsv) record 32 assignments across 17 near-tied transcripts affected by the historical text import. Maximum Spearman movement is 3.05 × 10⁻⁸ with identical included rows and signs. [16i2](../../16_external_rna/section_16i2_historical_roundoff.R) and [16t3](../../16_external_rna/section_16t3_historical_control.R) retain numerical errors in the source and quantify the correction. [16t source instrumentation](replay_16t.py) independently exposes all 105 design, outcome and residual columns.
- [17g](17g_roundoff.tsv) tracks the effect of library summation order on diagnostics at numerical zero. Seven signs from the ordinary R path differed on genes excluded by support. Restoring the historical operation order recovers every sign. In 17h, a single unmeasured Slc8a1 ratio changed between zero and 1.85 × 10⁻¹⁷. Row-wise contiguous summation recovers this value. The historical filtered-pair comparison remains distinct from these numerical diagnostics.
- [19e replay](replay_19e.py) captures the historical library matrices, designs and per-gene inputs. [Every assay check](19e_profiles.tsv) compares them separately from [rounded outputs](19e.tsv). A change in the last digits of control covariates had moved the stopping point of some 19g entropy fits. Rebuilding the same decimal imports, normalization and matrix order restored agreement without altering tolerance. The first 19j Extra Trees run changed a small number of tree decisions after training means were accumulated at extended precision. The R calculation now uses a corrected two-pass variance with the same double-precision column summation as the reference. All [held-out estimates](19j.tsv) pass. [19m thinning replay](replay_19m.py) checks 200 integer matrices using the earlier method.
- Original records outside the R project are read only. Python files beginning with replay are secondary verification, never prerequisites for a scientific calculation. Run them from the R root with the astra interpreter above and a fresh private TMPDIR. For a repeat use fresh trace directories in a separate project copy. Stored traces and comparison tables are in this folder.

## Public RNA library records

[The archived tests and restart records](16_records.md) link the per-run decode evidence, earlier Top1/Top2b guard and alternative FANS assignments to the matching R estimates. The 400-gene training matrix and the artificial fingerprint checks are separate from the biological models.

## Local RNA and the later audits

[The local RNA chapter](../../18_local_rna/README.md) includes both the 500 bp genome scan and indexed summit counts. [The inputs](18_inputs.tsv) check 101 file identities including M10 and M25, STAR junction files, both copies of the tile arrays and every per-library summit product. The direct R count starts with the existing alignments. [17b](check_fragment_inputs.R) checks every per-tile value. [18b–d](check_18bcd.R) checks every indexed product and generates the original random and high-count probes for [the separate direct comparison](check_18d_direct.R). The later 18y2 audit used a mixed-chromosome query. The first pass exposed chromosome grouping by scanBam. The reader now matches full query intervals before assigning each site. [All 840 counts](../../18_local_rna/audit/probe_comparison.tsv) match the independent genome scan.

- The 45a–u connected run preserves [the exact ordered tile input](18a.tsv) and [nine byte-identical summit products](18_connection.tsv). The affected summit annotation fields differ by at most 1.34 × 10⁻¹⁵. All eligibility keys and model inputs are unchanged.
- [18f2](../../18_local_rna/section_18f2_exact_ties.R) and [18k3](../../18_local_rna/section_18k3_exact_ties.R) distinguish native arithmetic, historical last-bit order and the correction for exact integer ties. [Summit evidence](18efg.tsv) and [tile evidence](18k.tsv) verify every historical positive-pair count, including the prior roundoff errors. [The corrected summit decisions](../../18_local_rna/tables/summit_log_ties.tsv) and [tile decisions](../../18_local_rna/tables/tile_log_ties.tsv) retain the two integer products underlying each tie.
- [18i](18i.tsv) checks a native R penalized logistic fit. A denominator error on missing host strands was caught in the first translation, fixed and rerun before the tile analyses. For [18m](18m.tsv), native R optimization in an intergenic normal-loss comparison moved one pair effect by up to 2.94 × 10⁻⁷. The [native record](iterations/18m_native/18m.tsv) retains the failure. [The focused test](../../logs/rna/check_18m_precision.2.log) isolates rounding of the standardized inputs and the optimization path. The final implementation supplies R-derived designs to the scalar binomial loss primitive and SciPy L-BFGS-B. R computes regularization, gradient assembly, scores and weights, and verifies the loss and gradient directly. It uses astra's NumPy 2.3.5, pandas 2.3.3, SciPy 1.18.1 and scikit-learn 1.10.0 with one BLAS thread. [Separate source instrumentation](replay_18.py) and [the matrix comparison](check_18m_designs.R) confirm [all 177,963,743 standardized entries, coefficients and weights](18m_designs.tsv). The original probe uses fit 0158 of the independent capture. The compressed design arrays support a repeat check without instrumenting the source again.
- [18q](18q.tsv) compares one hundred matrix checksums with a separate [replay](replay_18q.py). These draws were regenerated using the same PCG64 stream and the same integer trial counts. The archived detection summaries are the independent historical observations.
- [18y](18y.tsv) includes the 536- and 541-tile boundary choices, the earlier 60-site BAM recount, both integer-count DNA routes and the exchange of selecting and held-out batches. [16z](16z.tsv) and [19p](19p.tsv) address the additional Brd4 and four-arm RNA reviews. [11g2](11g2.tsv) retains the earlier plot positions in the final review.

[The 19p connection](19p_connection.tsv) compares the two complete RNA calculations, including every gene, sample, library score and confidence limit. The first [49 input comparison](iterations/19p_native/weights_49_initial_by_policy.tsv) caught an upstream zero-based versus one-based indexing error in the alternate no_S8 selection. No RNA comparison uses this alternative. [The corrected source](19p_weights.tsv) matches both policies. The [original scope](../../19_long_genes/four_group/four_rna_L1.tsv) uses the earlier supplied weight table as an independent comparison.

## Connecting network calculations to chapter 19

[19d](../../19_long_genes/section_19d_contact_counts.R) uses the freshly calculated 37e per-bin summaries and their file digests. The [earlier comparison](../../index.html#dir/verification/rna/iterations/19d_supplied) starts from supplied network summaries. Both use the same 2,594 gene definitions. Compare the [21 printed changes](19e_display_differences.tsv) and [all downstream exports](19_connected_exports.tsv). The exact historical input comparison, the complete connected run and a reference replay with identical contact inputs have distinct evidence in [this table](19_connection_summary.tsv).

- To isolate arithmetic order, use the newly regenerated [37e alternate networks](../contacts/37_order.tsv). Run 19d with `RNA_NETWORK=verification/contacts/network_order RNA_CONTACT_OUTPUT=verification/rna/19_order` as in [the log](../../logs/rna/19d.order.1.log), followed by [check_19_order](check_19_order.R). All [353 fields](19_order.tsv) match at zero tolerance. The [file checksums](19_order_files.tsv) establish byte identity for all 16 products supplied to downstream analyses, including the unrounded count matrices, with the preserved supplied-network run. The input manifests have different locations by design.
- Rerunning [check_19e](check_19e.R), [check_19g](check_19g.R) and [check_19hi](check_19hi.R) on the default 37e-fed tables against the original archive preserves strict differences. The archived comparison errors are expected. No bounds were changed. The [count stage](19d.tsv), [unrounded profiles](19e_profiles.tsv), [primary fitted responses](19f.tsv), [all predictions](19j.tsv), [RNA components](19m.tsv), [associated perturbation analyses](16vw.tsv), [their displayed values](16x.tsv) and [the position estimates](17g.tsv) pass the original checks. Recalculated 19m objects are byte-identical, so later ratio inputs are unchanged.
- The [original-language replay](replay_19_connected.py) reads only the newly serialized contact sums and the archived non-contact inputs. File hashes identify the exact input transition. The earlier source bin cache has been retired. The two 37e-derived network series and the aggregate gene-level input files remain available. The three comparisons with the replay pass for every tested field. The following commands assume a fresh scratch directory, a fresh verification output directory, mariner_env R, the astra interpreter and single-thread variables from the top of this file.

~~~bash
Rscript verification/rna/export_19_connected.R
"$RETICULATE_PYTHON" -B verification/rna/replay_19_connected.py
RNA_CONTACT_REPLAY=yes Rscript verification/rna/check_19e.R
RNA_CONTACT_REPLAY=yes Rscript verification/rna/check_19g.R
RNA_CONTACT_REPLAY=yes Rscript verification/rna/check_19hi.R
Rscript verification/rna/check_19_impact.R
~~~

The contact-specific [first differing sums](../contacts/37_to_19.tsv) were inspected by the [separate raw-pixel calculation](../contacts/replay_37_crossproducts.R). On the resulting fitted tables the older estimates and intervals keep their signs, while three near-zero balance residuals and nine centered control means change sign in [the exact diagnostic rows](19_zero_signs.tsv). For the 19g branch, the largest difference in a paired assay effect is 3.81 × 10⁻⁸. The largest difference across all 19h fields, 2.43 × 10⁻⁷, concerns effective support.

### Checking the earlier long-gene stops

[The independent comparison](check_19_early_diagnostics.py) covers [481,229 values and 61 fields](19_early_diagnostics.tsv). The [log](../../logs/rna/check_19_early_diagnostics.1.log) includes the first repeatability error and the revised identity. Historical program digests survive for each failed version. The missing source text limits exact implementation claims to operations established by the [reproduction notes](../../../investigations/long_genes/reproduce.md), data and archived logs.

- [19i2](../../logs/rna/19i2.2.log) recovers both vectors printed in the [first neighboring-region attempt](../../../logs/long_neighbors.log), and the maximum absolute and relative differences, 0.00871347 and 0.32272982. [An initial R summary](iterations/history/19i2_1/resolution_weight_mass.tsv) used the new count of shared genes as an array index. A separate name for that count and a check on the sum of retained and omitted weights corrected this summary. The failed-equality diagnosis for all 98 genes is unchanged.
- [19k2](../../logs/rna/19k2.1.log) checks the published workbook and GEO means, all 32 values in the [trial distributions](../../../logs/long_reference_length.log) and six quantiles of the [final RefSeq overlap](../../../logs/long_reference_unique.log). The [baseline stop](../../../logs/long_baseline100.log) and [completed version](../../../logs/long_baseline100_overlap.log) contain the same 78 displayed rank correlations. All 14 disjoint pairing configurations agree, including the four with no more than ten pairs.
- [19m4](../../logs/rna/19m4.1.log) reproduces the [text comparison error](../../../logs/long_components.log) and [second failed check](../../../logs/long_components_columns.log). The latter used the wrong divisor only in the checking expression. Direct intron covariance 0.1658476767 and the earlier check 0.1658523789 differ by 4.70219781 × 10⁻⁶. The revised identity holds to 8.89 × 10⁻¹⁶ across all 2,880 combinations. Repeating the projections from the earlier 12-digit gene table gives direct signal estimates within 2.33 × 10⁻¹¹ of the full precision values. All gene and assay identities agree.

### Reopening the inputs after storage cleanup

- [The contact and grid check](check_after_retirement.R) authenticated [both sets of 31 maps](current_networks.tsv), their metadata and [16 historical products](current_network_products.tsv). The corresponding comparator is the supplied-network output saved before its input cache was retired. It checks [39 regenerated 02b tracks](current_bins.tsv) against source and HDF5 receipts. All [1,240 chromosome dictionaries](current_gst_heights.tsv) in 65gs01 decode to the independent BigWig query digests, covering 3,265,883,604 float32 heights. Use the 02b output location in `BAP1_BINS` to rerun [the check](../../logs/rna/check_after_retirement.1.log).
- [A separate development check](check_development_inputs.R) uses the returned 41 and 42 tables. It reconstructs [57,771 eligible Frank loci, six masks on 735,004 tiles, 258,052 atlas elements, 38 state-library denominators, 6,622 rare-cell selections and 2,178 signals](current_development.tsv). All match exactly, using sorted interval endpoints to test each overlap. [Execution](../../logs/rna/check_development_inputs.1.log). The absent full single-cell matrix is still required to re-establish the original per-cell reference.

## Mature reference analysis

[Chapter 60](../../60_composition/README.md) uses mariner_env and cleave with single-thread BLAS. The retained [GEO files and supplement](../../60_composition/tables/atlas_inputs.tsv) link 12,291 nuclei. [60b](../../60_composition/section_60b_cytosine_contexts.R) decodes seven ALLC columns with Arrow 20.0.0, then assigns autosomes, strand and context in R. Check all raw cells with [check_60bc](check_60bc.R). The exact 12 input files remain under the original EC2 scratch directory. Supplying a different original ALLC directory through ATLAS_ALLC is supported. No download is initiated. The remaining 379 cells start at the oldest retained filtered table. [60d–e](check_60de.R) compare all 40 per-class and preparation-half matrices and the intermediate retrieval snapshots. The aggregation includes counts from both observed strands at a dyad.

[60h2](../../60_composition/section_60h2_atac_targets.R) reproduces [six earlier logged differences](../../../logs/mixture_confirm.log) using the current 52f and 60h estimates. [The check](check_60h2.R) finds [identical genomic assignments](60h2_sites.tsv) for all 3,222,383 ATAC peak and dyad occurrences and [no discrepancy with the printed record](60h2.tsv). The maximum gap between unrounded 52 and 60 estimates in a single pool is 1.58 × 10⁻⁷ pp or less, as expected for the binary32 inputs in 60f. The intervals use different sampling units. [Analysis log](../../logs/rna/60h2.1.log) · [Verification log](../../logs/rna/check_60h2.1.log).

The first granule half-1 process and the original 60f measurement pass stopped with exit 143. The whole missing granule half was recomputed in [a fresh process](../../logs/rna/60e_Granule1.2.log). The aborted [partial binary hashes](iterations/60f_interrupted_sha256.txt) are isolated from the [new run](../../logs/rna/60f.2.log). [Every binary32 value](60f.tsv) across both adult releases matches. [The earlier marker panel order](../../index.html#dir/verification/rna/iterations/60j_panel_order) sorted a concatenated label, which exchanged two classes with a common prefix. Sorting the individual fields restored every [marker](60ij.tsv) and [sparse weight](../../logs/rna/check_60ij.2.log) before projection.

All 60 scripts default to the complete assigned data. The [run logs](../../index.html#dir/logs/rna) retain the independent accessions grouped under ATLAS_CELLS, class and preparation-half selections under ATLAS_TYPES and ATLAS_HALVES, and the two releases under ATLAS_CHEMISTRY. For 60k the projection groups use ATLAS_CLASSES. For 60l the separate support labels use ATLAS_SUPPORT. Use the default full pass in a fresh destination or repeat the corresponding partitions. The 60e2 and 60k2 collection steps require complete groups.

[The exposure and support checks](60l.tsv) include missing weight and both reference halves. [The 60m2 comparison](60m2_reported_counts.tsv) distinguishes the 2,619 in the source prose from the verified 2,603. [60n](60n.tsv) tests the constrained least-squares solution, [60o](60o.tsv) tests the HiGHS optimum and [60p](60p.tsv) tests both unknown-source formulations. R defines the objective and constraints. The generic SciPy 1.18.1 solver runs with the thread limit forwarded to HiGHS. Its warning reports the forwarding step. Analytic checks of the objective and infeasible examples accompany the real-data comparisons.

[60q](60q.tsv) checks all active and quiet assignments, held-out levels, weights and interval estimates. A separate [original-function capture](replay_60q.py) in [the input comparison](check_60q_designs.R) checks 178,727,451 standardized model entries, all treatment labels, coefficient and weight vectors, and the 5,000 regenerated chromosome multiplicity draws. Run once per release with ATLAS_CHEMISTRY=sum or mod. See [typed](60q_designs_sum.tsv) and [full](60q_designs_mod.tsv) summaries. All Newton iteration counts agree. [The figure checks](60rs.tsv) use independent vertex identification to compare both panels' exchange geometry.

## Normal granule mixtures

Start with [chapter 61](../../61_state_mixture/README.md) and the [194-row product map](61_release.tsv). Each table points to the R stage and field comparison. [check_61_release](check_61_release.R) rechecks dimensions, hashes, successful program versions and the analytical invariants in the source verification. Run from research/R in mariner_env with the environment above. The larger chromosome and cell inputs stay on EC2.

The [input manifest](61_inputs.tsv) includes the 41 historical source paths and five compact binary products. All 45 available hashes match. The absent 2,056,450,134-byte public SummarizedExperiment prevents testing full barcode-to-peak assignment. In the retained differentiating-cell submatrix every column total and all 400,728 distant P14 quarter totals agree in [check_61ad](check_61ad.R). The [cell profile audit](61ad_profiles.tsv) separates actual regeneration from supplied values. The first 61ac attempt assigned high and low columns by nested replacement in R, which placed high before low. [The saved comparison](iterations/61/ac_order/61ac.tsv) caught the order before any downstream profile was assigned. The [revised calculation](61ac.tsv) matches the complete ordered weight table.

Sections 61a–aj ran with mariner_env and the astra Python environment through reticulate. For 61b set BAP1_PAIR_DIR to the same fresh 20b directory used by the fragment analysis and BAP1_WORKERS=2. See [the 61b log](../../logs/rna/61b.1.log). For 61l the six combinations of ATAC_BOUNDS and ATAC_REFERENCE were run separately, and [check_61l](check_61l.R) checked each arm of [main](../../logs/rna/check_61l.main.1.log) and [sensitivity](../../logs/rna/check_61l.sensitivity.1.log). The three ATAC_MATCH partitions and both ATAC_PAIRED partitions have corresponding logs. Unset these variables to run every partition. The plotting sections use cleave. All three final PDFs were inspected after [matching data and transformations](61figures.tsv). The initial 61ak numerator-only match admitted a second denominator, visible in [the first display](../../index.html#dir/verification/rna/iterations/61/61ak_initial). The final calculation joins both group names. The first 61al axis crowded scientific notation near zero. Explicit decimal ticks and centered age labels now appear in [61al](../../61_state_mixture/figures/ages.pdf) and [61am](../../61_state_mixture/figures/opposite.pdf).

The Python verification captures below invoke only isolated historical calculations or read-only instrumentation. From research/R use the astra interpreter with bytecode disabled, then run the indicated R check. The chapter's calculations are independently specified in the R sections. The numerical libraries retain array reduction order, generic BLAS operations, sparse decoding, distribution functions, SciPy 1.18.1 optimizers and the bundled HiGHS 1.12 solver. A solver warning about threads confirms forwarding to HiGHS. The LPs use one solver thread.

| Original capture | R comparison and outcome |
|---|---|
| [replay_61j.py](replay_61j.py) | [check_61j.R](check_61j.R) checks both failed versions against the logged hashes, then recovers the failed known-mixture assertion and the exact HiGHS status 15 at slack 0.1009111181. The [new solver test](../../logs/rna/check_61j.4.log) rejects that point and returns 0.1009271. A first R pass changed [127 labels](iterations/61/61k.1.tsv) among numerically tied worst residuals. Keeping the historical binary64 summation, logarithms and matrix products restores all labels and all [823,281 unrounded design entries](61j.tsv). The [63 models](61k.tsv) pass. |
| [replay_61p.py](replay_61p.py) | [check_61p_designs.R](check_61p_designs.R) checks feature and transformed matrix hashes and every weight, including backgrounds omitted from publication. All [216 designs](61p_designs.tsv) have exact ranks, iterations, raw features, whitened values and weights. CpG log1p uses the historical int16 to binary32 path. |
| [replay_61ab.py](replay_61ab.py) | [check_61ab.R](check_61ab.R) compares [all ten solver inputs](61ab_design.tsv), derivative tests, starts, statuses, [weights and predictions](61ab.tsv) for the explicit pairs. Every start is retained for the unsuccessful restricted 54-ratio direction. |
| [replay_61ag.py](replay_61ag.py) | [check_61ag.R](check_61ag.R) compares all 443,700 recipient indices against instrumented historical reassignments and all [60,109,200 profile entries](61ag_digests.tsv) by matrix digest. [All 400 evaluations](61ag2.tsv) agree. Separate checks recover [all ordered 400 genotype assignments](61e.tsv) and the [80-draw calibration subset](61u.tsv). |
| [replay_61ah.py](replay_61ah.py) | [check_61ah2.R](check_61ah2.R) verifies the logged Boolean-sum version and all eight preserved pre-correction tables. The first run's source version is absent. The exact failed positive-signal assertion is recorded in [the log](../../../investigations/state_mixture/logs/opposite_1.log). [Historical 61ah2](../../61_state_mixture/historical/section_61ah2_sparse_summary.R) reproduces its first zero in the F vascular profile and both later undercounts. [All seven unaffected tables](61ah2.tsv) and the other 94 summary counts agree. Only the corrected version is on the reading path. |

## Independent DNA mixture critique

[Chapter 62](../../62_mixture_critique/README.md) has two indices. [Source versions](62_sources.tsv) covers all 25 logs including the two failed programs. [The product map](62_release.tsv) follows 54 study products and nine integrated tables. From research/R use mariner_env with the environment shown above. The final profile plot used cleave. Run [replay_62_draws.py](replay_62_draws.py) once before [62d](check_62d.R) and [62q](check_62q.R) to compare the two independent 5,000-draw chromosome sequences. [All 16,308,656 laboratory observations](62a_counts.tsv) agree with chapter 01, including exact depths and restored modified counts. The [24 class-half totals](62b_counts.tsv) agree with the independently pooled observations of 391 reference nuclei. [The prior investigator comparison](62c_predecessor.tsv) has maximum absolute error 1.55 × 10⁻⁷ percentage points or less.

The first R pass changed a handful of last printed digits where extended-precision means preceded the twelve-digit export. [Initial reports](../../index.html#dir/verification/rna/iterations/62_reduction) preserve the differences in 62c, 62g and 62g2. Reproducing the original binary64 order recovered the exact [pool](62c.tsv), [nucleus](62g.tsv) and [coverage](62g2.tsv) inputs to the downstream models. The [first offset check](iterations/62_geo/62n.1.tsv) mistakenly treated the sum of signal percentages as an integer count. [The corrected check](62n.tsv) retains exact event and position counts and uses the twelve-digit measurement criterion for signal sums. The chr19 interval reader in 62o originally requested an absent score column. The rerun uses the decoded value field and passes [all four position checks](62o.tsv).

[The public-record replay](replay_62n2.py) reproduces the original failed mixed-column mean and numeric-only correction. Both exported tables are [byte-identical](../../logs/rna/replay_62n2.1.log). [The record-order replay](replay_62_record.py) isolates the initial missing-inventory link and verifies the final inventory hash. Both captures preserve the original files. [Check all versions](check_62_release.R) after running the remaining checks. For 62k and 62n the executed chromosome worker counts were three and two respectively. The mapping check confirms every [coordinate, orientation and count](62k_dyads.tsv) from the original gzip responses, using the supplied nanopore coordinate map.

### How the chapter 55 arithmetic affects 62q

The default R matching inputs give [three control differences](62q_control_KR_minus_Ac_differences.tsv) outside the original 11-digit display criterion. [All other fields](62q.tsv) pass. These differences are confined to the upward ubiquitin design. None changes any direction or threshold. The [largest shifts](62q_impact.tsv) include 1.45 × 10⁻¹¹ points in an averaged summary and 2.16 × 10⁻¹¹ points in a lower interval limit. The control diagnostic is the subtraction of two much larger levels.

1. Run the [default section](../../62_mixture_critique/section_62q_matched_profiles.R) and [check_62q.R](check_62q.R) with the ordinary chapter 55 results. The default comparison exits with the three recorded differences.
2. Set DNA_REGULATORY to ../investigations/regulatory_dna/results, DNA_MATCH_OUTPUT to verification/rna/62q_supplied, and DNA_MATCH_REPORT to verification/rna/62q_supplied.tsv for a [supplied-weight rerun](62q_supplied.tsv) of both scripts. Clear these variables before other passes.
3. Run [export_62q.R](export_62q.R), [check_62q_impact.R](check_62q_impact.R) and [replay_62q.py](replay_62q.py) to evaluate the historical code on the fresh R weights. Repeat the check with DNA_MATCH_REFERENCE=verification/rna/62q_replay and DNA_MATCH_REPORT=verification/rna/62q_connected.tsv. [The same-weight comparison](62q_connected.tsv) passes every field.
4. From the ordinary setup use the [ordered command](../../logs/rna/62q.order.1.log) and [check](../../logs/rna/check_62q.order.1.log) with BAP1_REG_ORDER=55_regulatory/ordered. This fresh chapter 55 branch matches the original study. All three result tables are byte-identical to the supplied-weight rerun.

## Chromatin library identity

See [63](../../63_chromatin_identity/README.md) for the scientific reading path. Computations start from laboratory alignments, tracks, paired tables and the selected local SAMs for 260812. The check scripts use [the specified tolerances](PRECISION.md). For the Python comparisons use the existing Astra Python with `-B` and a private `TMPDIR`. The source readers write only in their own verification branches. Some replays require a fresh directory and do not permit overwriting their original evidence. The saved evidence is sufficient for the R checks. Each R source header gives the path from the project root.

| Evidence | Independent comparison |
|---|---|
| [63a](63a.tsv), [63b](63b.tsv), [63c](63c.tsv), [63d](63d.tsv), [63e](63e.tsv) | Registry, signal integrals, proper-pair counts, public fragment intervals and the 99-library calibration. [Mate-quality proof](63c2.tsv) and a [fresh repeated check](../../logs/rna/63c2_compare.1.log) after sharing the reciprocal mate function with 63g. |
| [63b2](../../63_chromatin_identity/historical/section_63b2_rounded_bin_heights.R) | [2,541,679 positive run measurements](../../logs/rna/63b2.1.log) between chr14 30 and 33 Mb. The first absolute warning is recovered to four decimals, followed by [the same revised relative errors](63b2.tsv). The [check](check_63b2.R) and [log](../../logs/rna/check_63b2.1.log) preserve the exact unit and numerical comparisons. |
| [63f2](../../63_chromatin_identity/historical/section_63f2_missing_libraries.R) | The original prefilter printed the status of the timestamp command. [The reconstruction](../../logs/rna/63f2.1.log) and [independent check](check_63f2.R) recover nine missing-file exits and [36,104 records in three local SAM files](../../logs/rna/check_63f2.1.log). The full input FASTQs are absent. |
| [63fg](63fg.tsv), [records](63fg_alignments.tsv) | All three genome-wide re-alignments and trimmed FASTQs matched. Repeating the local pass on the selected complete pairs alone did not recreate all placements. See [first mismatch](iterations/63fg_first.tsv), [84 changed records](63fg_mini_changes.tsv), [loss of one unmapped pair](63fg_mini_impact.tsv) and [check_63fg.R](check_63fg.R). Two changes were at Bap1, with the same start, CIGAR and MAPQ. The remaining discordant records came from the chrY contig. Missing raw headers, unselected reads and incomplete pairs prevent attribution of the local differences. |
| [63hi](63hi.tsv), [63i3](63i3.tsv) | Run [replay_63_full.py](replay_63_full.py) for unrounded source estimates, then [check_63hi.R](check_63hi.R). Both iterations, dilution and raw counts matched. First verification treated integer input-pair totals as unrounded exports. The historical compact tables used four significant digits. All counts remain exact in the R products. [Earlier releases](check_63i3.R) compare every printed library and mark line. The third historical summary still included all ATAC mutants. |
| [63i2](63i2.tsv), [63jkl](63jkl.tsv) | [Replay the Ctrl3 intervention](replay_63_corrected.py) and [subsequent cross-cohort comparison](replay_63_cross.py). The original marker routine returns group order with an index. Sorting that index before export corrects a first verifier join error. The [split-boundary correction](63k2.tsv) uses the variant commands in the [63 notes](../../63_chromatin_identity/README.md) and fresh repeats in [63k_repeat](../../index.html#dir/verification/rna/iterations/63k_repeat) and [63k_continuous](../../index.html#dir/verification/rna/iterations/63k_continuous). |
| [63m](63m.tsv), [63m23](63m23.tsv), [63m4](63m4.tsv) | Independent paired endpoints and alternative keys, exact tests and ATAC markers. [The isolated R replay](check_63m23.R) replaces only working-directory detection, checks both reported R tables bytewise and compares underlying values. The header check normalizes only the path prefix of the samtools invocation that reads the header. |
| [63n](63n.tsv), [63opq](63opq.tsv), [63p bins](63p_bins.tsv) | [Regenerate the missing null counts and binomial draws](replay_63_null.py), [calculate source odds and exact tails](replay_63_tails.py), and [replay both antibody profile comparisons](replay_63_profiles.py). All 60,000 sampled library-locus counts, 308,400 thinned tables, 30,840 tested tails, 6,000 RING1B tables, 1,079,150 profile bins and all 22 sequence records agreed. The original null draws were not retained. This is a comparison to the regenerated algorithm. |
| [63rstuv](63rstuv.tsv) | [BigWig probes](replay_63_probes.py) applied to all 156 registered tracks, as the pilot argv list was absent. A first R header read truncated absolute totals above signed 32-bit range. The final reader preserves them as decimal text and checks every digit. [The early retention replay](replay_63_settle.py) reads the superseded laboratory Parquets. The originally named directory now holds corrected records. The initial [failed coordinate check](../../logs/rna/63s.1.log) exposed this source-version difference. 63s reran and matched all archived positions, insert sizes, qualities and repeated rows directly to the appropriate 20b subset in the three relevant chromosomes. |
| [63w](63w.tsv), [63w2](63w2.tsv) | [The first check](../../logs/rna/check_63w.1.log) compared against the written no-change claim. Restoring adult H2A.Z Ctrl5 changed two outcomes. Both comparisons agree with the corresponding unrounded historical analyzer iterations. The exact formula behind informal rarity estimates in the narrative is absent. Separate binomial and Poisson versions are shown. |
| [19q](19q.tsv), [63x](../../logs/rna/63x.2.log) | [Assignment analysis](../../19_long_genes/section_19q_early_antibodies.R) reuses chapter 02 track assignments and the original 19b per-track measurements. [Check_19q](check_19q.R) compares 27 fresh historical objects bytewise, tests complete-case and design invariance, reconstructs early scores from fixed physical tracks and independently enumerates label allocations. For a fresh historical comparison specify `RNA_19_REPLAY=verification/rna/iterations/19_identity` in both 19e and 19f. [63x](../../63_chromatin_identity/section_63x_antibody_figure.R) is an added teaching figure. Both input tables and the final PDF labels were inspected. |

The [63w3 retention correction](../../63_chromatin_identity/section_63w3_retention_complement.R) checks the report's 14 tabulated estimates and three printed interval pairs. The [28 regenerated effects](63w3.tsv) include the historical and recorded-control references. Using independently evaluated conditional intervals, the maximum endpoint difference is 3.58 × 10⁻¹³. The [first run](../../logs/rna/63w3.1.log) and [second run](../../logs/rna/63w3.2.log) after a helper rename gave [byte-identical tables](../../logs/rna/63w3_repeat.1.log).

[63w4](../../63_chromatin_identity/section_63w4_zero_counts.R) combines Pearson sums within each age, mark and signal source after fitting the two labels separately. [All 54 mark/flank entries](63w4.tsv) agree within 8.89 × 10⁻¹⁶. For the four assays discussed, the pooled flank B values 1.564–3.419 approximate the 1.5–3.4 prose, without identifying the original formulas. [Testing 89 directly counted controls](../../63_chromatin_identity/tables/zero_expectation.tsv) at Ctrl5's single depth and rate gives 0.364 expected zeros under fixed flank depth, 0.550 conditional on core-plus-flank total and 0.841 fixing both margins. The historical 0.4 cannot be tied to a unique test. The three comparisons illustrate the same hypothetical control repeated across libraries. They do not incorporate varying assay depths, other measurement noise or the two-flank classification rule. [Calculation log](../../logs/rna/63w4.1.log) · [Independent arithmetic](check_63w34.py) · [Checked differences](../../logs/rna/check_63w34.2.log).

## Connected 62 and recalibrated 19

[62a–r](../../62_mixture_critique/README.md) first used the retained NPZs. Run [check_62_56.R](check_62_56.R) against the fresh [56c–e files](../../index.html#dir/56_direction) and [check_62_68.R](check_62_68.R) after the remapping. The original input route sets `DNA_DIRECTION` to `$BAP1_WORK/retained/direction`, `BAP1_MM39_DIR` to `$BAP1_WORK/scratch/nanopore/reference`, `BAP1_MAP_DIR` to `$BAP1_WORK/retained/nanopore/map` and `BAP1_MM39_TABLE` to `../investigations/nanopore/results/mm39.tsv`. The defaults now read 56 and 68. The linked run used `DNA_REVIEW_TABLES=verification/rna/iterations/62_68` and `DNA_REVIEW_FIGURES=verification/rna/iterations/62_68/figures`. Run 62q once with the ordinary chapter 55 tables, then with `BAP1_REG_ORDER=55_regulatory/ordered` and `DNA_MATCH_OUTPUT=verification/rna/iterations/62_68_order`. [Check the resulting files](check_62_connected.R) and the [full comparison](62_connected_products.tsv). Public sources ran first in [62j](../../logs/rna/62j.68.1.log) and [62k](../../logs/rna/62k.68.1.log), then the linked sections from [62a](../../logs/rna/62a.56.1.log) through [62r](../../logs/rna/62r.56.1.log).

[Chapter 19](../../19_long_genes/README.md) also includes an assignment sensitivity with the [24zc](../../24_offsets/section_24zc_early_percentiles.R) p99 library calibration repeated. [Check the new heights](check_19q2.R) with `BAP1_BINS` from chapter 02. [Check all new estimates](check_19q.R) with `RNA_19_RESCALE=1`. The second untouched 19e/f replay used `RNA_19_REPLAY=verification/rna/iterations/19_identity_check`. Its [27 file results](19q_rescaled_replay.tsv) confirm that the default releases did not change.

The [first tile verification](iterations/19q2_first.tsv) found apparent changes equal to each recorded-to-rescaled difference. In the checker, a data.table column named `version` masked the loop variable and selected all three mapping versions. The first matching row in that union returned the recorded height. The corrected [independent 20-bin sum](check_19q2.R) explicitly tests the version and uniqueness of each lookup. The analysis lookup was already separate from the data.table expression. All 51,360 repeated gene means then agreed exactly.

## Connected four-group RNA and strain verification

[19p signal check](19p_signals.tsv) propagated the independently rebuilt 29m1 key table through both retained and fresh RNA. [The later complete 19p check](19p_rebuilt.tsv) also used [new 49c weights · EC2 preview](../../index.html#file/49_four_dna/connected/fits/genes_original_weights.rds). Both sets of 760 weights and 29m1 assignments are checked in [the input comparison](19p_rebuilt_weights.tsv). See [commands for the retained RNA](../../logs/rna/19p.rebuilt.1.log), [fresh adult RNA](../../logs/rna/19p.rebuilt_fresh.1.log) and [the combined score test](../../logs/rna/check_19p_rebuilt.1.log).

[Chapter 67 verification](67.md) covers the primary and independent strain analyses, the earlier mismatch investigation, all site and allele limitations, the correction to the RING1B interpretation, the interval-sensitive RNA result, corrected denominators and numerical differences. [The claim-by-claim ledger](coverage.tsv) records dependencies separately.

## ATAC comparisons

[Execution, verification and limits for chapter 64](64.md) describe the supplied and fresh BAM routes, model estimates and adjusted-probability checks. [Start with the biological question](../../64_atac/README.md).


## Histone reports

[The candidate reports, P12 assignments and recounts](65_runs.md) use the additional EC2 `diffbind` environment. Read the [histone report chapter](../../65_histones/01_runs/README.md) for the biological context and differences between the original analyses and new diagnostics.


## Integrated review

[62s–x](62_integrated.md) continues the 62q comparisons through every omitted adult pool and batch, 30 partitions, seven- and twelve-class common coverage, exact control-decision sensitivity and all nine integrated review tables.

## Adult methylation contexts

[65m](65_context.md) verifies the full context and sex audit including the second implementation, missing success intercept, depth correction, model-label correction and biological-process background.

## Selection, promoters and GST comparisons

[65p](65_panels.md) checks both Result 5 implementations and the standalone corrected gene handoff. The 5,000 control-signal vectors and both heatmap trees were regenerated from chapter 66. The reference file preserves the control display values and the colors of both ordered heatmaps. [Reported differences](65pwritten.tsv) include the TSS-containment distinction, promoter mapping and the signal-rank tie split.


## Where an explicit check was negative

[The flag review](flag_review.tsv) keeps every negative `pass` and `success` entry in the 447 directly indexed, uncompressed TSV evidence files that expose those or equivalent fields. The [reader](check_flags.py) locates the exact physical line and [records the distinct kinds of flags](../../logs/rna/check_flags.1.log). A row may refer to an entire column comparison or a single fit. These counts are inappropriate as a proportion of scientific outcomes.

| Explicit flags | What the follow-up established |
|---|---|
| 7 [local RNA fields](29r_native.tsv) | [Gene directions near numerical zero](29_within.md#gene-directions-at-numerical-zero) differ under the native solver. The [ordered historical calculation](29r_historical.tsv) is kept separately. |
| 6 [spline fields](65p14_nonconverged.tsv) | [Direct numerical reconstruction](65_panels.md) recovers the three failed model trajectories. These attempts remain unsuitable for inference. |
| 3 [different file digests](67_connected.tsv) | All 244,460 decoded [field values](67_connected_fields.tsv) match. The original representations use different quotation marks around numbers. |
| 12 [rounded-input comparisons](67p_rounding.tsv) | [The site-window analysis](67.md) uses supplied summaries where the original VCFs are absent. The missing unrounded inputs cannot be recovered from the printed summaries alone. |
| 6 [last-digit discrepancies](94c22_report.tsv) | [Direct and intermediate rounding](94c21b.tsv) recover the two sets of displayed values. |
| 1 [intron equality assertion](history_introns.tsv) | [The revised check](history.md#which-earlier-checks-stopped) distinguishes a strict subset from equality on the aligned records. |
| 6 [optimizer statuses](65gg18e.tsv) | These mark unsuccessful BFGS attempts in [the diagnostic](65_gene_checks.md), separate from the 35 comparison flags. Some unsuccessful attempts still had small gradients. No 0.5 decision changed. |

## Checking chapter paths

The [log inventory](log_review.tsv) links 1,564 original records to the relevant scientific responsibility and evidence. [The scope and checks](check_log_review.py) cover RNA, mixture studies, GST and histone reviews, and the related identity and strain analyses. The log table includes 144 separate STAR files and 32 empty logs. A link points to the calculation a log concerns. An empty file establishes no result, and even an exit code alone cannot establish the version or scientific conclusion. [Integrity check](../../logs/rna/check_log_review.1.log) · [How to read the record](log_review.md).

[The numbered-section index](numbered_sections.tsv) links each chapter script to a guide and counts the original responsibilities assigned to it. [Direct dependencies](local_dependencies.tsv) list the literal `source()` paths. [The navigation check](check_reading_paths.R) verifies that all source, section, output and evidence paths resolve, every numbered script has a command from `research/R`, and every chapter file parses. The first 12 Takei sections are shared with [the upstream chromatin work](../../29_takei/README.md). This check is separate from real-data equivalence tests. [Run log](../../logs/rna/check_reading_paths.19.log).


## GST measurements and gene comparisons

See [65g real-data evidence](65_gst.md) for the [measurement and age chapter](../../65_gst_runs/README.md), [early genotype comparisons](../../65_gst_young/README.md) and [normalization](../../65_gst_scale/README.md). It links both the original and corrected endpoint checks, the precise model environments and the separate handoffs from the independently regenerated genomic tracks.


The [GST gene and pooled-signal review](65_gene_checks.md) covers the assignment and overlap definitions, hidden baseline model ranks and the independent pooled CAC recount. Its [chapter](../../65_gst_genes/README.md) includes corrected genomic assignments, ordered selections and both original AUC diagnostics.

The [local GST evidence](65_local_checks.md) reproduces the original and corrected gene-body estimates, narrower-assignment sensitivities and report-level checks over the endpoint and H2AK119ub exposure tables. See [65ge](../../65_gst_exposure/README.md).

[The ChIPseeker comparison](94_chipseeker.md) covers the input workbook identities and genomic location sensitivity analyses in [94c](../../94_chipseeker/README.md).

[The normalization review](94_scale_review.md) connects the independent 10 and 15 kb estimators, sensitivity to scale assumptions and archived literature evidence to [94n](../../94_scale_review/README.md).

[The granule and shared-age evidence](69_granule.md) links every stage of [69gd](../../69_granule_dna/README.md) and [69at](../../69_age_transfer/README.md) from the retained raw probes and full events through the two independent chemical decompositions, figure and report-level checks.

[The meeting-slide checks](97_rna.md) connect both versions of the RNA and GST discussion with [97r](../../97_rna_discussion/README.md), including the annotated CAC comparison.

[62j](../../62_mixture_critique/section_62j_public_sources.R) was repeated from a separate archived ENA run-file report and SRA XML, also used by [69gd01](../../69_granule_dna/section_69gd01_libraries.R). All eight ENA rows and all sixteen FASTQ identifiers, file sizes and MD5 strings agree. File content cannot be checked from a metadata checksum alone. The printed ENA SRA byte-size field is missing. The [49 comparisons](62j.tsv) passed, including the logged missing values. All six [regenerated tables](../../logs/rna/62j_unchanged.1.log) are byte identical to the [earlier joined-input calculation](../../index.html#dir/verification/rna/iterations/62j_before_ena), leaving downstream inputs unchanged. [Run](../../logs/rna/62j.2.log) · [Check](../../logs/rna/check_62j.2.log).

[The discussion evidence](97_explanations.md) distinguishes the observed gene, window and strand contrasts in [97ex](../../97_explanations/README.md) from paper labels and four-mean examples. One [valleys range label](../../97_explanations/historical/summit_label_impact.tsv) changes by 0.01 point after direct rounding.

[Embedded calculations](embedded.md) include the complete project RNA selection, the earlier Salmon import alternatives, the UBC marker choice and the P13 SAF construction.

[Earlier programs](history.md) cover seven archived objects, the failed intron assertion, older atlas branches, three caption edits and the difference between an empty SNP flank table and a B6 call.
