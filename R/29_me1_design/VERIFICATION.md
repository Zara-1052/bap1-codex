# Measurement and source checks

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_me1_design/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [chapter](README.md) has two independent starting points. The sequencing route begins at generated interval counts from [the paired-fragment analysis](../29_coding/README.md). The graphical route begins at the original three SVG pairs and the Illustrator file's PDF layer. Neither route recovers an absent laboratory invocation of DiffBind or the deleted FASTQs. The v2 correspondence uses the released table, with 22 calls outside the 780 autosomal ones. The genotype comparison uses autosomes only.

| Verification | Evidence |
|---|---|
| [Count designs and native vectors](../verification/chromatin/check_29md01_05.R) | [726,068 edgeR and 148,516 DESeq2 rows](../logs/chromatin/check_29md01_05.1.log) agree with the unrounded isolated source values. Both normalizations recover all 24 labelings and 48 call totals. The per-ID adjusted P values were checked separately at 10⁻¹⁰ relative precision with exact missingness, signs and thresholds. All 38,340 vectors, 92 word boxes, 24 PCA circles and 19,744 heatmap paths match exactly. |
| [Axis and PCA checks](../verification/chromatin/check_29md06_10.R) | [All source symbol IDs](../logs/chromatin/check_29md06_10.3.log) agree at the original tolerance. The component proof, all-color correspondence, 96 PCA variants, 768 scores, 448 sample-pair comparisons and 36 independent projection rows pass. The largest PCA-score gap is 2.33 × 10⁻¹⁰ for the raw linear variant. |
| [Collection and package checks](../verification/chromatin/check_29md11_14.R) | [11,027 omitted-library records](../logs/chromatin/check_29md11_14.2.log), 48 paired models, 160 validation rows and 80 signed direction summaries agree. All 439 candidate DiffBind statement hashes and five constants agree with the historical excerpts. |
| [Figure and provenance](../verification/chromatin/check_29md15_21.R) | [17,302 measured genes](../logs/chromatin/check_29md15_21.2.log) with 1,538 occupied hexagons, all 72 exon rows, 9,026 path segments and 22,792 signal rows. All 342 browser-profile tests, 480 native grid comparisons and 40 mixture fits agree. [The historical step display](tables/path_steps.tsv) has no positive step in 13 of 24 traces. Absolute widths restore those summaries without changing any coordinate. |
| [Corrected axes and unit](../verification/chromatin/check_29md22.R) | [Seven mitochondrial rows and 802 MA points](../logs/chromatin/check_29md22.1.log) independently compared. Gain frequency is 2.2313% vs 2.2321%, loss frequency 1.6759% vs 1.6765%. Neither changes at the printed precision. |

The [original interruptions](../../investigations/polycomb/logs/interrupted_raw.txt) include a redundant global bipartite sweep. The full ordered proof completed at the first 0.0015-point bound. The early sweep and its source replay both slowed after reaching full cardinality and were stopped. For every wider tolerance, [29md07b](section_29md07b_global_assignment.R) counts all edges and verifies every link of the first complete matching. No larger matching exists. This recovers the original statistic without recomputing a new permutation the script would discard. Only the first complete permutation is compared for each panel. The [alternative permutation · plain TSV](../reading/tables/29_me1_design/tables/figure_B_reassigned.tsv) demonstrates ambiguity in row identities.

[Earlier source execution](../logs/chromatin/replay_29md_earlier.5.log) reproduced the contig-assertion failure, path-concatenation failure, collision between the unique field and method, and relative-error assertion at the coding P63 mean. The source replaced this with a 10⁻¹² absolute check and set contrasts within that bound to zero. The [raw direction summaries](tables/me1_coding_directions_without_ties.tsv) gave the same directional counts after correction. Shape registration and browser comparison use the original shortest-decimal handoff. The first translation had swapped [two indistinguishable vector IDs](../verification/chromatin/29md07_initial_disagreement.tsv) and introduced an approximately 10⁻⁸ bp median distance discrepancy [in trace matching](../verification/chromatin/29md18_precision.tsv). Both were rechecked after restoring that handoff. Candidate profile matching does not establish which control library the historical me3 file represents.

## Reproduction

Use the plain R commands in the sections from `research/R`, with single-threaded BLAS. [29md04](section_29md04_independent_model.R) and [29md14](section_29md14_diffbind_defaults.R) use the installed joint_state Rscript. Set private HOME, R_USER, R_LIBS_USER and XDG cache, data and configuration directories under the translation workspace for package inspection. Other sections use mariner_env R. NumPy supplies source-compatible numerical primitives, PyMuPDF decodes [the page](read_vector_pdf.py), and scipy.spatial supplies nearest-neighbor support. The matching criteria, coordinate maps, weights and statistical decisions are in R. [29md20](section_29md20_me3_identity.R) used two workers, the 02b `BAP1_BINS` and 20b `BAP1_PAIR_DIR`. The final, earlier and corrected-unit figures were visually checked against the corresponding source evidence.

Section logs in numeric order

[01](../logs/chromatin/29md01.1.log) · [02](../logs/chromatin/29md02.1.log) · [03](../logs/chromatin/29md03.1.log) · [04](../logs/chromatin/29md04.1.log) · [05](../logs/chromatin/29md05.1.log) · [06](../logs/chromatin/29md06.3.log) · [07](../logs/chromatin/29md07.3.log) · [07b](../logs/chromatin/29md07b.3.log) · [08](../logs/chromatin/29md08.1.log) · [09](../logs/chromatin/29md09.1.log) · [10](../logs/chromatin/29md10.1.log) · [11](../logs/chromatin/29md11.1.log) · [12](../logs/chromatin/29md12.1.log) · [13](../logs/chromatin/29md13.2.log) · [14](../logs/chromatin/29md14.1.log) · [15](../logs/chromatin/29md15.3.log) · [16](../logs/chromatin/29md16.3.log) · [17](../logs/chromatin/29md17.1.log) · [18](../logs/chromatin/29md18.2.log) · [19](../logs/chromatin/29md19.2.log) · [20](../logs/chromatin/29md20.2.log) · [21](../logs/chromatin/29md21.1.log) · [22](../logs/chromatin/29md22.2.log)

For verification set `BAP1_ME1_REPLAY` and `BAP1_MD_HISTORY` to new destinations under a private EC2 `TMPDIR`, and `BAP1_LAB_R` to the Rscript in joint_state. The model, earlier and hexagon comparisons run independently. Use astra Python for the two Python commands.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
Rscript verification/chromatin/replay_29md.R
python verification/chromatin/replay_29md_earlier.py
python verification/chromatin/replay_29md_hex.py
Rscript verification/chromatin/check_29md01_05.R
Rscript verification/chromatin/check_29md06_10.R
Rscript verification/chromatin/check_29md11_14.R
Rscript verification/chromatin/check_29md15_21.R
Rscript verification/chromatin/check_29md22.R
```

[Model replay](../logs/chromatin/29mdreplay.1.log) · [Earlier calculations](../verification/chromatin/replay_29md_earlier.py) · [Native matplotlib hexagon assignments](../logs/chromatin/replay_29md_hex.1.log)

