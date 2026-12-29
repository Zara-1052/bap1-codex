# Checking transfer to unseen genes

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_me1_prediction/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [study](README.md) begins with [measured coding pieces · EC2 preview](../index.html#file/29_coding/tables/coding_segments.tsv.gz), the original full mm10 FASTA, independent 02b plotting signals, the reconstructed [library data](../29_coding/tables/libraries.tsv), [measured RNA](../10_rna/README.md) and [the matched P7 contacts · EC2 preview](../index.html#file/29_contacts/tables/p7_contacts.rds). Fragment processing is limited by missing FASTQs as documented in [20](../20_fragments/README.md). The prediction and example replays use supplied upstream measurements or the isolated H2AK119ub extension.

| Check | Result |
|---|---|
| [Original feature matrix](../verification/chromatin/check_29mp01.R) | [17,936 genes](../logs/chromatin/check_29mp01.1.log), exact integer feature numerators and all five input receipts checked. Also verified against 14,424 complete genes at 12 tracks in [the calculation](../logs/chromatin/29mp01.1.log). |
| [Predictor and block checks](../verification/chromatin/check_29mp02.R) | [Four panels](../logs/chromatin/check_29mp02.2.log), including all 87,466 expanded within-gene assignments, 1,366 effects and 9,340 library contrasts. [Twenty signs](../verification/chromatin/29mp02_signs.tsv) among constrained marker means differ by at most 3.34 × 10⁻¹⁶ at zero. No interval conclusion changes. |
| [Selections and predictions](../verification/chromatin/check_29mp03_04.R) | [1,308 models](../logs/chromatin/check_29mp03_04.3.log) in the four stages. [All 8,114,220 held values](../verification/chromatin/29mp04_all_models.tsv) agree within 1.46 × 10⁻¹². The largest summary discrepancy is 1.02 × 10⁻¹³. Compared the full predictor lists, exact keys and held samples, 5,000 chromosome draws, signs and split decisions. |
| [Formula and count checks](../verification/chromatin/check_29mp05_06.R) | [45 score comparisons](../logs/chromatin/check_29mp05_06.1.log), all 2,902 count-derived high and low assignments and 18 contrast estimates. |
| [Figure values](../verification/chromatin/check_29mp07_08.R) | [18,803 scatter rows](../logs/chromatin/check_29mp07_08.1.log), all 20 deciles, 4 quarters and 4 prediction intervals. Both label sets and the [original figure](../../investigations/polycomb/figures/methyl_genes.pdf) inspected for order, group names, scales and limits. |
| [Example genes](../verification/chromatin/check_29mp09_11.R) | [139 positions, two P7 hits, six assays](../logs/chromatin/check_29mp09_11.3.log), including all 48 candidates and both initial and optional model profiles. Stored short plotting-track decimals compare exactly as float32. |

The initial analysis has 293 models and archived outputs. Later `ub`, `normal` and `all` stages are inspected in the [source](../../investigations/polycomb/code/me1_prediction.py) and checked by isolated execution. Only `initial` and `all` have a separate source R refit. The [earlier verifier](../../investigations/polycomb/earlier/me1_verify/me1_verify_initial.R) attempted to select a missing log measured-length field. [Replaying it](../logs/chromatin/replay_29mp.initial.1.log) recovers the failure. The correction adds [11,509 log widths · EC2 preview](../index.html#file/29_me1_prediction/tables/restored_length.tsv.gz), allowing the complete validation without altering any predictions. The [earlier plot](figures/methyl_genes_earlier.pdf) changed annotation placement and labels only.

The first translated block roster retained correct IDs and weights but [used subset-relative indices · EC2 preview](../index.html#file/verification/chromatin/29mp03_initial_row_index.tsv.gz). Absolute positions are now checked directly. A table column shadowed the intended split change [in the first gene matrix](../verification/chromatin/29mp02_first_disagreement.tsv). A separate decimal handoff restored the exact overlap fraction. The [initial comparison](../logs/chromatin/check_29mp02.1.log) and [52 affected prediction summaries](../verification/chromatin/29mp04_split_correction.tsv) refer to superseded R work. The prediction checks use corrected and rerun sections. The first locus extraction [used only coding genes](../verification/chromatin/29mp09_initial_check.tsv) in its two intergenic indicators. The final analysis uses all vM25 biotypes. The printed K36 median was restored at its actual single precision. Both changes were rechecked through all example-gene summaries.

Original model refits allowed 10⁻⁷ discrepancies. Prediction and interval checks require 10⁻⁸, with 10⁻⁷ on original-scale coefficients, 10⁻⁹ on errors, 10⁻¹⁴ on row weights and exact inclusion criteria. The regenerated NumPy multinomial draws match all 95,000 cells for each stage in their original chromosome order. They resample complete chromosomes after the fit.

## Repeating the evidence

Run from `research/R` with mariner_env R and astra Python. The 29mp01 pass used `BAP1_WORKERS=3` and the fresh 02b grid in `BAP1_BINS`. The model pass used four workers. Section logs in numeric order are [01](../logs/chromatin/29mp01.1.log) · [02](../logs/chromatin/29mp02.2.log) · [03](../logs/chromatin/29mp03.3.log) · [04](../logs/chromatin/29mp04.3.log) · [05](../logs/chromatin/29mp05.1.log) · [06](../logs/chromatin/29mp06.1.log) · [07](../logs/chromatin/29mp07.1.log) · [08](../logs/chromatin/29mp08.1.log) · [09](../logs/chromatin/29mp09.2.log) · [10](../logs/chromatin/29mp10.2.log) · [11](../logs/chromatin/29mp11.3.log).

Use a fresh directory named by `BAP1_MP_REPLAY` below a writable private `TMPDIR`, and complete the separate [ub replay](../29_coding/UB_REPLAY.md) first. The two [prediction](../verification/chromatin/replay_29mp.py) and [site](../verification/chromatin/replay_29mp_paper.py) replay programs redirect all output before executing any model.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for phase in initial all normal ub
do
  BAP1_MP_STEP=$phase python verification/chromatin/replay_29mp.py
done
BAP1_MP_STEP=paper python verification/chromatin/replay_29mp_paper.py
Rscript verification/chromatin/check_29mp01.R
Rscript verification/chromatin/check_29mp02.R
Rscript verification/chromatin/check_29mp03_04.R
Rscript verification/chromatin/check_29mp05_06.R
Rscript verification/chromatin/check_29mp07_08.R
Rscript verification/chromatin/check_29mp09_11.R
```

[Initial replay](../logs/chromatin/replay_29mp.initial.1.log) · [H2AK119ub extension](../logs/chromatin/replay_29mp.ub.1.log) · [Normal reference](../logs/chromatin/replay_29mp.normal.1.log) · [Both](../logs/chromatin/replay_29mp.all.1.log) · [Candidate loci](../logs/chromatin/replay_29mp_paper.1.log)

