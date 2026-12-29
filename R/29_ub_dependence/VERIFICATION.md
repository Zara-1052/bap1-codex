# Four-arm measurement checks

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_ub_dependence/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The original versions are [the first attempt](../../investigations/polycomb/earlier/cross_first), [the amended outcome program](../../investigations/polycomb/code/cross_outcomes.py) and the [direct exposure comparison](../../investigations/polycomb/code/flat_groups.py). The generated comparison starts from measured source panels, fresh P12 pairs, retained adult fragments and the new masks. Missing upstream FASTQs are documented in [chapter 20](../20_fragments/README.md).

| Analysis | Evidence |
|---|---|
| [Eligibility and fragment count verification](../verification/chromatin/check_29x01_02.R) | [Every position in six cohorts](../logs/chromatin/check_29x01_02.1.log), identical stored single-precision summaries, 294,144 count rows across four methods, two ages and two widths. All 16 depth and library records match. |
| [Site weights and support](../verification/chromatin/check_29x03_05.R) | [231 original-design fits, 111 earlier fits and 320 quantitative exposures](../logs/chromatin/check_29x03_05.1.log), including the 17 unsupported designs. All [individual assignments](../verification/chromatin/29x03_all_rotations.tsv) agree. The largest refined probability differences are 1.49 × 10⁻¹⁵ and 1.46 × 10⁻¹⁵. |
| [Earlier outcome comparison](../verification/chromatin/check_29x04_history.R) | [144 direct comparisons and 768 library rows](../logs/chromatin/check_29x04_history.1.log) after restoring the within-group index. Original SciPy refinement changes the pooled weights by at most 4.60 × 10⁻¹⁰. [The largest adult shift](../verification/chromatin/29x04_solver_impact.tsv) is 4.77 × 10⁻⁹. |
| [Readouts and aggregate checks](../verification/chromatin/check_29x06_09.R) | [All 372 site-class and 234 quantitative effects](../logs/chromatin/check_29x06_09.1.log), including alternate scales, independent group-mean reductions and all split-specific values. The [numerical trace · plain TSV](../reading/tables/verification/chromatin/29x03_optimizer_comparison.tsv) separates native R convergence and refinement from SciPy diagnostics. |
| [Plotting values](../verification/chromatin/check_29x10_11.R) | [168 exposure observations](../logs/chromatin/check_29x10_11.1.log), 24 paired contrasts and six sensitivity rows checked. Both label versions were inspected alongside the [original figure](../../investigations/polycomb/figures/flat.pdf). |

All eligibility and discrete decisions must match. Probability and measurement bounds are 10⁻⁹, adding 10⁻¹⁰ relative for effective size and large sums. Interval bounds are 10⁻⁸, with sign checks. The pre-refinement solver accepted standardized imbalance below 10⁻⁶. The comparison uses that criterion for early moments and derived values and 10⁻⁷ for probabilities. Termination codes are solver-specific. A separate [source run](../logs/chromatin/replay_29x.2.log) recovers the original statuses and the failed row-index check. The [isolated restored join](../logs/chromatin/replay_29x_first.1.log) has no archived estimate because the old program stopped. The source and R computations use the same native multinomial routine previously checked in [29mr03](../logs/chromatin/check_29mr03_06.3.log).

From `research/R`, use an empty path named by `BAP1_CROSS_REPLAY` in a private EC2 `TMPDIR`, astra Python and mariner_env R. Start with the generated section outputs, then run the comparisons in order.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python verification/chromatin/replay_29x.py
python verification/chromatin/replay_29x_first.py
Rscript verification/chromatin/check_29x01_02.R
Rscript verification/chromatin/check_29x03_05.R
Rscript verification/chromatin/check_29x04_history.R
Rscript verification/chromatin/check_29x06_09.R
Rscript verification/chromatin/check_29x10_11.R
```

Section logs

[01](../logs/chromatin/29x01.2.log) · [02](../logs/chromatin/29x02.2.log) · [03](../logs/chromatin/29x03.1.log) · [04](../logs/chromatin/29x04.1.log) · [05](../logs/chromatin/29x05.2.log) · [06](../logs/chromatin/29x06.1.log) · [07](../logs/chromatin/29x07.1.log) · [08](../logs/chromatin/29x08.1.log) · [09](../logs/chromatin/29x09.1.log) · [10](../logs/chromatin/29x10.1.log) · [11](../logs/chromatin/29x11.1.log)

