# Profile and model comparisons

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_k36_context/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The first five sections compare [the completed spatial study](../../investigations/polycomb/code/k36_overlap.py) and [its context check](../../investigations/polycomb/code/k36_profile_counts.py). The next four compare new runs of the [planned predictor](../../investigations/polycomb/code/propensity.py) and [R checker](../../investigations/polycomb/code/propensity_verify.R). The archived four-arm matrix and raw measurements are read only by the source replay. R uses the independently assembled [29l3 panel](../29_polycomb/section_29l3_complete_site_matrix.R), [29c11 counts](../29_coding/section_29c11_direct_counts.R) and other linked chapter inputs. Earlier missing FASTQs remain upstream of this comparison.

| Check | Evidence |
|---|---|
| [Profile and rank identities](../verification/chromatin/check_29kc01_02.R) | [104,844 rows](../logs/chromatin/check_29kc01_02.1.log), both [rank vectors](../verification/chromatin/29kc01_ranks.tsv) exact throughout. Largest value difference 1.42 × 10⁻¹⁴, 24 correlations and intervals within 2.23 × 10⁻¹⁶. |
| [Assignment, context and effects](../verification/chromatin/check_29kc03_05.R) | [288 supported fits](../logs/chromatin/check_29kc03_05.1.log), [684,288 assignments](../verification/chromatin/29kc03_assignments.tsv) with largest probability difference 1.16 × 10⁻¹⁵. [Solver diagnostics · plain TSV](../reading/tables/verification/chromatin/29kc03_optimizer_comparison.tsv) distinguish native and source refinement. Matched 1,560 effects, 2,816 library records and 128 event comparisons. |
| [New prediction runs](../verification/chromatin/check_29kc06_08.R) | [1,083,456 forecasts](../logs/chromatin/check_29kc06_08.1.log) within 6.38 × 10⁻¹⁴, 102,372 slopes, every chromosome draw and all [ranks and screened sets](../verification/chromatin/29kc08_selections.tsv) identical. All 228 evaluations, 684 event rates and 240 model extensions agreed. |
| [Validator replay and correction](../verification/chromatin/check_29kc09.R) | [Both source failures](../logs/chromatin/replay_29kc_refit.2.log) and [228 corrected refits](../logs/chromatin/check_29kc09.1.log). The first run stopped on [the normal stage](../logs/chromatin/replay_29kc_refit.1.log). [Corrected source and native results](../verification/chromatin/29kc09_original_and_native.tsv). |

The [source input table](../../investigations/polycomb/code/propensity.py) prints several single-precision fields using the shortest decimal that restores their stored values. The refit read those tokens directly as doubles. This changes the reconstructed predictors. Both original checks stop on the sequence-only model with maximum error 7.25 × 10⁻⁸ over 4,752 scores, beyond the stated 10⁻⁸ limit. The first affected site in that model is ub_1. The largest deviation is at ub_204. The [input comparison](tables/prediction/refit_input_precision.tsv) restores the original field types before regression. Continuing the old calculation as a diagnostic gives 237,870 and 180,846 predictions over the limit. Maximum Q² shift is 1.18 × 10⁻⁹. All AUCs, selected sets and peak counts remain unchanged. This corrects the independent validator alone.

Discrete results require exact agreement. Independent log and correlation calculations use 10⁻¹⁰, refined masses and individual forecasts 10⁻⁹ and aggregate errors or fitted intervals 10⁻⁸. Effective sizes allow an additional 10⁻¹⁰ relative error. Source solver statuses are compared separately. The field records under [verification/chromatin/fields](../index.html#dir/verification/chromatin/fields) use prefixes 29kc.

For the isolated replay start at `research/R` with astra Python and mariner_env Rscript, a private TMPDIR, a fresh BAP1_CONTEXT_REPLAY and the 29c19 UB recount at BAP1_UB_REPLAY. After executing sections 01–09 run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python verification/chromatin/replay_29kc.py
python verification/chromatin/replay_29kc_refit.py
Rscript verification/chromatin/check_29kc01_02.R
Rscript verification/chromatin/check_29kc03_05.R
Rscript verification/chromatin/check_29kc06_08.R
Rscript verification/chromatin/check_29kc09.R
```

[Source replay](../logs/chromatin/replay_29kc.1.log) and section logs

[01](../logs/chromatin/29kc01.1.log) · [02](../logs/chromatin/29kc02.1.log) · [03](../logs/chromatin/29kc03.1.log) · [04](../logs/chromatin/29kc04.1.log) · [05](../logs/chromatin/29kc05.1.log) · [06](../logs/chromatin/29kc06.1.log) · [07](../logs/chromatin/29kc07.1.log) · [08](../logs/chromatin/29kc08.1.log) · [09](../logs/chromatin/29kc09.1.log)
