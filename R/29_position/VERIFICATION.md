# Position comparison evidence

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_position/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The original [reported study](../../investigations/polycomb/position_profiles.md) has `initial` results. The `normal`, `ub` and `all` optional comparisons below are new executions of code branches without preserved output tables. Use them separately from the published estimates.

| Calculation | Evidence |
|---|---|
| [01–02](../verification/chromatin/check_29ps01_02.R) | [330 effects, 31 interactions and 2,644 library rows](../logs/chromatin/check_29ps01_02.1.log) under the original and two additional exposure sets. [Pooled-ratio residual signs](../verification/chromatin/29ps01_conditioned_signs.tsv) differ only in constrained zeros below 5.24 × 10⁻¹⁴. |
| [03–06](../verification/chromatin/check_29ps03_06.R) | [684 fits, 278 constraints and 235 effects](../logs/chromatin/check_29ps03_06.2.log). All 52,236 pairs per stage and all decision thresholds checked. Three native GLM differences on exact ties retained in [the first comparison](../logs/chromatin/check_29ps03_06.1.log). |
| [06b–d](../verification/chromatin/check_29ps06_exact.R) | All [52,236 historical probabilities · EC2 preview](../index.html#file/29_position/tables/historical_pair_mass.tsv.gz) and [28 frequency rows](../logs/chromatin/check_29ps06_exact.1.log) recovered. The [common integer denominator check · plain TSV](../reading/tables/29_position/tables/collection_tie_proofs.tsv) finds 1,044 exact zeros over 29 gene-by-group cases. See [four places where the claim occurs](../verification/chromatin/29ps06_claims.tsv). |
| [07–08](../verification/chromatin/check_29ps07_08.R) | [72 selection checks and 57 independent refits](../logs/chromatin/check_29ps07_08.1.log), including both endpoints of every interval. |
| [09–11](../verification/chromatin/check_29ps09_11.R) | [107,300 historical assignments and 156,492 common assignments](../logs/chromatin/check_29ps09_11.2.log) including all first failures. The [first R implementation](../index.html#dir/verification/chromatin/iterations/29ps10_first) used a column in place of the validation vector in five tie summaries. Corrected and repeated through the response estimates. |
| [12–15](../verification/chromatin/check_29ps12_15.R) | [All switch classifications, 260,640 spacing assignments and 186 component effects](../logs/chromatin/check_29ps12_15.1.log), with the same sample and interval decisions. |
| [16–18](../verification/chromatin/check_29ps16_18.R) | [1,243,970 mapped counts exact](../logs/chromatin/check_29ps16_18.2.log). Verified 98 pooled adult controls, 27 available 29v estimates, 18 support decisions, 252 reduced-panel effects, 1,008 sample scores and 6,291 hypergeometric probabilities. |

### Scope and numerical checks

Independent GLM fits use absolute 10⁻¹⁰ for individual probabilities, 10⁻⁸ for balance, and 2 × 10⁻⁹ plus 10⁻¹⁰ relative for resampled estimates and large effective sizes. The independent count-based refits use the source's 10⁻⁸ check. IDs, masks, ties, exclusions and interval decisions are discrete. The source's strict day-specific sign in Cpe, Psme4 and Cop1 differed from native GLM arithmetic by up to 1.43 × 10⁻¹⁴ points. [06b](section_29ps06b_historical_signs.R) restores the original numerical path starting from the R selections. [06c](section_29ps06c_exact_ties.R) uses a numerical search only to identify candidates. Each correction requires exact zero in every pair under integer arithmetic. The verifier uses the original count tables and the product of denominators instead of reduced fractions. Six original nonzero values were mathematically tied. One affected a strict all-collections membership. All 27 other event rows were unchanged, including the pooled frequencies. This sign test feeds no figure or fitted age model.

Three P12 runs lack both complete placements, SRR37101607, SRR37101604 and SRR37101603. The 13 available mappings include the unmatched control SRR37101506. The [original plan](../../investigations/polycomb/code/mask_shares.py) assumes 16 complete runs. For the reduced cohort the [independent recount](../verification/chromatin/replay_29ps_mask.py) changes the sample check and limits prior comparisons to their available adult measurements, explicitly using the same four first-collection P12 and eight adult samples throughout. It preserves the selection rule, equal-width treatment, support and contrast. [Recount log](../logs/chromatin/replay_29ps_mask.1.log). Neither calculation establishes the result for both P12 collections.

### Reproduce the optional comparisons

Start in `research/R` with astra Python and mariner_env Rscript, single-threaded BLAS and a private TMPDIR. Use the generated roots from [29c19](../29_coding/UB_REPLAY.md), [29ms](../29_marker_signals/VERIFICATION.md), [29mp](../29_me1_prediction/VERIFICATION.md) and [29tk](../29_trimethyl/VERIFICATION.md). Set `BAP1_POSITION_REPLAY` and `BAP1_POSITION_MASK` to two fresh private directories. Only the reference comparison programs below need the replay directories. Run the numbered R analysis sections as indicated in the [chapter](README.md).

```bash
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
BAP1_POSITION_STEP=normal python -B verification/chromatin/replay_29ps.py
BAP1_POSITION_STEP=all python -B verification/chromatin/replay_29ps.py
for phase in normal ub all
do
  BAP1_POSITION_STEP="$phase" python -B verification/chromatin/replay_29pspre.py
done
python -B verification/chromatin/replay_29ps_history.py
python -B verification/chromatin/replay_29ps_mask.py
Rscript verification/chromatin/check_29ps_extension.R
Rscript verification/chromatin/check_29ps01_02.R
Rscript verification/chromatin/check_29ps03_06.R
Rscript verification/chromatin/check_29ps06_exact.R
Rscript verification/chromatin/check_29ps07_08.R
Rscript verification/chromatin/check_29ps09_11.R
Rscript verification/chromatin/check_29ps12_15.R
Rscript verification/chromatin/check_29ps16_18.R
```

[Normal positional replay](../logs/chromatin/replay_29ps.normal.1.log) · [All marker replay](../logs/chromatin/replay_29ps.all.1.log) · [First two failed scale programs and pre-failure estimates](../logs/chromatin/replay_29ps_history.1.log) · [Original earlier selection](../../investigations/polycomb/earlier/position_scales)

The [extended block comparison](../logs/chromatin/check_29ps_extension.1.log) covers [normal](../logs/chromatin/replay_29pspre.normal.1.log), [ub](../logs/chromatin/replay_29pspre.ub.1.log) and [all](../logs/chromatin/replay_29pspre.all.1.log). The 73 [sign differences](../verification/chromatin/29ps_extension_signs.tsv) occur only among mathematical zero estimates below 5.19 × 10⁻¹⁶. For the extra R inputs use `BAP1_BLOCK_STAGE=normal` and `BAP1_BLOCK_STAGE=ub` separately in 29c15–18. [Normal 15](../logs/chromatin/29c15.normal.1.log), [16](../logs/chromatin/29c16.normal.1.log), [17](../logs/chromatin/29c17.normal.1.log), [18](../logs/chromatin/29c18.normal.1.log). [Ub 15](../logs/chromatin/29c15.ub.1.log), [16](../logs/chromatin/29c16.ub.1.log), [17](../logs/chromatin/29c17.ub.1.log), [18](../logs/chromatin/29c18.ub.1.log).

### Section logs

[01](../logs/chromatin/29ps01.1.log) · [02](../logs/chromatin/29ps02.1.log) · [03](../logs/chromatin/29ps03.1.log) · [04](../logs/chromatin/29ps04.1.log) · [05](../logs/chromatin/29ps05.1.log) · [06](../logs/chromatin/29ps06.1.log) · [06b](../logs/chromatin/29ps06b.1.log) · [06c](../logs/chromatin/29ps06c.2.log) · [06d](../logs/chromatin/29ps06d.1.log) · [07](../logs/chromatin/29ps07.1.log) · [08](../logs/chromatin/29ps08.2.log) · [09](../logs/chromatin/29ps09.1.log) · [10](../logs/chromatin/29ps10.2.log) · [10b](../logs/chromatin/29ps10b.2.log) · [11](../logs/chromatin/29ps11.3.log) · [12](../logs/chromatin/29ps12.1.log) · [13](../logs/chromatin/29ps13.1.log) · [14](../logs/chromatin/29ps14.1.log) · [15](../logs/chromatin/29ps15.1.log) · [16](../logs/chromatin/29ps16.1.log) · [17](../logs/chromatin/29ps17.1.log) · [18](../logs/chromatin/29ps18.1.log)
