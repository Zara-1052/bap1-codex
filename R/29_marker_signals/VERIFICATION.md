# Checks for H3K27me1 comparisons

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_marker_signals/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Science and reading order](README.md) · [Original design](../../investigations/polycomb/me1_design.md) · [Original timing comparison](../../investigations/polycomb/timing.md)

Use a new private `BAP1_MARKER_REPLAY` directory below `TMPDIR` in the translation workspace. For `counts`, set `BAP1_UB_REPLAY` to the directory from [the H2AK119ub replay](../29_coding/UB_REPLAY.md). Use a distinct new path for `BAP1_SIZE_REPLAY`. The replay programs read original inputs in place and write only new files under those private paths. The R analysis files read independently regenerated counts and panels. The commands assume mariner_env Rscript.

```bash
export BAP1_MARKER_REPLAY="$TMPDIR/marker_check_new"
export BAP1_SIZE_REPLAY="$TMPDIR/size_check_new"
export MARINER=/data2/codex/work/environments/mariner_env
astra=/data2/codex/work/environments/astra/bin/python
BAP1_MARKER_STEP=grids "$astra" verification/chromatin/replay_29ms.py
BAP1_MARKER_STEP=forecast "$astra" verification/chromatin/replay_29ms.py
BAP1_MARKER_STEP=counts "$astra" verification/chromatin/replay_29ms.py
"$astra" verification/chromatin/replay_29ms15.py
Rscript verification/chromatin/check_29ms01_04.R
Rscript verification/chromatin/check_29ms05_06.R
Rscript verification/chromatin/check_29ms07_09.R
Rscript verification/chromatin/check_29ms10_11.R
Rscript verification/chromatin/check_29ms12_14.R
Rscript verification/chromatin/check_29ms15_18.R
```

- [29ms01–04](../logs/chromatin/check_29ms01_04.1.log) compare every 50 bp count via 80 whole-vector digests, 189,772,496 cells in all. Pearson sums over millions of bins allow an absolute error of 10⁻¹⁰. The largest observed discrepancy is 1.55 × 10⁻¹². Every direction and coverage count agrees. The [site handoff · EC2 preview](../index.html#file/29_marker_signals/tables/me1_proxy_sites_decimal.tsv.gz) preserves the original binary32 display precision independently of [the full-precision inputs · EC2 preview](../index.html#file/29_marker_signals/tables/me1_proxy_sites.tsv.gz).
- [29ms05–06](../logs/chromatin/check_29ms05_06.1.log) verify 1,188,000 individual counts and CPM measurements exactly. All 1,720 effects and 14,620 sample values match. The additional H2AK119ub results use the [isolated ub source path](../logs/chromatin/replay_29ub.sides.1.log). Missing upstream reads limit what can be inferred from the retained templates.
- [29ms07–09](../logs/chromatin/check_29ms07_09.2.log) recover [233,040 exact split assignments](../verification/chromatin/fields/29ms08_members.tsv). [29ms10–11](../logs/chromatin/check_29ms10_11.2.log) add [1,197,504 K36 assignments](../verification/chromatin/fields/29ms11_members.tsv), all unchanged. The [original replay](../logs/chromatin/replay_29ms.forecast.1.log) includes both the Bap1 and normal panels. The first 29ms10–11 check reused a helper name as a directory and stopped before testing model outputs.
- [29ms12–14](../logs/chromatin/check_29ms12_14.3.log) confirm all [2,875,824 selections](../verification/chromatin/fields/29ms13_members.tsv), exact model terms, each positive-weight indicator and all 400 estimates. The largest individual mass difference is 8.24 × 10⁻¹⁵. The first two 29ms14 attempts passed sample IDs to the reserved data.table key argument. The final version labels that column after row assembly.
- [The assignment checks](../verification/chromatin/compare_29ms.R) allow 2 × 10⁻¹⁰ on each mass for differences in logistic iteration criteria. Propagated quantities use that bound plus 2 × 10⁻⁸ relative, with exact sign checks on scientific contrasts and interval endpoints. In 29ms07–09, 209 residual signs differ at zero for covariates explicitly balanced in the design. The analogous counts in the acetylation, dual and triple models are 20, 140 and 221. The largest of these discrepancies has magnitude below 5.55 × 10⁻¹³. Examples include [acetylation](../verification/chromatin/fields/29ms13_ac_terms_directions.tsv) and [the extended terms](../verification/chromatin/fields/29ms13_triple_terms_directions.tsv).
- [29ms15–18](../logs/chromatin/check_29ms15_18.1.log) verify 14 masks, every rank and 149,520 gene weights. The [902 comparisons](../verification/chromatin/fields/29ms16_all_draws.tsv) cover each statistic and all 4,000 chromosome draws before calculating intervals, with a maximum discrepancy of 9.52 × 10⁻¹⁴. Seven residual signs differ below 1.27 × 10⁻¹⁴ at a balanced zero. Fitted-probability warnings in three logistic models change no indicator of positive weight. The [independent replay](../verification/chromatin/replay_29ms15.py) checks the actual multinomial draws and the 1,216 integer matrices, including 14,121,600 thinned counts. The reproducibility check regenerates the original random streams and does not rely on matching seeds alone.

