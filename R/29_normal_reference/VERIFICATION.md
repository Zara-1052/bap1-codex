# Normal reference evidence

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_normal_reference/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

## Submitted measurements and age thresholds

[Supplement log](../logs/chromatin/29no01.2.log) · [Threshold log](../logs/chromatin/29no02.2.log) · [Table check](../verification/chromatin/check_29no01_02.R) · [Table results](../logs/chromatin/check_29no01_02.1.log)

The checks require identical worksheet order, file hashes, names, missingness, coordinate rows, integer counts and cutoff decisions. Floating worksheet values allow 10⁻¹² plus 10⁻¹⁴ relative for Excel and TSV decoding. Maximum difference was 4.45 × 10⁻¹⁶. The independent [site check](../verification/chromatin/check_29no02_sites.R) compares individual IDs, missing estimates, infinities and signs relative to −1, 0 and +1 for [317,939 outcomes](../logs/chromatin/check_29no02_sites.1.log) with the 10⁻⁸ model tolerance used for 29c13. All decisions agree and the largest discrepancy is 2.14 × 10⁻¹⁴. The separate [original calculation](../../investigations/polycomb/code/normal_thresholds.py) uses the retained measurements. Its [isolated replay](../logs/chromatin/replay_29no.1.log) records the rows entering each summary.

Run the following from `research/R` in the EC2 environments with a private TMPDIR and `BAP1_NORMAL_REPLAY` naming a fresh private directory.

```bash
python -B verification/chromatin/replay_29no.py
Rscript verification/chromatin/check_29no01_02.R
Rscript verification/chromatin/check_29no02_sites.R
```


## Links, rates and age comparisons

The R calculations use locally regenerated GENCODE coding measurements, the independent normal libraries and the observed Bap1 libraries. The separate [isolated source run](../verification/chromatin/replay_29normal.py) starts from the original gene, block and summit count tables. It captures ranks, matrices, unrounded per-rotation masses and model inputs. The retained sequence of analyses begins at the available paired fragments for the normal reference. It cannot establish agreement upstream of those fragments. See [the library crosswalk](../29_coding/section_29c09_library_key.R). No new source transfer was made.

| Check | Evidence |
|---|---|
| [03–04 · Named and anonymous rows](../verification/chromatin/check_29no03_04.R) | [All worksheet memberships](../logs/chromatin/check_29no03_04.1.log), 11,992 gene links, all [population ranks](../verification/chromatin/29no04_ranks.tsv), 213 comparisons and 4,047 fold diagnostics. The [earlier program](../../investigations/polycomb/earlier/residue_sources/parmar_check.py) returned identical measurements and associations before the extra overlap counts. |
| [05–08 · Profiles](../verification/chromatin/check_29no05_08.R) | [1,229,508 counts and densities](../logs/chromatin/check_29no05_08.1.log) and 4,337,172 transformed values matched exactly. All [60,480 covariance entries](../verification/chromatin/29no05_08_levels.tsv), 5,040 slope estimates, 2,016 library coefficients and 252 effects checked. No cutoff change. |
| [09 · Matching terms and support](../verification/chromatin/check_29no09.R) | [All 3,375,308 unstandardized design entries](../logs/chromatin/check_29no09.2.log) exact, including [long genes](../verification/chromatin/29no09_long.tsv) and [sites](../verification/chromatin/29no09_sites.tsv). All 118 accepted sets and 50 exclusions identical. Largest mass difference 1.34 × 10⁻¹⁴. |
| [09b–12 · Effects and failure diagnosis](../verification/chromatin/check_29no09b_12.R) | [108,618 pooled records, 192 chromatin effects, 18 RNA effects and 219 event summaries](../logs/chromatin/check_29no09b_12.1.log). All effect signs and interval decisions match. [Native and historical diagnostics](../verification/chromatin/29no09b_solver.tsv) for each rejected model. |
| [13–15 · Direct fits](../verification/chromatin/check_29no13_15.R) | [180 projection and 18 matched gene refits, 57,024 directly decoded site counts and 27 site refits](../logs/chromatin/check_29no13_15.1.log). All 54 age-pair estimates agree. |
| [16–19 · Source and age figures](../verification/chromatin/check_29no16_19.R) | [63 association combinations, 15,419 point and group identities and the entire age figure](../logs/chromatin/check_29no16_19.1.log). [Earlier assertion stop](../../investigations/polycomb/logs/normal_published_check.log), [corrected check](../../investigations/polycomb/logs/normal_figure_check.log), [previous caption](../../investigations/polycomb/earlier/normal/plot_normal_source.py) and [current caption](../../investigations/polycomb/code/plot_normal_source.py). Inspected both titles and all four age panels against the original figures. |

**Numerical bounds.** Require exact decisions and discrete keys. Gene densities and projection matrices allow 10⁻¹⁰, correlations and probabilities 10⁻⁹ and interval and regression comparisons 10⁻⁸. For mean squared errors and effective sizes add 10⁻¹⁰ relative to account for scale. The largest fold difference, 1.50 × 10⁻⁸, occurs on the squared-error scale. No cutoff moved. The [first design check](../logs/chromatin/check_29no09.1.log) found last-bit discrepancies from reading full-precision rather than historical text-format values. [The earlier record](../index.html#dir/verification/chromatin/no09_first) preserves those estimates. Returning to the retained-base numerators and original decimal handoffs recovered identical design values before all outcome runs.

**Unsupported fits.** Both solvers rejected the same 50 long-gene specifications. At normal P12 index 2 and P94 index 1, on the rank scale, the native solver flags imbalance for `normal_P63` while the source solver reports separation at iteration 28. For `normal_P78` they give maximum standardized differences of 1.317 and 1.338. Neither passes the 10⁻⁵ limit. Repeating the original likelihood routine on independently formed R matrices recovered all 45 separations, three balance errors and two concentration failures. The failed models contribute no weights to any estimate.

Start the separate comparison with a fresh `BAP1_NORMAL_CHECK` in private EC2 scratch, astra Python, mariner_env R and single-threaded BLAS. These commands assume the section outputs already exist.

```bash
python -B verification/chromatin/replay_29normal.py
Rscript verification/chromatin/check_29no03_04.R
Rscript verification/chromatin/check_29no05_08.R
Rscript verification/chromatin/check_29no09.R
Rscript verification/chromatin/check_29no09b_12.R
Rscript verification/chromatin/check_29no13_15.R
Rscript verification/chromatin/check_29no16_19.R
```

[Source run](../logs/chromatin/replay_29normal.1.log) and section logs

[03](../logs/chromatin/29no03.1.log) · [04](../logs/chromatin/29no04.1.log) · [05](../logs/chromatin/29no05.1.log) · [06](../logs/chromatin/29no06.1.log) · [07](../logs/chromatin/29no07.1.log) · [08](../logs/chromatin/29no08.1.log) · [09](../logs/chromatin/29no09.2.log) · [09b](../logs/chromatin/29no09b.1.log) · [10](../logs/chromatin/29no10.1.log) · [11](../logs/chromatin/29no11.1.log) · [12](../logs/chromatin/29no12.1.log) · [13](../logs/chromatin/29no13.1.log) · [14](../logs/chromatin/29no14.3.log) · [15](../logs/chromatin/29no15.2.log) · [16](../logs/chromatin/29no16.2.log) · [17](../logs/chromatin/29no17.2.log) · [18](../logs/chromatin/29no18.1.log) · [19](../logs/chromatin/29no19.2.log)
