# 27x · What did the second H3K27me3 pair add?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/27_esc/THIRTEEN.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[The one-pair and two-pair estimates](figures/esc_pair_coverage.pdf) use the same active and intergenic windows. The H3K27me3 response is KO minus WT, comparing windows with higher versus lower H3K36me2 change. A negative log₂ ratio means a smaller relative H3K27me3 response in the higher group. This sensitivity uses the first 13 available profiles as proposed in the [earlier instructions](../29_protocol/section_29pr04c_sample_boundaries.R). The reported experiment had 14.

| Local adjustment, 50 kb | Pair 1 only | Pair 2 only | Reported pair mean |
|---|---:|---:|---:|
| WT-active | −0.019 | +0.009 | −0.005 |
| Intergenic | −0.209 | −0.149 | −0.179 |

[The 95% chromosome intervals](tables/thirteen/impact/pair_ratios.tsv) include zero for the active estimates. All three intergenic intervals exclude zero in the negative direction. The input-calibrated frequency of gains asks a different question. In the active set the higher-minus-lower gain frequency is −0.84 percentage points for pair 1, with a chromosome interval of −1.92 to +0.31. Using the mean of both pairs, it is −1.53 points, with an interval of −2.45 to −0.49. See the [frequency table](tables/thirteen/impact/pair_gain_rates.tsv). One pair cannot establish agreement between replicates. These intervals describe genomic variation.

## Which files enter?

[27x1](section_27x1_first_thirteen.R) counts all 13 sources as technical evidence. [GSM5315895](tables/thirteen/sources/all_thirteen.tsv) is the second WT H3K27me3 sample. Its KO counterpart, GSM5315865, was the fourteenth run. Excluding the unmatched WT leaves [12 analytic profiles](tables/thirteen/counts/conway_ev_qc.tsv). This still gives two H3K36me2 pairs, two H2AK119ub pairs, two inputs and one H3K27me3 pair.

The 13-file comparison uses the same [27i calibration](section_27i_calibration.R), [27j matching](section_27j_select_changes.R), [27k response](section_27k_h3k27me3_response.R), [27l events](section_27l_each_arm.R) and [27m repeat exclusion](section_27m_telomeric_reads.R). It does not enter the [two-pair joint decomposition](section_27n_starting_levels.R). That guard was missing in one [earlier driver](../../investigations/polycomb/earlier/rebuild/ev_joint.bash). Exercising its extra call stops at the four-library assertion before it can supply an estimate. The revised driver omits that comparison under the 13-file option.

[27x2](section_27x2_second_pair_effect.R) confirms [all assignment weights](tables/thirteen/impact/unchanged_weights.tsv) are unchanged. Pair 1 has the exact role it plays within the full analysis. Among the [84 upper-minus-lower H3K27me3 estimates](tables/thirteen/impact/effects.tsv), five signs change between the one-pair result and the full mean. All five chromosome intervals still include zero. One separate interval changes classification. For the additive calibrated contrast in all active 100 kb windows the one-pair interval is −2.44 to −0.11, while the two-pair interval is −4.63 to +0.28 in calibrated fragment units. These are sensitivity comparisons, without adjustment for multiplicity.

The [individual calls · EC2 preview](../index.html#file/27_esc/tables/thirteen/impact/site_changes.tsv.gz) use one or two pairs across 42,941 bins. The second pair reverses the sign at 4,809 windows on the library-share scale and 5,210 on the calibrated scale. Another 35 lose support because both samples in the added pair have zero count. [Transition counts](tables/thirteen/impact/transitions.tsv) · [Weighted group comparisons](tables/thirteen/impact/weighted_events.tsv) · [27x3 figure](section_27x3_pair_figure.R)

## Run and verify

From `research/R` in the offline [EC2 environment](../documentation/execution.md) run these after 27a–g. The default 14-profile results are also needed for 27x2. The plot and all higher-level comparisons can use the saved tables on a Mac. The reference genome and archive replay remain on EC2.

```bash
Rscript 27_esc/section_27x1_first_thirteen.R
export BAP1_CONWAY_COVERAGE=13
Rscript 27_esc/section_27i_calibration.R
Rscript 27_esc/section_27j_select_changes.R
Rscript 27_esc/section_27k_h3k27me3_response.R
Rscript 27_esc/section_27l_each_arm.R
Rscript 27_esc/section_27m_telomeric_reads.R
unset BAP1_CONWAY_COVERAGE
Rscript 27_esc/section_27x2_second_pair_effect.R
Rscript 27_esc/section_27x3_pair_figure.R
```

[27x1](../logs/chromatin/27x1.1.log) · [27i](../logs/chromatin/27i.thirteen.1.log) · [27j](../logs/chromatin/27j.thirteen.1.log) · [27k](../logs/chromatin/27k.thirteen.1.log) · [27l](../logs/chromatin/27l.thirteen.1.log) · [27m](../logs/chromatin/27m.thirteen.1.log) · [27x2](../logs/chromatin/27x2.1.log) · [27x3](../logs/chromatin/27x3.2.log)

For independent verification set `TMPDIR` to private storage and use a new replay destination. This [isolated test](../verification/chromatin/replay_27x.py) starts from 13 retained autosomal fragment files, alignment and trim records, the genome grid and peak manifests. It regenerates the original 5 kb matrices before any effects. No two-million-spot sample was reselected or remapped. [Original sources](../../investigations/polycomb/code/conway_ev.py) · [Independent replay log](../logs/chromatin/replay_27x.1.log)

```bash
export BAP1_ESC_13_REPLAY="$(mktemp -d "$TMPDIR/esc13.XXXXXXXX")/comparison"
/data2/codex/work/environments/astra/bin/python verification/chromatin/replay_27x.py
export BAP1_CONWAY_COVERAGE=13
Rscript verification/chromatin/check_27x13.R
Rscript verification/chromatin/check_27jl.R
Rscript verification/chromatin/check_27n.R
Rscript verification/chromatin/check_27x2.R
unset BAP1_CONWAY_COVERAGE BAP1_ESC_13_REPLAY
Rscript verification/chromatin/check_27x14.R
```

* [27x13](../logs/chromatin/check_27x13.thirteen.1.log) verifies all 25,612,028 counts, 236 sampled intervals and 13 technical records. Scale factors and summaries agree within 1.78 × 10⁻¹⁵ using the original 10⁻¹² absolute and relative arithmetic limits.
* [27jl](../logs/chromatin/check_27jl.thirteen.1.log) checks 54 fits, assignments, arm effects and repeat-exclusion results with the same bounds as the main comparison. The warning about extreme fitted probabilities leaves no selected window without weight. [93 sign differences](../verification/chromatin/27x_constraint_signs.tsv) occur on quantities constrained to zero, at most 1.16 × 10⁻¹² in absolute magnitude. [Five more](../verification/chromatin/27x_repeat_signs.tsv) occur in the same constrained H2AK119ub contrasts upon text conversion. The independent [27n check](../logs/chromatin/check_27n.thirteen.1.log) verifies all 48 estimates and four assignment checks.
* [27x2](../logs/chromatin/check_27x2.thirteen.1.log) verifies all 84 estimates, 85,882 site decisions and both plot tables. The figure was checked for panel labels, scales, position and interval visibility. The display threshold is the median estimated on training chromosomes. For intergenic windows it was negative, −0.107 log₂, so the upper group can include a small decline.
* [All 72 existing 14-profile products](../verification/chromatin/fields/27x14_unchanged.tsv) were regenerated in a clean setting and matched byte for byte. [Full rerun](../logs/chromatin/check_27x14.1.log) · [Main estimate checks](../logs/chromatin/check_27jl.default.3.log) · [Two-pair checks](../logs/chromatin/check_27n.default.2.log)
