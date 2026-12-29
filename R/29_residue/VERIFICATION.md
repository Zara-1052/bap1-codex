# Three-mark evidence

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_residue/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [chapter](README.md) follows the measurements and analyses. Each script includes its execution command. The local R runs used the project environment. Sections 29re04, 18, 19 and 20 respectively used `BAP1_WORKERS` of 5, 5, 4 and 3. Reproduction of the full measured panel starts from the [connected site arrays](../29_polycomb/section_29l3_complete_site_matrix.R). [29l5](../29_polycomb/section_29l5_methyl_readouts.R) links the two H3K27me3 count rules and distinct held RNA readouts.

## Isolated source replay

The primary comparisons use the actual released initial results. The [redirected source functions](../verification/chromatin/replay_29re.py) also capture individual fits and exercise the additional H2AK119ub path using freshly recounted inputs from the [29c replay](../29_coding/UB_REPLAY.md). The latter is a new execution of a historical program. Only its `initial` counterpart had archived result files. Run the following from `research/R` with a completed `BAP1_UB_REPLAY` as documented there. Use fresh scratch for each replay.

```bash
export TMPDIR=/data2/bap1-r/work/chromatin
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PATH="/data2/codex/work/environments/mariner_env/bin:$PATH"
export BAP1_RESIDUE_REPLAY="$(mktemp -d "$TMPDIR/three.XXXXXXXX")/capture"
for stage in states genes rotations increment audit
do
    BAP1_RESIDUE_STEP="$stage" /data2/codex/work/environments/astra/bin/python verification/chromatin/replay_29re.py || break
done
Rscript verification/chromatin/check_29re01_04.R
Rscript verification/chromatin/check_29re05_06.R
Rscript verification/chromatin/check_29re07_08.R
Rscript verification/chromatin/check_29re09_12.R
Rscript verification/chromatin/check_29re13_17.R
Rscript verification/chromatin/check_29re_stability.R
Rscript verification/chromatin/check_29re18_25.R
```

## What matched

| Comparison | Evidence and limits |
| --- | --- |
| Site assignments | [Source](../logs/chromatin/replay_29re.states.1.log) and [verification](../logs/chromatin/check_29re01_04.1.log) recover all 4,752 IDs. Across the two specifications, each has 432 adjusted assignments and 579,491 selected rows. The [per-fit checks](../verification/chromatin/29re04_individual_weights.tsv) require exact arm membership and term order. The largest individual weight difference was 5.57 × 10⁻¹³. |
| Site estimates and gene eligibility | [29re05–06](../logs/chromatin/check_29re05_06.1.log) verify the 54 estimates, 336 sample scores, 66 rates, 126 independent coefficients and 24 group summaries per specification. [29re07–08](../logs/chromatin/check_29re07_08.3.log) match all 115 original and 125 extended fields on each of the 760 genes. |
| RNA and positional assays | [Source](../logs/chromatin/replay_29re.genes.1.log) and [29re09–12](../logs/chromatin/check_29re09_12.3.log) recover 13,149 assignments, 216 event summaries and 324 fitted RNA contrasts per version. All 450 initial and 540 extended position analyses passed. The largest discrepancy among gene covariate summaries was 2.26 × 10⁻⁷ in a weighted length expressed in base pairs. The [initial direct-weight error](historical/first_comparison_mass.tsv) matches the [older stopping log](../../investigations/polycomb/logs/residue_gene_validation.log). A diagnostic in the [first 29re10 log](../logs/chromatin/29re10.1.log) omitted stage within a grouped print and showed zero held libraries. The [corrected display](../logs/chromatin/29re10.2.log) identifies five per genotype at P11–12 and four adults per genotype. The saved RNA model uses all 18 observations. |
| Rotations and incremental comparisons | [Source rotations](../logs/chromatin/replay_29re.rotations.1.log), [increments](../logs/chromatin/replay_29re.increment.1.log) and [individual fits](../logs/chromatin/replay_29re.audit.1.log) recover [every one of 1,890 decisions · plain TSV](../reading/tables/verification/chromatin/29re13_all_partition_fits.tsv). [Results](../logs/chromatin/check_29re13_17.4.log) include all 109,440 gene codes. The largest difference among 2,606,950 fitted weight entries is 2.73 × 10⁻¹³. Only 1,738 designs passed. |
| Independent measurements | [29re18–25](../logs/chromatin/check_29re18_25.1.log) confirms 68 library identities, 101 fields per gene, every selected gene, 144 fits and 1,520 pooled weight records. [29re19](../logs/chromatin/29re19.1.log) requires exactly equal integer assignments. The earliest retained input here is the fragment table for the 16 count libraries. Their sequencing and filtering limits follow [20](../20_fragments/README.md) and [29r](../29_raw/README.md). [29re21](../logs/chromatin/29re21.1.log) recovers all 30,400 array values exactly. |
| Figures | The [figure verification](../verification/chromatin/check_29re18_25.R) compares eight combinations, 24 marker symbols, 18 samples including positions and adjusted means, and twelve interval rows. The [rendered PDF](figures/three_marks.pdf) was inspected for labeling, grouping, signs and clipping. |

## Numerical distinctions and historical errors

The [first check](../logs/chromatin/check_29re13_17.1.log) found one estimated ratio of 3.20 × 10⁻¹⁶ where the corresponding archived value was zero. The exact counts in control SRR37101551 were 123/41 and 129/43. Both means equal three. The [equal-width simplification](location_contrasts.R) cancels common scaling before computing a direct arm ratio. The split IDs and support did not change.

[The next check](../logs/chromatin/check_29re13_17.3.log) flagged twelve reasons for rejection in the K27me1 sensitivity, though exactly the same models failed. R reported eight nonconvergent fits and four failed balance checks where the original solver reported perfect separation. [The additional check](../verification/chromatin/check_29re_stability.R) verifies a positive margin for every observation in those twelve fits and the two other separated designs. The [saved coefficients](tables/residue_increment_separation.tsv) retain the R diagnosis next to the explicit separating surface. None of these models supplies an outcome.

The [earlier source program](../../investigations/polycomb/earlier/residue_sources/attribute.py) compared a plotting accessor with its intended filename. Explicit lookup restored all [24 K36 links](historical/track_column.tsv). The [next check](../../investigations/polycomb/earlier/residue_sources/gc_scale.py) used the full measurement width for GC. At `ub_9949` that differed by 0.232. Applying those earlier values hypothetically to the fitted model moves the adult estimate from −0.33267 to −0.33559 across all assignments. All six [comparison intervals](historical/gc_effects.tsv) retain their decisions. The first successful [header](historical/first_groups.tsv) distinguished an automatically renamed count from the upper confidence limit only by its suffix. Comparing the final and earlier files after correcting two column names gives exactly equal numerical data.

Failed checks are preserved. The numerical bounds are specified in the [comparison scripts](../index.html#dir/verification/chromatin). Site keys, chromosome labels, counts, assignments, model support and evaluated decisions are exact. Relative tolerance is used for weighted lengths, effective counts and library intervals after independent logistic fitting. The original 10⁻⁷ independent verification threshold and 2 × 10⁻⁵ maximum joint refit criterion are retained alongside stricter comparisons of the returned tables. See [per-field results](../index.html#dir/verification/chromatin/fields).


### Earlier figure

The [first plotting attempt](../../investigations/polycomb/earlier/closeout/plot_residue.py) asserted that a difference of unadjusted sample means must equal the stratum-adjusted coefficient. [29re25b](section_29re25b_prior_figure.R) recovers [the discrepancy](historical/mean_impact.tsv) of 0.00948828 log2 units at P11–12. The adult lines are unchanged. That attempted display stopped before saving. Running 29re25 with `BAP1_THREE_MARK_LAYOUT=initial` renders the [first adjusted display](historical/three_marks.pdf). The default layout clarifies the mark headings and age direction. The [three source versions and failure](../verification/chromatin/check_29re25b.R) and [plotted scores](../logs/chromatin/check_29re18_25.2.log) were checked. Both layouts were inspected.
