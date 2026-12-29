# Synthesis of gene profiles and contacts

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/contacts/38_synthesis.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Science and figures](../../38_gene_contacts/synthesis.md) · [Contact choices](../../39_contact_reviews/README.md) · [Primary gene measurements](38.md) · [Contact measurements](39.md) · [Historical synthesis](../../../synthesis/README.md)

The R sections read the saved upstream measurements of chapters 01–03, 10, 15, 32, 34, 38, 39, 56–58 and 80. A separate [instrumented readback](replay_38s_to_39o.py) runs the archived comparison functions against the original tables. It records quantities absent from the distributed summaries, including per-gene contributions, chromosome omissions, model terms and held-out predictions. The comparison scripts use those captures, never the primary R calculations. [Source hashes, versions and log](../../logs/contacts/replay_38s_to_39o_1.log). The instruments do not enter any chapter execution path.

## What the numbers establish

| Scope | Comparison |
|---|---|
| [38s1–2](check_38s.R) · [results](38s.tsv) | The 2,351 genes and 2,237 with defined shares, both region effects at each age, all six adult measures on each side and all 320 full and omitted means recover. Largest difference from the direct age and contribution calculations is 4.45 × 10⁻¹⁶. All 11 printed labels and nine adult table cells checked. |
| [38s3](check_38s3.R) · [results](38s3.tsv) | [The original listing](../../../reviews/synthesis_reading/checks.md) was [read back](replay_38s3.py) through the last gene comparison. All four P12 exchanges, 2,237 sets of signs, both arms for all four site selections and the printed age-by-genotype claims agree. [Log](../../logs/contacts/replay_38s3_1.log). RNA and regulatory-center parts of that listing have other inputs. |
| [38t1–3](check_38t.R) · [results](38t.tsv) | Every tail choice across 62,567 bins and 23,376 gene-by-mark-by-side rows. All four covariance partitions and their omissions agree to 6.67 × 10⁻¹⁶. Nine model sets × two scales × 19 held chromosomes give 342 training sets, 7,866 terms and 2,357,604 predictions. The largest prediction discrepancy is 2.34 × 10⁻¹³ from scikit-learn or 7.98 × 10⁻¹² from the 38p2 subtraction method. All 72 Q² scores and eight last-added increments pass. |
| [38u1, 38u3–4](check_38u.R) · [results](38u.tsv) | The two level pairs, all five fifths, T/H/F at both extremes and the amount and composition terms reproduce. Both brief versions use the same rank comparison. Only the later draft added the matched EM evidence. [Thirteen source records](38u_figure_sources.tsv). |
| [38u2a–b](check_38u2.R) · [results](38u2.tsv) | Reconnected the full panel and two archived strand releases below. Every [selection](38u2_support.tsv), all 144 gap estimates and 2,736 chromosome omissions pass. The 144 full estimates differ from the historical summaries by at most 5.01 × 10⁻¹³. |
| [38v1–2](check_38v.R) · [results](38v.tsv) | Matched all 311,244 triplets and twelve binary group memberships. On the shared grid 310,233 rows and six sets of 20 rank comparisons reproduce. [The interval change](38v_omission_change.tsv) compares fixed and recomputed ranks. The largest endpoint shift is 0.001332. All six interval decisions agree. |
| [39o1–3](check_39o.R) · [results](39o.tsv) | The 237 focal genes and paired weights, 12 P13 range estimates, four fixed-separation comparisons, 48 library ratios, eight changes, 24 plotted values and all displayed partner scores reproduce. The [reading review](../../../reviews/synthesis_reading/README.md) correctly distinguishes 7 of 231 from 7 of 9. Its two PC1 shifts and the −22.3% trans preference difference match. |
| [PDF path inspection](check_39o_vectors.R) · [results](39o_vectors_check.tsv) | [PyMuPDF](decode_contact_pdfs.py) decoded [vector bounds and colors](39o_vectors.tsv) of the four original plots and the first and third pages of both brief editions. The R projection checks all 258 marks, pool points, interval segments and bars. The largest discrepancy is 0.000060 page point, within 0.0001 for single-precision path coordinates. The new plots were also inspected visually. |

[38s check log](../../logs/contacts/check_38s_1.log) · [38s3](../../logs/contacts/check_38s3_1.log) · [38t](../../logs/contacts/check_38t_2.log) · [38u](../../logs/contacts/check_38u_1.log) · [38u2](../../logs/contacts/check_38u2_1.log) · [38v](../../logs/contacts/check_38v_1.log) · [39o](../../logs/contacts/check_39o_1.log) · [PDF](../../logs/contacts/check_39o_vectors_1.log)

## Direct count boundary

The [independent panel](../../56_direction/section_56a_em_targets.R) agrees with 38j1 on all 35 fields of 211,420 sites. The R strand tables from [57a](../../57_em/section_57a_paired_release.R) and [58c](../../58_evoc/section_58c_strand_release.R) recover all 6,765,440 EM and 33,827,200 evoC integer entries used in 38j. The starting measurements are the two delivered strand archives. This does not independently call molecules or establish the biological composition of the pools.

[38u2a](../../38_gene_contacts/section_38u2a_strand_confirmation.R) read all four original Bismark coverage files at 531,775 previously selected CpGs from 38j3. Both coordinates of each dyad, raw modified and total counts, absent strands and paired depth agree. [Raw log](../../logs/contacts/38u2a_1.log) · [strand read totals](../../38_gene_contacts/tables/synthesis/pilot_recount.tsv). At 28,680 positions on the EM panel, direct evoC totals exceed or fall short of their float32 representation by at most 3.74 × 10⁻⁶ point. Replacing the percentages by count-derived values changes the [24 selected estimates](38u2_rounding.tsv) by at most 2.53 × 10⁻⁷ point. No sign or interval decision changes. [38u2b](../../38_gene_contacts/section_38u2b_same_cpg_effects.R) shows the exact pooling, gene and chromosome order.

## Gene viewer

[38w1](../../38_gene_contacts/section_38w1_gene_profiles.R) assembles the [ordered index · plain TSV](../../reading/tables/38_gene_contacts/tables/viewer/gene_index.tsv) from the regenerated 5 kb measurements and normal reference tracks. Of 2,922 eligible genes, 272 lack a matched, estimated RNA effect. All missing entries match. [38w2](../../38_gene_contacts/section_38w2_selected_interval.R) exposes the profile and TSV formulas in R. [38w3](../../38_gene_contacts/section_38w3_gene_viewer.R) uses the retained browser renderer with chapter-relative links. Its executable JavaScript is unchanged. The generated HTML needs no server or filesystem access to the input tables.

- [All comparisons](38w.tsv) · [R checks](check_38w.R) · [log](../../logs/contacts/check_38w_1.log). All 3,003,216 measured DNA fields, positions, high and low labels, library order, cohort membership and displayed directions agree exactly. The calculated gene effects agree with their 11-digit index within 4.99 × 10⁻¹⁰ point. The largest difference over all rounded index fields, 4.98 × 10⁻⁸, occurs outside the DNA effects. [Input hashes](38w_sources.tsv).
- [38w1b](../../38_gene_contacts/historical/section_38w1b_signal_rounding.R) separates the log₂ transform from its inverse. The two arithmetic routes differ by one float32 step at [eleven P20 positions](../../38_gene_contacts/historical/viewer_rounding.tsv), maximum 7.46 × 10⁻⁹. No four-decimal label, opening selection or rank changes. Repeating the earlier two numerical operations on the regenerated unrounded BigWig means [restores the original 14,265,276-byte array](../../logs/contacts/38w1b_1.log). The delivered HTML uses native R arithmetic.
- [Viewer readback](read_38w_viewer.js) executes the original display and export operations for the R data using Node. It records [all exports · EC2 preview](../../index.html#file/verification/contacts/38w_exports.tsv.gz), [93,504 displayed summaries · EC2 preview](../../index.html#file/verification/contacts/38w_terms.tsv.gz) and [23,376 axis definitions · EC2 preview](../../index.html#file/verification/contacts/38w_axes.tsv.gz). Independently calculating all 4,817,659 export entries in R gives a maximum discrepancy of 7.11 × 10⁻¹⁵, and all initial interval choices and axis limits agree.
- [Firefox tests](check_38w_browser.py) replay the original search, URL, zoom, missing-gene and measurement checks, plus all 77 columns for each of 124 Ank3 rows. [Both runs passed](../../logs/contacts/check_38w_browser_1.log). Compare [Kirrel3 on desktop](38w_visual_1320.png) with [Ank3 on mobile](38w_visual_390.png). The [R profile](../../38_gene_contacts/examples/viewer/Ank3_P12_F/profile.pdf) selects the third measured Ank3 bin explicitly. A new browser session instead opens on the bin of highest normal P20 signal.

## Historical versions and replay

The [complete scale replay](replay_38u_scale.py) executed the retained portable source in a private tree, deriving the selected contrasts from only its distributed grid, scale inputs, second reference and library list. It then added the stored gene and state files to exercise the viewer. [All 37 outputs](38u_private_files.tsv) match the historical readback, using decompressed bytes for gzip files. It also checked the independent linear-program method. [Log](../../logs/contacts/replay_38u_scale_1.log). This is a test of the original archived distribution. R reconstruction starts earlier in [the main chapter](38.md).

The first [partial check](../../../synthesis/logs/smoke_test.log) and [grid check](../../../synthesis/logs/verify_grid.log) used temporary versions with different program digests. The final source at 05415560 retains the checks and extends them to prediction. The [first gene viewer](../../../synthesis/logs/genes_first.log) saved a different HTML digest despite the same generating program. The first markup and [first contrast plotting source](../../../synthesis/logs/contrast_art.log) were not retained in the available revisions. Their precise visual differences cannot be tested. The [final viewer](../../../synthesis/logs/genes_final.log), source, underlying arrays and final plot are available. The two saved brief revisions are f5301af0 and 4a52d626. [Earlier page 1](39o_previous_page1.txt) and [earlier page 3](39o_previous_page3.txt) record the printed text. The [earlier font-path failure](../../../synthesis/logs/print_stage.log) preceded a complete PDF.

Separate translation diagnostics include an [initial wide-table layout error](../../index.html#dir/verification/contacts/38s1_first), [first 38t verification missing an overwritten comparison name](38t_prior_to_unique_labels.tsv), [38u2b duplicate name warnings](../../index.html#dir/verification/contacts/38u2b_pre_column_revision), [initial diagram label overlap](../../index.html#dir/verification/contacts/39o1_label_initial) and [initial 38w3 stride arithmetic failure](../../logs/contacts/38w3_1.log). The corrected numerical checks and final plot inspections are above. None changed the scientific selection rules.

For verification on EC2, start in `research/R` with the mariner R environment, the private scratch directory and the astra Python environment described in [the project instructions](../../documentation/execution.md). The comparison scripts can read the saved probes directly. To recreate probes in a separate copy use fresh output names for the `38_synthesis` directory, browser snapshots and Node exports. The readbacks deliberately preserve previous products.

~~~sh
/data2/codex/work/environments/astra/bin/python verification/contacts/replay_38s_to_39o.py
/data2/codex/work/environments/astra/bin/python verification/contacts/replay_38s3.py
/data2/codex/work/environments/astra/bin/python verification/contacts/replay_38u_scale.py
/data2/codex/work/environments/astra/bin/python verification/contacts/decode_contact_pdfs.py
/data2/codex/work/environments/astra/bin/python verification/contacts/check_38w_browser.py
node verification/contacts/read_38w_viewer.js
Rscript verification/contacts/check_38s.R
Rscript verification/contacts/check_38s3.R
Rscript verification/contacts/check_38t.R
Rscript verification/contacts/check_38u.R
Rscript verification/contacts/check_38u2.R
Rscript verification/contacts/check_38v.R
Rscript verification/contacts/check_38w.R
Rscript verification/contacts/check_39o.R
Rscript verification/contacts/check_39o_vectors.R
~~~
