# 92o · Evidence for the full-peak origin correction

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/contacts/92_coordinates.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the scientific comparison](../../92_provenance/BED_COORDINATES.md) for effects and regeneration instructions. [Reported conventions](../../../memory/fullpeaks.md) · [archived upstream investigation](../../../reviews/opus_audit/upstream/README.md) · [prior translated sections](../../index.html#dir/verification/contacts/92o_original_scripts) · [hashes before and after the optional path change](92o_path_updates.tsv).

## Versions and inputs

The affected BEDs are the three adult H2AK119ub lists under `early-modality/data/PI/adult`. Eligibility remains the intersection of those labels with the reported workbook coordinates before changing interval convention. Workbook or export-only records never fill a missing row. The first-base shift applies to the full interval. All seven primary chromatin classes, condition coding, pair selection, read quality and pseudocount options remain fixed. The current and historical label versions in 22 and 25 refer to a **different correction** in the overlay numerator. We followed each of those versions under both coordinate choices.

| Test | Inputs and independent evidence |
| --- | --- |
| [92o1](92o1.tsv) | All three overlay sets, every autosomal workbook row and the complete 31a export. The original extra sheet previews retain 24 data rows after each header. [Script](check_92o1.R) · [run](../../logs/contacts/92o1_1.log) · [check](../../logs/contacts/check_92o1_1.log). |
| [92o2](92o2.tsv) | All six candidate sheet calculations, seven candidate interval sets, original and alternative coverage, printed overlap counts. [Script](check_92o2.R) · [run](../../logs/contacts/92o2_2.log) · [check](../../logs/contacts/check_92o2_2.log). [First run](../../logs/contacts/92o2_1.log) found [two more paths](92o2_candidate_files.tsv) than [the ten logged](../../logs/contacts/check_92o2_1.log). Both are control-age comparisons in 91m. The original search expression was not available. |
| [92o3](92o3.tsv) | A second assignment path applied direct integer range enumeration to [the 40,852 converted paper BED intervals](../../../paper/fullpeaks/adult_H2AK119ub.bed.gz). All [49,254,916 nominal bins](92o3_labels.tsv) and original territories agree. Compared segment support by chromosome, class, control activity bit and element. [Script](check_92o3.R) · [run](../../logs/contacts/92o3_1.log) · [check](../../logs/contacts/check_92o3_1.log). |
| [92o3b–c](92o3b.tsv) | Quality and duplication choices are compared independently to the 25b counts for every chromosome, plus 22d libraries and remappings. [BAM](../../logs/contacts/92o3b_1.log) and [public and remapping](../../logs/contacts/92o3b_2.log) runs. [25d inputs](../../logs/contacts/92o3c_1.log) · [script](check_92o3b.R) · [check](../../logs/contacts/check_92o3b_1.log). Corrected segment vectors reconcile by class and overlay, including the separately calculated historical early vectors. The original per-segment corrected map does not exist. |
| [92o3d–o5](92o45.tsv) | [Recalculate midpoint ties](../../logs/contacts/92o3d_1.log), [library and date shifts](../../logs/contacts/92o4_1.log), [intervals and plot points](../../logs/contacts/92o5_1.log). Independent [edge check](check_92o45.R) evaluated [observed positions · plain TSV](../../reading/tables/verification/contacts/92o45_edges.tsv) including exact and rounded endpoints and four geometry versions. Stored counts, shifts, quoted rows and threshold decisions checked. [Log](../../logs/contacts/check_92o45_1.log). |
| [92o6](92o6.tsv) | [Emulation](../../logs/contacts/92o6_1.log) · [check script](check_92o6.R) · [log](../../logs/contacts/check_92o6_1.log). Independently selected fragments whose right edge equals a reported left coordinate. A full interval join identified records gaining one site or becoming ambiguous. [All 84 combinations](92o6_endpoints.tsv) of 12 public libraries and seven settings agreed across 41,354 rows including the empty non-autosomal rows. Designs and scaling factors did not change. The original laboratory 6v6 BAMs are absent. |

The corrected 25e comparison supplies only laboratory measurements for the shifted overlay fields. The two aggregate public rows do not preserve the coordinates of their first two million spots. The alternative columns are [missing explicitly](../../92_provenance/tables/overlay/assays/routes/route_parity_effects.tsv), and [the provenance table](../../92_provenance/tables/overlay/assays/routes/inputs.tsv) flags this branch.

## Rerunning the ordinary paths

Each changed file retains the original default. [Directory selection](../../92_provenance/overlay_paths.R) shares [the version variable](../../23_peak_coordinates/full_peak_definition.R) with the independent segment study. The default 22/25 replay used [an empty private destination](prepare_92o_inputs.R) and [the recorded inputs](92o_replay_start.tsv), none of the evaluated result files. Set `BAP1_ORIGIN_TEST` to a new private directory and keep `BAP1_PEAK_START` unset. Run the ordinary commands in the staged project using the same `BAP1_PAIR_DIR`, `BAP1_AUDIT_PAIRS` and EC2 environments as in the main analysis. The [alignment extension](prepare_92o_alignment.R) records [the original 91a input files](92o_alignment_start.sha256) before 91c–j. Run the checks from the main R directory.

[All 203 default 22/25 files](92o_repeat.tsv) reproduced. Of these, 192 were byte-identical. All eleven PDFs match by full-page raster and extracted text, including the historical variants. [Check script](check_92o_repeat.R) · [first check](../../logs/contacts/check_92o_repeat_1.log) · [repeat after the alignment stage was added](../../logs/contacts/check_92o_repeat_2.log). For the converted run, the full 22p, 22r, 25r and 25s plots were inspected for readable axis text, group and age labels, sign, panel order and retained historical distinctions. [Every compared plotted value](../../92_provenance/tables/overlay/consequences/reports_summary.tsv) is traceable to both versions.

The first [22e overlay attempt](../../logs/contacts/22e_overlay1.log) needed the separately recomputed midpoint diagnostic, added in 92o3d. [The first isolated 25p run](../../logs/contacts/25p_asread1.log) required its output directory to be created when 25o had not run. [It now creates that directory](92o_25p_update.sha256). The remaining as-read and workbook runs use the same version of each script.

The [ordinary 91 replay](92o_alignment.tsv) also completed from 75 retained fragment tables and raw BAM-derived pairs, through the entire 42-fit model plan and all signed call comparisons. All 187 outputs are byte-identical. [Check script](check_92o_alignment.R) · [comparison](../../logs/contacts/check_92o_alignment_1.log). For all 32 optional-path sections, [the execution record](92o_paths.tsv) links both log versions. [The source check](check_92o_paths.R) confirmed both releases ran the current bytes in [64 successful calls](../../logs/contacts/check_92o_paths_1.log). Each log records the R command, environment and input-program digest.

## Logs by section

| Study | Ordinary path | Corrected path |
| --- | --- | --- |
| 22e | [As read](../../logs/contacts/22e_asread1.log) | [Workbook](../../logs/contacts/22e_overlay2.log) |
| 22j | [As read](../../logs/contacts/22j_asread1.log) | [Workbook](../../logs/contacts/22j_overlay1.log) |
| 22k | [As read](../../logs/contacts/22k_asread1.log) | [Workbook](../../logs/contacts/22k_overlay1.log) |
| 22l | [As read](../../logs/contacts/22l_asread1.log) | [Workbook](../../logs/contacts/22l_overlay1.log) |
| 22n | [As read](../../logs/contacts/22n_asread1.log) | [Workbook](../../logs/contacts/22n_overlay1.log) |
| 22o | [As read](../../logs/contacts/22o_asread1.log) | [Workbook](../../logs/contacts/22o_overlay1.log) |
| 22p | [As read](../../logs/contacts/22p_asread1.log) | [Workbook](../../logs/contacts/22p_overlay1.log) |
| 22q | [As read](../../logs/contacts/22q_asread1.log) | [Workbook](../../logs/contacts/22q_overlay1.log) |
| 22r | [As read](../../logs/contacts/22r_asread1.log) | [Workbook](../../logs/contacts/22r_overlay1.log) |
| 25e1 | [As read](../../logs/contacts/25e1_asread1.log) | [Workbook](../../logs/contacts/25e1_overlay1.log) |
| 25e2 | [As read](../../logs/contacts/25e2_asread1.log) | [Workbook](../../logs/contacts/25e2_overlay1.log) |
| 25f | [As read](../../logs/contacts/25f_asread1.log) | [Workbook](../../logs/contacts/25f_overlay1.log) |
| 25g | [As read](../../logs/contacts/25g_asread1.log) | [Workbook](../../logs/contacts/25g_overlay1.log) |
| 25h | [As read](../../logs/contacts/25h_asread1.log) | [Workbook](../../logs/contacts/25h_overlay1.log) |
| 25i1 | [As read](../../logs/contacts/25i1_asread1.log) | [Workbook](../../logs/contacts/25i1_overlay1.log) |
| 25i2 | [As read](../../logs/contacts/25i2_asread1.log) | [Workbook](../../logs/contacts/25i2_overlay1.log) |
| 25i3 | [As read](../../logs/contacts/25i3_asread1.log) | [Workbook](../../logs/contacts/25i3_overlay1.log) |
| 25k | [As read](../../logs/contacts/25k_asread1.log) | [Workbook](../../logs/contacts/25k_overlay1.log) |
| 25l | [As read](../../logs/contacts/25l_asread1.log) | [Workbook](../../logs/contacts/25l_overlay1.log) |
| 25m | [As read](../../logs/contacts/25m_asread1.log) | [Workbook](../../logs/contacts/25m_overlay1.log) |
| 25n | [As read](../../logs/contacts/25n_asread1.log) | [Workbook](../../logs/contacts/25n_overlay1.log) |
| 25o | [As read](../../logs/contacts/25o_asread1.log) | [Workbook](../../logs/contacts/25o_overlay1.log) |
| 25p | [As read](../../logs/contacts/25p_asread2.log) | [Workbook](../../logs/contacts/25p_overlay1.log) |
| 25r | [As read](../../logs/contacts/25r_asread1.log) | [Workbook](../../logs/contacts/25r_overlay1.log) |
| 25s | [As read](../../logs/contacts/25s_asread1.log) | [Workbook](../../logs/contacts/25s_overlay1.log) |
| 25u | [As read](../../logs/contacts/25u_asread1.log) | [Workbook](../../logs/contacts/25u_overlay1.log) |
| 91c | [As read](../../logs/contacts/91c_asread1.log) | [Workbook](../../logs/contacts/91c_overlay1.log) |
| 91d | [As read](../../logs/contacts/91d_asread1.log) | [Workbook](../../logs/contacts/91d_overlay1.log) |
| 91e | [As read](../../logs/contacts/91e_asread1.log) | [Workbook](../../logs/contacts/91e_overlay1.log) |
| 91f | [As read](../../logs/contacts/91f_asread1.log) | [Workbook](../../logs/contacts/91f_overlay1.log) |
| 91i | [As read](../../logs/contacts/91i_asread1.log) | [Workbook](../../logs/contacts/91i_overlay1.log) |
| 91j | [As read](../../logs/contacts/91j_asread1.log) | [Workbook](../../logs/contacts/91j_overlay1.log) |
