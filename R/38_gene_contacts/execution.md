# Running chapter 38

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/38_gene_contacts/execution.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start in `research/R`. The calculations use data.table and base R. Figures use ggplot2, with patchwork for the peak comparison. Rebuilding the inputs uses digest, GenomicRanges, IRanges, jsonlite, reticulate, Rsamtools and GenomicAlignments. The EC2 runs used the mariner R environment and [shared readers](../shared/formats.R). SciPy supplies HiGHS for independent linear programs. NumPy supplies the source random generator for pixel spot checks and small tied inputs. Every region assignment, statistic, model matrix and optimization constraint is defined in R. [Environment and paths](../documentation/execution.md).

The commands below name actual entry points. Every script has a plain `Rscript` command in its header. For interactive runs keep the working directory at the project root, select a complete numbered block in VS Code, then inspect the named tables. Starting a section writes its own named products. Preserve a previous run separately before changing decisions.

## Short route with the transferred tables

The principal gene analysis uses only saved data and R packages. The following sequence is sufficient to inspect one gene and redraw the two-scale and fifth comparisons. The first line needs chapter 01 sites and counts. The following lines need the transferred 38a, c and f tables. To change the example edit `symbol` in 38g1, or set the optional environment variable `GENE_EXAMPLE` to `Ank3` before running it.

~~~sh
Rscript 38_gene_contacts/section_38g1_follow_Kirrel3.R
Rscript 38_gene_contacts/section_38g2_ranking.R
Rscript 38_gene_contacts/section_38g3_scale_contrasts.R
Rscript 38_gene_contacts/section_38h1_fifths.R
Rscript 38_gene_contacts/section_38h2_directions.R
Rscript 38_gene_contacts/section_38h3_common_support.R
~~~

The independent [38r1](section_38r1_independent_scale.R) and [38r2](section_38r2_limits.R) start from those same saved positions, without using the estimates above. For the additional [38i1](section_38i1_joint_curve.R) and [38i2](section_38i2_dual.R) numerical solver checks, use the existing SciPy environment on EC2 or point `RETICULATE_PYTHON` at an environment with NumPy and SciPy. The much slower [earlier presolve implementation](historical/section_38i3_presolve.R) is a historical replay only.

## Rebuild the input measurements on EC2

1. Run [chapter 01](../01_measurements/README.md), [chapter 02](../02_chromatin_signals/README.md), [chapter 03](../03_regions/README.md), and [chapters 07–09](../07_regional_counts/README.md) to produce sample keys, coverage, integer counts, corrected spans and direction calls. The coding annotation, BEDs, mask and chromatin tiles are shared across analyses. [38a](section_38a_sites.R) writes one genic site table per chromosome.
2. Use [32a](../32_promoters/section_32a_balance.R), [32b](../32_promoters/section_32b_maps.R) and [32d](../32_promoters/section_32d_marginals.R) for native divisors, raw band counts and the direction of balancing. [38b](section_38b_contact_support.R) reads the order of the original twelve Coolers. [38c](section_38c_grid.R) combines the genic sites with the support screen. This step is independent of outside gene expression and measured DNA effects.
3. [38d1](section_38d1_states.R) uses chromosome tiles in 03, [RNA models](../10_rna/tables/salmon_adult_adjusted_genes.tsv) and [the lab signal catalog](../02_chromatin_signals/tables/chromatin_tracks.tsv). Rebuild [80f](../80_discordance/section_80f_regional_context.R) first for the 25 kb context fields. If its output is absent, the script reports that it used the retained object for an isolated comparison. Both inputs gave [identical annotation tables](../verification/contacts/38d1_connection.tsv). Only the later sensitivity models need those fields. [38d2](section_38d2_normal_activity.R) uses [15 granule expression · EC2 preview](../index.html#file/15_cell_identity/tables/sepp_gene_reference.tsv.gz) and three BigWigs in `work/downloads/nuclear`.
4. Reuse [34a](../34_regional/section_34a_fragments.R) and [34b](../34_regional/section_34b_normalize.R) for the 14 adult alignment identities and TMM library sizes. Run [34g](../34_regional/section_34g_cg_grid.R) before 34b to regenerate the eligibility set. [38e1](section_38e1_local_RNA.R) runs featureCounts on the new 5 kb tiling. [38e2](section_38e2_read_blocks.R) independently assigns fragments from both aligned reads, including ties. This check uses more time and does not supply the estimates to 38f1. Set TMPDIR to a writable private volume when using the alignment tools.
5. [38f1](section_38f1_scale_population.R) writes [the eligible gene ledger · plain TSV](../reading/tables/38_gene_contacts/tables/scale_candidates.tsv) and [the individual scale inputs · EC2 preview](../index.html#file/38_gene_contacts/tables/scale_input.rds). [38f2](section_38f2_other_ranking.R) uses the [four Laas track accessions](../../investigations/polycomb/results/laas_original_files.tsv) and BigWigs in `work/retained/polycomb/laas_bw`. The original source histories are described in [the study methods](../../investigations/gene_contacts/scale_methods.md).

## Other questions and dependencies

| Starting question | Order and execution requirements |
|---|---|
| Does another assay support the total change? | [38j1](section_38j1_strands.R) can read the supplied targeted archives with a compatible Parquet reader and the full research tree. [38j2](section_38j2_pilot.R) needs Bismark coverage on EC2. With both tables and completed 38g–h, [38j3](section_38j3_shared_sites.R) and [38j4](section_38j4_assay_contrasts.R) run from the project. |
| Is gain-peak DNA special? | Start from 38a, then [38k1](section_38k1_gain_and_rest.R) and [38k2](section_38k2_paired_changes.R). [38l1](section_38l1_integer_review.R) uses 01, 03, 07 and 38a's sample key and mask to recover the original counts separately. [38l2](section_38l2_geography.R) compares both derivations. [38l3](section_38l3_neighbors.R) adds the RNA matches and nearest-gene exchange. [38l4](section_38l4_CA_and_CG.R) requires 16 raw EM gene tables under `repos/emseq-repo/results` and the [66 non-CG summaries](../66_noncg/README.md). With all 66 outputs present it uses reconstructed gene flags, lambda counts, edgeR and CAC. |
| Do equally distant partners differ? | With 38a and 38l1 run [38m1](section_38m1_reflected_CpGs.R), [38m2](section_38m2_direct_mirrors.R), [38m3](section_38m3_mirror_correlations.R) and [38m4](section_38m4_mirror_figure.R). The scripts use saved R tables including RNA and count arrays. The plot can be redrawn starting at 38m4. |
| Does Hi-C predict the more similar response? | [38n1](section_38n1_peak_opportunities.R) uses 38m1–2. [38n2](section_38n2_control_contacts.R) and [38n3](section_38n3_mutant_contacts.R) re-read example squares in the actual Cooler files on EC2. With these results and the 38c grid, [38o1](section_38o1_partner_ranks.R), [38o2](section_38o2_repeatability.R), [38o3](section_38o3_technical.R) and [38o4](section_38o4_mutant_preference.R) run from RDS files. Only 38o4 needs 38n3. |
| Is state or expression sufficient? | [38p1](section_38p1_variance.R) uses the 38c grid and 38d tables. [38p2](section_38p2_batch_transfer.R) starts at 38f1. The [38p3 lab fits](section_38p3_residuals.R), [38p4 external fits](section_38p4_reference_models.R) and [38p5 expression models](section_38p5_expression.R) also use 38n2. Their predictor and assignment matrices are saved in [batch_transfer](../index.html#dir/38_gene_contacts/tables/batch_transfer) and [adjustments](../index.html#dir/38_gene_contacts/tables/adjustments). |
| What changes on matching baseline chemistry? | [38q1](section_38q1_matched_bins.R) and [38q2](section_38q2_held_out.R) use the 38f input tables. Inspect [the row decisions · EC2 preview](../index.html#file/38_gene_contacts/tables/local_matching.rds) and [the per-gene contrasts · EC2 preview](../index.html#file/38_gene_contacts/tables/local_gene_contrasts.rds) to separate changing the genes from changing their local positions. |

If the six-bin rule changes, revisit 38f onward wherever the scale cohort is used, including 38p2 and 38q. Changing only the local ranking leaves the genome-wide contact opportunities intact. A different original gene definition, chromosome mask, common CpG rule or contact support requires rebuilding 38a–c and their descendants. The individual files in [the verification guide](../verification/contacts/38.md) isolate stages for comparison.

## Integrated figures and gene viewer

[Reading guide](synthesis.md) · [Verification](../verification/contacts/38_synthesis.md). Start from `research/R`. Except for raw pilot coverage and the optional historical numerical comparison, these chapters use saved data, data.table, ggplot2 and patchwork. Use a Cairo-enabled R for the PDFs. The local viewer opens without a server. The first build uses jsonlite, digest and base64enc.

| Question | Starting point and run order |
|---|---|
| How can 5hmCG increase when its share falls? | [38l1](section_38l1_integer_review.R) → [38s1](section_38s1_inside_gain_peaks.R) and [38s3](section_38s3_joint_directions.R). [38s2](section_38s2_chemistry_figure.R) uses 38s1 plus 38l2 and 38l3. |
| Where does change recur? | 38c and 38f1 → [38t1](section_38t1_gene_and_position.R). Use 38p1 and 38q1 → [38t3](section_38t3_scale_figure.R) for the original figure. [38t2](section_38t2_opposite_batch.R) uses 38d, 38f1, 34b library factors and 38p2 variable names for direct 19-fold fits. |
| Do high and low regions respond differently? | 38h1–3 → [38u1](section_38u1_level_and_gap.R) → [38u3](section_38u3_activity_figure.R). For the independent assay panel, 38j3, [56a](../56_direction/section_56a_em_targets.R), [57a](../57_em/section_57a_paired_release.R), [58c](../58_evoc/section_58c_strand_release.R), 01e and the four Bismark files on EC2 → [38u2a](section_38u2a_strand_confirmation.R). Use those saved strands with 38f1–2 → [38u2b](section_38u2b_same_cpg_effects.R). With 38u1 and 38u2b → [38u4](section_38u4_pool_figure.R). |
| Does contact preference predict the closer partner? | 38c and 38n2 → [38v1](section_38v1_equal_distance.R). Add 38n3 → [38v2](section_38v2_mutant_selection.R). [39o1–3](../39_contact_reviews/README.md#when-the-mutant-maps-also-favor-the-other-gene) bring the two contact questions together. |
| Can I inspect another gene without rebuilding the grid? | [38w1](section_38w1_gene_profiles.R) uses 03a's annotated genes and the saved 38c, d1, f1–2, g2 and h1 measurements. Then run [38w2](section_38w2_selected_interval.R) for an individual profile or [38w3](section_38w3_gene_viewer.R) to build all profiles. [38w1b](historical/section_38w1b_signal_rounding.R) requires 38d2’s raw averages, reticulate and NumPy for reproducing the historical rounding order. It supplies no input to the current viewer. |

To change the level definition, eligibility or the ranking, return to 38c–h first. Rebuild 38w1 even if all gene labels stay unchanged. An edited gene selection in 38w2 only writes the named example. A change to display colors or local browser links only needs 38w3.
