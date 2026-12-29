# Tracing the three quantitative discussions

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/rna/97_explanations.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Open the measurements](../../97_explanations/README.md). The [three source hashes](97ex_sources.tsv), [29 tables by line](97ex_tables.tsv), [161 claim checks](97ex_claims.tsv) and [72 checks of published labels, examples and a range correction](97ex1720.tsv) have distinct roles. The table inventory classifies proposals and investigator history as qualitative material. It makes no claim that a proposed experiment ran. For the 58 rows with quantitative results or example values each number was checked at the precision of the corresponding cell. The separate [display comparison](check_97ex_claims.R) records direction, inequalities and approximate statements explicitly. [Console output](../../logs/rna/check_97ex_claims.1.log).

## Real-input checks

Use the [execution environment](../../documentation/execution.md). Run each numbered file from `research/R` as shown in its header. These sections recompute the note-specific aggregations from the linked chapters, including exact membership wherever available. The checks below compare to the original tables. [The verification replay](replay_97ex.sh) uses a fresh private destination for every new chapter output and reuses only the stated earlier inputs. [Results](97ex_connected.tsv) · [Replay log](../../logs/rna/replay_97ex.1.log). The second pass tests dependence on existing chapter outputs. It does not independently produce the supplied strand archives or fresh pilot libraries.

| Calculations and run logs | Comparison and output | Largest absolute difference |
|---|---|---|
| [01](../../logs/rna/97ex01.2.log) [02](../../logs/rna/97ex02.1.log) [03](../../logs/rna/97ex03.1.log) | [105 fields](97ex0103.tsv) from [the check](check_97ex0103.R), [log](../../logs/rna/check_97ex0103.2.log) | 4.98 × 10⁻¹¹ points in an EM side mean for assignment 22, F1. |
| [04](../../logs/rna/97ex04.1.log) [05](../../logs/rna/97ex05.1.log) [06](../../logs/rna/97ex06.1.log) [07](../../logs/rna/97ex07.1.log) | [127 fields](97ex0407.tsv) from [the check](check_97ex0407.R), [log](../../logs/rna/check_97ex0407.1.log) | 4.97 × 10⁻⁸ points against the eight-significant-digit print of the outer A-minus-neither M2 comparison. Both the unrounded comparison and the print passed. |
| [08](../../logs/rna/97ex08.1.log) [09](../../logs/rna/97ex09.1.log) [10](../../logs/rna/97ex10.1.log) | [118 fields](97ex0810.tsv) from [the check](check_97ex0810.R), [log](../../logs/rna/check_97ex0810.1.log) | 4.96 × 10⁻¹⁰ points for the printed mean total at gain peaks. |
| [11](../../logs/rna/97ex11.1.log) [12](../../logs/rna/97ex12.1.log) [13](../../logs/rna/97ex13.1.log) | [81 fields](97ex1113.tsv) from [the check](check_97ex1113.R), [log](../../logs/rna/check_97ex1113.1.log) | 4.90 × 10⁻¹⁴ for the chromosome 4 omission determinant. |
| [14](../../logs/rna/97ex14.1.log) [15](../../logs/rna/97ex15.1.log) [16](../../logs/rna/97ex16.1.log) | [98 fields](97ex1416.tsv) from [the check](check_97ex1416.R), [log](../../logs/rna/check_97ex1416.3.log) | 8.38 × 10⁻⁸ in effective support, low-low, sequence-adjusted thirds. Positive weights and overlap decisions agree. |
| [17](../../logs/rna/97ex17.1.log) [18](../../logs/rna/97ex18.1.log) [19](../../logs/rna/97ex19.1.log) [20](../../logs/rna/97ex20.2.log) | [Published, hypothetical and historical checks](check_97ex1720.R), [log](../../logs/rna/check_97ex1720.1.log) | Exact integers, table cells, source labels and historical display, with qualifications below. |
| [21](../../logs/rna/97ex21.1.log) | [Six plot fields](97ex21.tsv) from [the check](check_97ex21.R), [log](../../logs/rna/check_97ex21.1.log) | 2.20 × 10⁻¹⁰ points in the external-coverage KR control mean. All ten signed PDF labels matched. |

Tolerance and precision rules are at the top of the checks. The largest discrepancies above are rounded up. The first verification runs exposed a source logical field stored as text and two issues with column names. [Earlier checks](../../index.html#dir/verification/rna/iterations/explanations) · [Logical field](../../logs/rna/check_97ex0103.1.log) · [Masked object](../../logs/rna/check_97ex1416.1.log) · [Numbered arms](../../logs/rna/check_97ex1416.2.log). Resolving these changed no analysis or tolerance. The first cohort output preceded the addition of the marker table. The first display check saved numeric endpoints before adding the text labels. Both [earlier results](../../index.html#dir/verification/rna/iterations/explanations) remain available. The [guide example](check_97ex_example.R) returned the [Kirrel3 counts and tail choices](../../logs/rna/check_97ex_example.1.log).

## Differences that change how to read the notes

- The [introduction, line 215](../../../discussion/astra-introduction.md#L215) describes methylation and accessibility as matched. The [original code](../../../investigations/discordance/code/same_gene.py) applies ATAC restrictions separately from the THearly match. For the [15 alternatives](../../97_explanations/tables/same_gene_effects.tsv), the 5hmCG contrast changes substantially with support. One of the two THearly comparisons has a small negative H estimate inside peaks. The direction of the gap survives both. The old transcriptional and enzyme hypotheses remain unresolved.
- [The interpretation, line 52](../../../discussion/astra-interpretation.md#L52) gives a slope change in points. The unit is points **per single-orientation SD**. At line 78 the unthresholded mutant M slope change is −0.070, a small decline. At lines 171–174 the rounded level table, strand direction and H2AK119ub match come from three different populations. The [figure](../../97_explanations/figures/centers.pdf) assembles existing results with labels for these definitions. The generated PDF was inspected for separation, scale and label order.
- [Discussion line 126](../../../discussion/DNTM3A1-experiment.md#L126) cannot establish a statistical interaction from the example. The [illustrative CAC difference of differences](../../97_explanations/tables/example_interactions.tsv) is −1.5 points. Replicates, residual uncertainty and an inferential test are absent. The [external comparison](../../97_explanations/tables/deletion_means.tsv) estimates a different contrast.
- [Valleys line 28](../../../investigations/valleys/README.md#L28) has a last-place range discrepancy. The [original and direct labels](../../97_explanations/historical/summit_label_impact.tsv) differ only in the upper endpoint. The [full split values](../../97_explanations/tables/summit_levels.tsv) still give +0.60 at P12, −13.67 at adult and −14.27 for the interaction.

## Evidence boundary and sources

The [01 donor reconstruction](../../01_measurements/README.md) and [90 markers](../../90_genotype/README.md) give no documented Cre-positive Bap1-intact comparison arm in these DNA and contact data. Some individual assays have no direct Cre marker test. The count reconciliation starts at [the EM ZIP and biochemical measurements](../../57_em/README.md) and [the delivered evoC ZIP](../../58_evoc/README.md) rather than the unavailable full source stores. The [86 checks](../external/86ad.tsv), [38k checks](../contacts/38k_gene_arms.tsv), [96gd checks](../external/96gd0104.tsv) and [97r08](97r08_09.tsv) cover full bodies, paired arms, P20 genes and the Tet RNA fits independently.

The [Conway Figure 1B labels](../../97_explanations/support/conway_panel_b.tsv) were transcribed from `work/retained/polycomb/conway/gr1.jpg` and checked against the retained XML statement. The [seven citation records](97ex_publications.tsv) include SHA-256 values of the local paper copies. The verification reads `work/downloads/literature`, falling back to the earlier synthesis reading copies of PMC4707072 and PMC11352909. A separate folder containing those two XML files can be supplied through `BAP1_MECHANISM_LITERATURE`. The published names in [Gretarsson et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11352909/) have a numbering discrepancy between a figure caption and the article body. The discussion follows the body. These checks identify printed labels. They do not validate a design or provide measurements in the Bap1 cohort.

To repeat the checks after the chapter outputs have been regenerated, use the mariner R prefix and offline astra decoder in [execution settings](../../documentation/execution.md). The full-size comparison in 11–13 resolves the original local large-file object by hash. 14–16 read `work/retained/contacts` and `work/retained/ring_dna`. The verification scripts do not fetch any input.

~~~bash
Rscript verification/rna/check_97ex0103.R
Rscript verification/rna/check_97ex0407.R
Rscript verification/rna/check_97ex0810.R
Rscript verification/rna/check_97ex1113.R
Rscript verification/rna/check_97ex1416.R
Rscript verification/rna/check_97ex1720.R
Rscript verification/rna/check_97ex_claims.R
Rscript verification/rna/check_97ex21.R
Rscript verification/rna/check_97ex_example.R
~~~
