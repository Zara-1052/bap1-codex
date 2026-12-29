# 02lm · Which other experiments can we identify?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/02_lab_materials/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The twelve Emx1 labels next to the bulk DNA libraries in a planning workbook belong to a **stranded total RNA submission**. Each genotype has six entries, with two flagged for low material. The sheets alone establish neither a purified forebrain DNA comparison nor the success or failure of RNA sequencing.

## Follow a label

[02lm01](section_02lm01_assay_labels.R) uses the literal submission label. For control 1 the mix record is on row 19 and the submitted record on row 31. Compare [the linked rows](tables/emx_labels.tsv), [numbers by genotype](tables/emx_summary.tsv) and [workbook versions](tables/workbooks.tsv). The same section keeps the spelling `Crtl` as part of the [separate August 2026 submission](tables/submitted_batch.tsv).

In [02lm03](section_02lm03_file_pairs.R) one August group and mark has one submitted label. Two lanes and two mates give four files per library. [All 48 expected names](tables/lane_pairs.tsv) match the archived roster. Their original FASTQs are absent from both recorded locations. The [three surviving alignment screens](../63_chromatin_identity/README.md#what-the-three-surviving-260812-screens-establish) cover selected pairs. No present byte count can be inferred from them. The [eight P12 H2AK119ub BAMs](tables/early_ub_identity.tsv) refer to a separate set. Each first read agrees with the public accession and the genotype and number in the filename. A first read cannot exclude a mixed file.

## Which tracks can be compared?

[02lm02](section_02lm02_pilot_tracks.R) uses a single fixed interval on chromosome 1 as a read and coordinate check. Inspect [the first track's native runs · plain TSV](../reading/tables/02_lab_materials/tables/example_runs.tsv). Of the million bases, 641,550 have a stored zero and all contribute to the mean of 0.672. See [coverage, means and file identities](tables/pilot_coverage.tsv). Four CTCF tracks give one per genotype within each preparation. The single mutant DNMT3A track cannot measure a genotype contrast. The twelve 2025 treatment tracks have no established pairing to the August 2026 submission.

[02lm04](section_02lm04_search_scope.R) repeats [the historical name search](../../manifests/grant_scope.md). It checks [25 currently available roots](tables/search_scope.tsv). The one [matching name](tables/search_hits.tsv) identifies the DNMT3A track in a Bap1 mutant. Another label or a location outside this search could conceal additional data.

## Execution

Read the returned tables on a laptop. Full execution requires the original EC2 inputs. Run 01 and 04 independently. Use [02a](../02_chromatin_signals/section_02a_tracks.R) before 02. Run 03 after 01 with the saved [20a metadata](../20_fragments/tables/public_metadata.tsv) and [63f screen](../63_chromatin_identity/tables/screen.tsv), or regenerate them using [20a](../20_fragments/section_20a_libraries.R) and [63f](../63_chromatin_identity/section_63f_screen.R). See [the audit](../verification/external/README.md#assay-availability) for current versus recorded file counts.
