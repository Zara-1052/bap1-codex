# 04 · Which sequence was available for alignment?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/04_reference/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Three records describe mm10. [04a](section_04a_mm10.R) rebuilds the 22 major chromosomes and a second export of all 66 laboratory contigs from BSgenome. [04b](section_04b_indexes.R) decodes each Bowtie 2 index and checks the actual letters against the adjacent FASTA. Compare contigs by name. Dictionary and index order differ.

The historical alignment reference has **1,047,471,934 additional N bases** on autosomes, 42.53% of 2,462,745,373 bases. Where the lab sequence specifies a base there are no other differences. Among 20,383,623 reference CpGs, 12,562,357 have both bases specified in that reference. The [sequence table](tables/sequence.tsv), [index digests](tables/index_sequences.tsv) and [dictionary](tables/dictionary.tsv) show how to check each claim.

[04c](section_04c_bam_headers.R) reads the actual mapping commands. Of 162 unique recorded paths, 108 were readable and named the lab index. The [remaining paths](tables/alignment_sources.tsv) cannot establish which index was used. The trimmed mates were unavailable where those headers pointed. An N at one base need not preclude a fragment spanning it or smoothed signal across it. This mask is distinct from the [alternative placements](../05_support/README.md) in the DNA coverage audit.

Run 04a after [01b](../01_measurements/section_01b_common_cpg.R). Sections 04b and 04c read the installed references and the BAM sources listed in the original experiments. Full runs require EC2. The original compressed index archive was removed after extraction. All retained component hashes and CRCs and each decoded sequence were checked. The source does not record the original index builder command. [Masking investigation](../../investigations/masking/README.md) · [Index verification](../verification/core/indexes.tsv) · [Packed masks](../verification/core/packed.tsv)
