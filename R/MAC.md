# Reading the BAP1 investigation on a Mac

The [book](index.html) works offline in a browser. You can also open [README.md](README.md) in VS Code and use the Markdown preview. Keep this R folder inside the existing `research` folder. The original investigations and their reports live beside it.

## Where to start

- [Follow one gene from a CpG to a figure](documentation/changes.md#from-40-cpgs-to-one-point). In the Kirrel3 example, the first adult female control has 40 measured CpGs in the selected interval. Check [each call · plain TSV](reading/tables/38_gene_contacts/examples/Kirrel3/site_counts.tsv), [the corresponding sample means · plain TSV](reading/tables/38_gene_contacts/examples/Kirrel3/pool_bins.tsv) and [the figure](38_gene_contacts/figures/Kirrel3.pdf).
- [Compare four assignments of Brd4 transcripts](14_perturbations/README.md). The [genes that switch](14_perturbations/tables/brd4_adult_changed_membership.tsv) explain why an unchanged sample count can conceal a different model.
- [Inspect the age comparison](96_gene_development/README.md). Start at [the plotted changes](96_gene_development/figures/interaction_limits.tsv) and work back through [gene membership · plain TSV](reading/tables/96_gene_development/tables/genes.tsv), [position assignments · plain TSV](reading/tables/96_gene_development/tables/positions.tsv) and [pool levels](96_gene_development/tables/pool_levels.tsv).
- [Find a figure from a lab meeting](97_meeting/README.md) or [look up an original calculation](verification/map.html). The [evidence guide](verification/README.md) distinguishes comparisons on the same inputs from those beginning at a later retained measurement.

## Reading a calculation

Under an R example in the book, choose **Show saved output** to see the values printed when the example ran on EC2. In a numbered script, open **Saved results and checks** to trace each recorded responsibility. **Included R files** opens the helpers used in that section. Some scripts were only checked up to a missing input. Use the status and limitations alongside the log.

Search finds text in the guides and names in the file index. To locate a result by its original program, use [the evidence map](verification/map.html). The [gene viewer](38_gene_contacts/genes.html) works locally. The web reader uses the files in the `reading` folder, with no external scripts, server or account.

## Which files are here?

- **On this Mac** means the complete file is present. All original R source files, plain TSVs, figures and study logs are included. The guides and two interactive HTML files have local navigation for this edition.
- **Plain TSV** means the complete table was expanded into `reading/tables/` using its original directory and filename stem. The text is unchanged after decompression. This covers compact tables and selected worked examples, including the linked Kirrel3 counts and age assignments.
- **EC2 only** means the complete object stayed on EC2. Use the reader to see available column names, dimensions and example values. A table excerpt shows initial rows in file order, with a bound on the width. A list or array may show only some components. A sorted or filtered display applies to the rows shown. No subset here is an alternative input for a calculation.

For a complete local TSV, open the path displayed above the preview in VS Code. The [file inventory](reading/files.tsv) lists original paths, their sizes and SHA-256 values, local counterparts and available views. The browser's file list also shows files with no local counterpart. A chapter folder can be empty locally if all its data remain on EC2.

## Two file lists

The [EC2 file inventory](reading/files.tsv) starts at the full project and shows where each file can be read. The [Mac transfer list](reading/transfer.tsv) starts at this copy and gives the exact relative path and byte count of each file, including the reader itself.

The reading copy includes all 3,396 numbered R sections, the other source files, all 25,377 plain TSVs and 1,450 expanded tables. Small compressed tables were expanded up to 50,000 bytes, or 500,000 for a table linked in a current guide or the evidence map. Selected worked examples and membership tables use a larger allowance. The 182 chapter directories retain their original names. Raw alignments, count arrays and other working data remain on EC2.

## Where to run code

Use `/data2/codex/research/R` on EC2 for R commands, code examples and verification scripts in the chapters. Instructions about laptop reruns, package environments, earlier job states, size and checksums in the full project refer to the **complete EC2 snapshot**. Keep this smaller Mac edition for reading. Executing a script from this directory could fail on an omitted input or overwrite saved outputs.

The [original project handoff](HANDOFF.md) and [execution guide](documentation/execution.md) record that complete snapshot. The file `reading/ec2-contents.sha256` belongs to the EC2 project. This Mac copy has its own `verification/contents.sha256`. Source and evidence maps keep their original file names so that an EC2 path stays unambiguous.
