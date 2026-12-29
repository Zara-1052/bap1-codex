# Which notebook records are copies?

> [Mac reading edition](../../../MAC.md) · [View this page in the book](../../../index.html#read/verification/core/catalog/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The vault preserves older scientific claims and their corrections. A second copy supplies no additional mice or measurements. Start with [the path crosswalk](paths.tsv). The original [catalog](../../../../notebook/Catalog/Inventory.tsv) uses the former Mac layout. Here the source column starts in the returned research folder.

## Source versions

- [Local check](verify_snapshot.py) · [log](../../../logs/core/catalog_snapshot_1.log). Resolve the 1,324 inputs in the recorded inventory. All 1,191 distinct digests agree. The December 20 `discussion/README.md` was subsequently edited. Its earlier bytes survive at [codex/discussion/README.md](../../../../codex/discussion/README.md). The choice is supported by its recorded SHA-256. The original split and indexing code ran in verification mode only in a private copy. It recovered 851 retained parts and 896 link targets, including 14 multi-part documents. [Exact original line ranges and bytes](parts.tsv) reconstruct all 820 retained originals.
- The 504 excluded entries comprise 311 machine and other text outputs, 133 duplicate paths, 53 navigation or logistics documents and seven transcripts. These counts describe the old **notebook** selection only. They do not exclude the originals from the R translation. The local replay starts from the archived path roster. It does not assert that this roster contains every document added after December 20.
- [R reconstruction](check_bundles.R) · [log](../../../logs/core/catalog_bundles_2.log). The earlier [grouping manifest](../../../../notebook/Catalog/Packaging/contents.tsv) has 328 parts from collections 01–06. The original local packer independently recomputed groupings and offsets. The R calculation then reapplies headings, separators and the reversible path-marker change. It matches the [recorded sizes](local_counts.tsv), every [input byte span](content_ranges.tsv) and all [451 local file hashes](bundles.tsv). The first [word-count attempt](../../../logs/core/catalog_bundles_1.log) interpreted escape letters as separators. The rerun tests the actual ASCII whitespace bytes used in the source.

## What v1 and v2 mean here

The earlier 184-file set is the folder named **v2**. The 267-file set called “Final” by the packaging script is the one named **v1**. There are 183 common files. The only earlier file left out was the second Contacts collection. Its three notes survive in a plain-text replacement together with 83 new detailed audit documents. The two versions map to all 739 underlying part appearances. The audit is entirely local. It does not verify receipt by a remote service.

[547 embedded-code markers](copied_markers.tsv) in 325 copies match 287 lines of 152 underlying records, including markers inside the rendered HTML readers. Use `original` and `original_line` to inspect the actual code. High-precision intervals and their tests belong to the corresponding study chapters. For the separately numbered [33 figure duplicates](../../external/97mt01_copies.tsv), see [the slide guide](../../../97_meeting/README.md).

From research/R with the [recorded environments](../../../documentation/execution.md), run the astra Python interpreter with `-B verification/core/catalog/verify_snapshot.py` and private TMPDIR, then `Rscript verification/core/catalog/check_bundles.R`. Only these provenance checks need the historical collections. No project output depends on the temporary reconstruction.
