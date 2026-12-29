# Source and passage checks for 29rg

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_reagents/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Contents](README.md) · [Input histories](tables/requested_sources.tsv) · [Per-set outcomes](../verification/chromatin/fields/29rg04_receipts.tsv)

## Boundaries

`BAP1_WORK` defaults to `/data2/codex/work` on EC2. Original inputs are the shared `downloads/literature` collection, `retained/polycomb/epitope`, `retained/polycomb/downloads/literature` and the historical `scratch/synthesis_mechanism` collection under that root. For the last collection this includes the original retrieval logs, query pages, local record tables, article metadata, article copies and source receipts. Sections 29rg01–03 and 29rg06 save portable metadata. No article copies, images, network access or temporary analysis products are needed for the portable sections.

The [shared resolver](../../literature/get_papers.py) requested core metadata from Europe PMC, first by database-specific identifier and, only for a missing PMC record, by plain identifier filtered on exact PMCID. It required one result. The [earlier release](../../code/history/get_papers_epmc.py) then requested XML for open articles. HTTP 503 on six articles left [three of nine records](../../logs/lit_core.log). The [second route](../../logs/lit_read.log) used the public PMC archive for any PMCID, choosing the highest matching directory version if XML was absent locally. Both helpers permitted three attempts, 10 and 30 second connection and read timeouts, and three workers. These are historical settings only. The R check starts at saved responses and error receipts. The original network responses, fallback use on individual requests, version listings and retries cannot all be regenerated from these objects.

The [Polycomb wrapper](../../investigations/polycomb/code/papers.py) used its own destination. The [initial failures](../../investigations/polycomb/logs/papers.log) and [next request](../../investigations/polycomb/logs/papers_ids.log) survive. In the retained data, DOI 10.64898/2026.05.05.722847 has two entries. To distinguish that DOI lookup from the direct PubMed request, 29rg04 uses the logged response filename for this one ambiguity. The possibility of retrieving another entry today remains open. The mechanism review retained parallel completion receipts without its command lines. All review keys and values were checked independently of row order.

## Run and compare

From `research/R` run the eight R sections in order in the original `mariner_env`. The independent paragraph comparison uses the original `astra` interpreter and Python's XML parser. No comparison writes to the source files.

```sh
Rscript 29_reagents/section_29rg01_antibody_search.R
Rscript 29_reagents/section_29rg02_requested_sources.R
Rscript 29_reagents/section_29rg03_reading_copies.R
Rscript 29_reagents/section_29rg04_citation_matches.R
Rscript 29_reagents/section_29rg05_interference_screen.R
Rscript 29_reagents/section_29rg06_mechanism_search.R
Rscript 29_reagents/section_29rg07_review_sources.R
Rscript 29_reagents/section_29rg08_identifier_changes.R
/data2/codex/work/environments/astra/bin/python verification/chromatin/replay_29rg_xml.py
Rscript verification/chromatin/check_29rg01_05.R
Rscript verification/chromatin/check_29rg06_07.R
Rscript verification/chromatin/check_29rg08.R
```

Section logs are [01](../logs/chromatin/29rg01.1.log), [02](../logs/chromatin/29rg02.1.log), [03](../logs/chromatin/29rg03.1.log), [04](../logs/chromatin/29rg04.1.log), [05](../logs/chromatin/29rg05.1.log), [06](../logs/chromatin/29rg06.1.log), [07](../logs/chromatin/29rg07.2.log) and [08](../logs/chromatin/29rg08.1.log). [The first 07 run](../logs/chromatin/29rg07.1.log) used a reserved argument name. [The first verification run](../logs/chromatin/check_29rg01_05.1.log) read doubled quotes literally. The successful check reads tabular text using `read.delim()`. No numerical tolerance is involved.

* [Search and reading checks](../verification/chromatin/check_29rg01_05.R) and [results](../logs/chromatin/check_29rg01_05.2.log) verify all eight search hashes and strings, every record and both console previews against [the broad screen](../../investigations/polycomb/code/epitope.py) and [the focused screen](../../investigations/polycomb/code/epitope_text.py). Of 250 identifier requests across 47 sets, 234 succeeded and 233 remained after one documented exclusion. All 45 nonempty original sets agree, including missing fields and the order for commands with argument lists. All 177 re-extracted text copies match the retained text by SHA-256 and length, 11,666,560 bytes in total. This checks extraction, not interpretation.
* [Product control](../../investigations/polycomb/logs/product_control.log) and [direct XML](../../investigations/polycomb/logs/epitope_text.log) failed. Neither result is treated as a negative calibration. The [independent passage test](../verification/chromatin/replay_29rg_xml.py) and [log](../logs/chromatin/replay_29rg_xml.1.log) use the alternate reading copies only for a newly exercised screen. All 691 paragraph and table records and ten article summaries agree. The [source calls](../../investigations/polycomb/logs/epitope_references.log) supplied only metadata for three others.
* [Review check](../verification/chromatin/check_29rg06_07.R) and [log](../logs/chromatin/check_29rg06_07.1.log) compare 211 records across six searches, all eleven fields and order of [the 38-citation register](../../reviews/synthesis_mechanism/sources.tsv), and 31 local links. The original helper `reading_record.py` was retained outside the research folder. Its hash is in that log and its decisions are explicit in 29rg07. The [reported reading limits](../../reviews/synthesis_mechanism/scope.md) are manual observations.
* [Identifier check](../verification/chromatin/check_29rg08.R) and [outcomes](../logs/chromatin/check_29rg08.2.log) distinguish the [unrelated DOI](../../literature/acquisition.md) from a failed request with the wrong DOI prefix. The latter work was also indexed as PMC5806489 in [reciprocal.tsv](../../literature/reciprocal.tsv).
