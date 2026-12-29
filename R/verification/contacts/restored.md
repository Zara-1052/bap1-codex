# Checking the contact calculations after storage cleanup

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/contacts/restored.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Verification index](README.md) · [32](32.md) · [35](35.md) · [37](37.md) · [38](38.md)

The original cell comparisons were done before the large contact matrices were retired. The historical receipts remain in this directory. [Rebuilt comparisons](../../index.html#dir/verification/contacts/rebuilt) use a fresh copy of the original method against the same R measurements. Scripts with names beginning `archive_` under [iterations](../../index.html#dir/verification/contacts/iterations) preserve the earlier verification code. Those historical scripts require files that are no longer present.

The scripts below are **verification only**. None supplies an R analysis with its answer. Use the [documented EC2 software](../../documentation/execution.md) from `research/R`, with the astra interpreter in `RETICULATE_PYTHON`, mariner Rscript on PATH and an empty, writable private `TMPDIR`. Keep threading at one per numerical library for these comparisons. A returned research folder can be read without that temporary storage. Recreate the private data only when repeating these tests.

## Promoters and matched partners

| Layer | Earliest input for the new reference | Comparison to R |
|---|---|---|
| [32b](check_32b.R) | [Native reader](regenerate_32_reference.py) opens each of the twelve 5 kb laboratory Coolers. It keeps each NPY stream as a losslessly compressed ZIP member and compares all depth and coverage files bytewise with surviving records. | All [2,464,760,232 integer cells](rebuilt/32b_pixels.tsv) and [coverage fields](rebuilt/32b_map_depth.tsv) agree. [228 stream digests](32b_reference_files.tsv) · [generation](../../logs/contacts/regenerate_32_reference_1.log) · [check](../../logs/contacts/check_32b_rebuilt_1.log). |
| [32i](check_32i.R) | [In-memory computation](reference_promoter.py) uses the new short-range maps, surviving promoter coordinates and the six sets of [independently verified weights](32h.tsv). The two widths use identical validity masks. | All [762,942,600 single-precision entries](rebuilt/32i_values.tsv), and the separate [distance expectations](rebuilt/32i_expectation.tsv) give the same comparisons as before. [12 in-memory NPY lengths and digests](rebuilt/32i_reference_files.tsv) · [log](../../logs/contacts/check_32i_rebuilt_3.log). |
| [35a](check_35a.R) | [Coarsening](regenerate_35_reference.py) starts from the rebuilt 5 kb streams and the original point-specific weights. Compare the R coarsening with each new age and method in single precision. | All [189,127,680 cells](rebuilt/35a_cells.tsv) agree and all four [expectation tables](rebuilt/35a.tsv) agree within their original decimal limits. Native expectation files are byte-identical to the archived exports. [Input digests](35_reference_inputs.tsv) · [new digests](35_reference_products.tsv) · [generation](../../logs/contacts/regenerate_35_reference_2.log) · [check](../../logs/contacts/check_35a_rebuilt_1.log). |
| [35b](check_35b.R) | The historical companion measurements come from axis25.parquet. Their order and coverage are checked in [34](34.md). Each of the five comparisons uses a separate library set. | [152,766,780 measurements](rebuilt/35b.tsv) agree exactly. [Model inputs and scores](rebuilt/35c.tsv), [opportunity and preference masks](rebuilt/35d2.tsv), [histone features](rebuilt/35g.tsv) and [all 24,622,880 held-out forecasts](../../logs/contacts/check_35_forecasts_rebuilt_2.log) also reproduced. |
| [38a](check_38a.R) | [Independent genic assignment](regenerate_38_reference.py) uses the surviving gene and peak chemistry tables, the core ATAC and gene tables, both quantification archives and the common CpG grid. The original checks of the grid, sample order and integer count hashes run on every chromosome. | [19 new file digests](38a_reference_files.tsv) · [all genic fields](rebuilt/38a_genic.tsv) · [Kirrel3 and other rankings](rebuilt/38g12_rankings.tsv). All 6,152,154 sites and 295,303,392 site percentages agree exactly. [Generation](../../logs/contacts/regenerate_38_reference_1.log) · [check](../../logs/contacts/check_38a_rebuilt_1.log) · [rank check](../../logs/contacts/check_38g12_rebuilt_1.log). |

The [catalog](rebuilt/35_origins.tsv) checks the 589 named paths in the [original manifest](../../../investigations/contacts/results/retained.tsv). Of these, 268 still exist, 228 are reconstructed as NPY streams, 12 as promoter arrays and 81 as coarsened maps or companion tables. The archived catalog gives **lengths**, without content digests. The new digests identify this replay. Agreement of the measurements themselves was tested separately against R. The [catalog comparison](rebuilt/35_inventory.tsv) is limited to those 589 entries. [Log](../../logs/contacts/check_35_inventory_rebuilt_3.log).

The [last comparison](check_rebuilt.R) reconciles the present evidence against the original comparisons. Earlier runs separated the two ages or five partner panels. The last comparison concatenates them in their previous order and treats blank and missing row numbers alike. All [224 field checks in 23 reports](rebuilt/independent_checks.tsv) agree, including previous maxima, missingness and first differing records. [Comparison sizes](rebuilt/comparison_sizes.tsv) · [log](../../logs/contacts/check_rebuilt_1.log).

```sh
"$RETICULATE_PYTHON" -B -u verification/contacts/regenerate_32_reference.py
Rscript verification/contacts/check_32b.R
Rscript verification/contacts/check_32i.R
"$RETICULATE_PYTHON" -B -u verification/contacts/regenerate_35_reference.py
Rscript verification/contacts/check_35a.R
Rscript verification/contacts/check_35b.R
Rscript verification/contacts/check_35c.R
Rscript verification/contacts/check_35d2.R
Rscript verification/contacts/check_35g.R
Rscript verification/contacts/check_35_forecasts.R
Rscript verification/contacts/check_35_inventory.R
"$RETICULATE_PYTHON" -B -u verification/contacts/regenerate_38_reference.py
Rscript verification/contacts/check_38a.R
Rscript verification/contacts/check_38g12.R
Rscript verification/contacts/check_rebuilt.R
```

The [first 35 reference replay](../../logs/contacts/regenerate_35_reference_1.log) stopped at a missing P13 short-range matrix. [The first renewed catalog check](../../logs/contacts/check_35_inventory_rebuilt_1.log) located the separate promoter loss. An [initial promoter check](../../logs/contacts/check_32i_rebuilt_2.log) stopped during local module import. The corrected check imports the file into a module namespace. Those attempts supplied no measurements to the current verification.

## Nuclear contacts and chapter 19

Two distinct checks are possible. To recompute the R science from the original reads packaged as 5 kb maps, start with [32b](../../32_promoters/section_32b_maps.R) and [37c](../../37_nuclear/section_37c_coarsen.R). In a fresh working tree 37c creates twelve 25 kb Coolers. [37c2](../../37_nuclear/section_37c2_independent_maps.R), [37d2](../../37_nuclear/section_37d2_masks.R) and [37e](../../37_nuclear/section_37e_partner_counts.R) can use them directly. These twelve large Coolers were retired. The [maps by sample](../../37_nuclear/tables/lab25.tsv), [R grid · EC2 preview](../../index.html#file/37_nuclear/tables/lab25_grid.rds), all R network products and the [earlier pixel comparison](37c_12.tsv) remain.

To test the saved 37e results against a **new native calculation**, use the commands below. [The lab comparator](regenerate_37_lab.R) uses hictk 2.2.0 with one candidate file in a private R temporary directory. The original files are read by zoomify. Balance opens only the 25 kb candidate. The [native comparison](regenerate_37_reference.py) independently regroups every nonzero 5 kb pixel by chromosome and sums all fine pixels sharing a 25 kb address, including those collapsing to the diagonal. Comparing the ordered keys checks the absent zeros too. It then computes the original chromosome and interval statistics on that same candidate. To avoid keeping all twelve files simultaneously, each sample receives the saved 37d2 mask. [The support check](check_37c.R) independently intersects the twelve newly computed masks and compares every weight and retained bin. The 100 kb maps and seven public 25 kb maps use the original mask selection in the native replay directly.

Use the same private `TMPDIR` throughout. Analyses read the original laboratory measurements. All new reference matrices go under this directory. The optional `BAP1_NETWORK_REFERENCE` overrides that location with a new subdirectory. The [path resolver](rebuilt_references.R) also lists overrides for 32, 35 and 38. Commands assume `RETICULATE_PYTHON` points to the astra interpreter.

```sh
for age in P13 adult
do
  for library in ctrl_M1 ctrl_M2 ctrl_M3 mut_M1 mut_M2 mut_M3
  do
    BAP1_25_SAMPLE="${age}_${library}" Rscript verification/contacts/regenerate_37_lab.R
  done
done
"$RETICULATE_PYTHON" -B -u verification/contacts/regenerate_37_reference.py
Rscript verification/contacts/check_37c.R
Rscript verification/contacts/check_37e.R
Rscript verification/contacts/check_37_order_rebuilt.R
for group in lab100 lab25 public_unmasked
do
  HIC_TRACE_STUDY="$group" Rscript verification/contacts/check_37_to_19.R
  HIC_TRACE_STUDY="$group" Rscript verification/contacts/replay_37_crossproducts.R
done
Rscript verification/contacts/check_37_bridge.R
Rscript verification/contacts/check_37_rebuilt.R
```

[The chapter 19 trace](check_37_to_19.R) isolates individual denominator contributions for five genes. In the [direct block test](replay_37_crossproducts.R), the raw Me1 calculation now groups original 5 kb pairs inside the R sparse matrix. The other comparisons start at the supplied 100 kb lab and 25 kb public maps. These checks need no surviving laboratory 25 kb Cooler. The [check of the original arithmetic order](check_37_order_rebuilt.R) compares preserved R matrices from the earlier run, whose products used the original order of multiplication, against the newly reconstructed native matrices. To generate a fresh R matrix set in that order, first run 37c and then [rebuild_37_order.R](rebuild_37_order.R) in a new copy. It is separate from the primary R estimates.

### Verification of the 25 kb handoff

The [conversion register](rebuilt/37_conversion_logs.tsv) links the twelve successful commands and checks the original 5 kb input hash before conversion, after conversion and after reading the final contact matrix. All hashes match the archived input manifest. All final variance criteria are below 10⁻⁵. [Register checker](check_37_conversion_logs.R) · [tests](rebuilt/37_conversions.tsv) · [log](../../logs/contacts/check_37_conversion_logs_1.log).

The [first P13 control run](../../logs/contacts/regenerate_37_P13_ctrl_M1_1.log) wrote its network, then stopped on an R parse error after a wrapper edit. Its [original wrapper](iterations/regenerate_37_lab_first.R) and [first comparator](iterations/regenerate_37_reference_first.py) remain separate. A [complete repeat](../../logs/contacts/regenerate_37_P13_ctrl_M1_2.log) used a second destination, `network_repeat`, and restored clean execution. The [comparison](check_37_repeat.R) verified all weight and mask values, totals and input fields. Both [network products](rebuilt/37_repeat_digests.tsv) have identical digests despite timestamp-dependent Cooler hashes. The second control log names both versions of the verification program. Its initial digest precedes the switch from a dense pixel check to a sparse integer sum. The reader records its actual version at invocation, the same as the clean repeat. [Checks](rebuilt/37_repeat.tsv) · [log](../../logs/contacts/check_37_repeat_1.log).

The [second 37c comparison](rebuilt/37c.tsv) tested the [12 regenerated maps](rebuilt/37c_maps.tsv). The native pixel test checks each sparse nonzero address and count against independently grouped 5 kb observations, amounting to **2,372,069,723 tuples** representing 6,369,551,763 total contacts. There was no difference in the normalized weights, individual eligibility, or the 87,196 25 kb bins in the common mask. The six adult independent contact probes agreed, with a 1.30 × 10⁻²⁶ maximum difference in the centered quantile check. [Comparison log](../../logs/contacts/check_37c_rebuilt_1.log) · [network check for the 12 laboratory maps](rebuilt/37e_lab25.tsv). The latter comparison is byte-identical to the original 37e laboratory comparison.

[All 98 source-bin contributions](rebuilt/37_to_19.tsv) and [the reconstructed block effects](rebuilt/37_bridge.tsv) reproduced the earlier numerical discrepancies at 19d. This includes the six 25 kb inputs for Me1, regenerated directly in R from the 5 kb pixels. All three result tables for the chromosome blocks are byte-identical to the corresponding records before retirement. [Exact field comparison](rebuilt/37_bridge_inputs.tsv) · [recount of Me1](../../logs/contacts/replay_37_blocks_lab25_1.log) · [100 kb replay](../../logs/contacts/replay_37_blocks_lab100_1.log) · [public replay](../../logs/contacts/replay_37_blocks_public_unmasked_1.log) · [combined log](../../logs/contacts/check_37_bridge_rebuilt_1.log).

The [31-map check in the original summation order](rebuilt/37_order_lab100.tsv) verifies all **54,615,708 entries** in the 28 fields used in chapter 19, with no differing values. This comparison uses freshly regenerated native tables and the earlier saved R products, after verifying the stored SHA-256 signatures. [Field checks](rebuilt/37_order_fields_lab100.tsv) include the other 37e summaries and chromosome blocks. Outside the input columns used by 19d, the largest observed/expected shift is 1.14 × 10⁻¹³, well within the 10⁻⁹ absolute criterion. [Log](../../logs/contacts/check_37_order_rebuilt_1.log).

### Agreement across all network measurements

[The native generation log](../../logs/contacts/regenerate_37_reference_1.log) covers the twelve 100 kb laboratory maps, seven public maps with their own masks and those seven again with shared support. All ten [companion tables](rebuilt/37_native_exports.tsv) agree byte for byte with the archived depth, support, source and coverage reports. The [full reference index](rebuilt/37_references.tsv) includes these 26 and the twelve reconstructed 25 kb laboratory maps. Its 38 measurements count 2,566,722 per-bin records. Different masks and resolutions reuse reads.

[The 37e comparison](rebuilt/37e_lab100.tsv) includes 354,462,098 entries. The 53,901,466 entries required to match at zero tolerance all do. Among the remaining 300,560,632 entries, 100,331,939 differ numerically because the two implementations add terms in different orders. Every field passes its original criterion of 10⁻⁹ absolute plus 10⁻¹¹ relative for weighted sums, or 10⁻¹¹ relative alone for balanced trans totals. The largest absolute difference is 5.07 × 10⁻⁷ on the 100 kb P13 control M3 balanced trans total of 102,297,903.01348. This is below 5 × 10⁻¹⁵ relative. [All 38 measurements](../../logs/contacts/check_37e_rebuilt_1.log).

The [final reconciliation](check_37_rebuilt.R) compares all 5,624 per-field records with their earlier results, including the count and size of every recorded discrepancy. It also checks all 31 entries in the source-order register and every affected chapter 19 estimate. [All 158 checks](rebuilt/37_reconciliation.tsv) agree exactly. [Log](../../logs/contacts/check_37_rebuilt_1.log).

To repeat the separate P13 control comparison, run these commands after the twelve-map tests above. The [conversion log checker](check_37_conversion_logs.R) verifies the supplied job transcripts separately.

```sh
BAP1_NETWORK_REFERENCE="$TMPDIR/network_repeat" BAP1_25_SAMPLE=P13_ctrl_M1 Rscript verification/contacts/regenerate_37_lab.R
Rscript verification/contacts/check_37_repeat.R
Rscript verification/contacts/check_37_conversion_logs.R
```
