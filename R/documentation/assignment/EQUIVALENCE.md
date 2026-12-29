# What counts as reproducing a calculation?

Identify the exact version of the analysis and the inputs before looking for agreement. A historical analysis can reproduce perfectly and still have a documented flaw. Label that distinction. Keep reference outputs outside the calculation being tested.

## Why counts alone can mislead

An example from `investigations/perturbation_rna/` illustrates the issue. See `selected.py`, `verify_crosswalk.py`, the stable ID and locus verification section of the README and `results/published_transcript_discrepancies.tsv`. The source panel in `investigations/nuclear/panels.py` named `brd4_loss` differs from the broader `brd4` panel. The additional `long_genes` filter is a separate choice.

For adult, `brd4_loss`, loss direction, control expression threshold 10 and `long_genes=False`, these are the archived values under `results/`.

| Table | Selected | Background | Concordant among selected |
| --- | ---: | ---: | ---: |
| `selected_direction_metrics.tsv` | 92 | 15,178 | 65 |
| `selected_direction_metrics_parent_id.tsv` | 92 | 15,178 | 64 |
| `selected_direction_metrics_verified.tsv` | 91 | 15,179 | 64 |
| `selected_direction_metrics_strict.tsv` | 90 | 15,180 | 63 |

These are checkpoints. Derive the memberships independently. Compare the actual IDs, missing and conflicting assignments, signed effects and model inputs for each variant. Explain which records account for differences. Check the handling of tied quantile boundaries, the design matrix, the genomic block assignments and the clustered interval calculation. Preserve all four versions.

## Evidence for each analysis

- **Identity.** Check sample and library IDs, reference build, annotation and input versions. Compare exact keys, multiplicities, coordinates, overlaps, eligibility, exclusions, missing values, denominators and discrete decisions. Inspect records lost or duplicated in joins.
- **Measurements.** Compare unrounded values at the earliest meaningful stage and at the result. Check units, direction, normalization, grouping, weights, model formula, reference levels, uncertainty and multiple-testing families. For plots compare the data and transformations, then inspect the rendered labels, scales and grouping.
- **Precision.** Use exact checks for discrete results. Justify numerical tolerances for each method before judging agreement. Report the largest differences, affected records and any changed conclusions or threshold crossings. Never widen a tolerance to make a failure pass.
- **Randomness.** Preserve the sampling unit and procedure. Replay stored draws or assignments where available and distinguish that check from regenerating them. A shared seed across languages does not establish identical draws. Report any remaining uncertainty separately.
- **Independence.** Supplied intermediates can isolate a downstream check. Name the earliest input independently regenerated. Compare fresh outputs in a separate location. Prevent old caches, completion records or reference answers from standing in for a new calculation.

## When the original is wrong

Locate the first differing record or operation. Distinguish a translation mistake, a changed input, a numerical difference, a historical error and an unresolved discrepancy. Preserve the evidence before changing code.

Reproduce the historical behavior and explain the error. If the documented method and evidence establish a unique correction, implement and run it separately without waiting for approval. For example, a report may specify a contrast and the code may reverse its sign. First establish whether the calculation, label or report is wrong. Keep the historical output and corrected output side by side. Trace downstream effects through the affected tables, figures and claims. Report what changed in the estimates, membership, uncertainty and interpretation, including when the conclusion stays the same.

If multiple defensible corrections exist, describe what each changes and ask Zara before selecting one. Continue independent work. Keep deliberate sensitivity analyses distinct from errors.

For each claim record separately what was written, what ran, what matched, where the check started and what remains unknown. Link the commands, versions, logs and difference tables. A script that parses, a synthetic test and a real-data reproduction support different claims.
