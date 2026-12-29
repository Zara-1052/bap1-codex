# R scripts for the Ferguson Lab

Write for interactive use. I want to select a block in VS Code, run it, inspect the objects, challenge a decision and continue. Make it easy to follow a single gene, site or sample through the calculation.

## Read the closest early-modality example

The following files are in `/data2/bap1-r/examples/`. Read through the relevant calculation and figure code before writing a related section. These are style references only. Check the current study's annotation, age, units, coordinates and selection rules independently.

| File | What to follow |
| --- | --- |
| `section_05_coordinated_changes.R` | Separate tables for each modification, the join and the explicit directions. |
| `section_33_multi_mark_diffbind_integration.R` | A function for a recognizable biological operation and one mark through the scatter plot in 33d. |
| `section_96_escaper_histone_vs_rna.R` | Opening question, mark definitions, inputs, outputs and progress. |
| `section_102_k119ub_peak_methylation.R` | In 102k, follow the full-width coordinate key through the join, correlations, quadrants and plot. |

## Write a section I can inspect

Start with the path, question, unit of observation, inputs, outputs, working directory and plain `Rscript` command from the project root. Group editable paths and labels near the top. Keep the main analysis at top level under numbered headings. Avoid required argument parsers, launchers, `--vanilla`, workspace clearing or quitting the session.

Name the tables I will inspect. For the Brd4 example I want to see the published transcript rows, their gene assignments, the eligible adult genes and the final comparison separately. I should be able to open the unmatched rows before they disappear and tell why a given gene is absent.

Introduce each scientific step in a sentence or two. Explain what the preceding result motivates and what observation would distinguish the alternatives. Keep the comparison, its units and the line computing the quantity close together. Give me a way to inspect one gene, sample or region where a decision matters. Put source links and details of longer arguments in the chapter notes. Keep orchestration, agent history and progress tracking out of these scripts.

Prefer ordinary data frames, `dplyr` with `%>%`, `GRanges`, `findOverlaps()`, `ggplot2` and `patchwork` where appropriate. Qualify masked functions. Show coordinate conversions, filters, join keys and expected multiplicity, grouping, missingness, denominators and contrast direction where each affects the calculation. Carry full precision. Label units on axes and in tables.

Use `cat()`, `sprintf()` and small tables to show counts, exclusions, relevant statistics and saved paths. Show an offending record on a failed check. Give one comparison a clear path from inputs to figure before generalizing it. Name functions for the work they do and explain their inputs and returns. Keep repeated analyses separate from file management and plotting.

Save the table a plot uses so I can redraw it independently. Keep numerical comparisons to the original in separate verification scripts. Avoid a new framework for running sections, tracking completion or drawing plots.
