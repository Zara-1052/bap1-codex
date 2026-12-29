# 65 · Which histone changes recur?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/65_histones/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the fixed-region figure](06_development/figures/fixed_regions.pdf). Adult mutant H2AK119ub decreases are more common where normal controls lose the mark during development when averaging over full peaks. This excess weakens at summits and depends on normal density and context. The chapters below trace the answer back to how a region, a fragment and a comparison were defined.

| Question | Open | Measurement or check |
| --- | --- | --- |
| Which laboratory releases used full widths, summits or selected-site PCA? | [65a–g · Report versions](01_runs/README.md) | [Window and counting sensitivity](01_runs/figures/counts.pdf) |
| Do active and repressed control peaks gain the opposite mark? | [65h–m · Cross-mark contrasts](02_crossmark/README.md) | [Date and normalization references](02_crossmark/figures/references.pdf) |
| Which fragment rules generated individual peak files? | [65n–r · Peak provenance](03_adult/README.md) | [Direct comparisons](03_adult/figures/fragment_class.pdf) and [one tied maximum](03_adult/figures/tied_height.pdf) |
| When is a change in one list accompanied by a change in another? | [65s–v · Peak-list support](04_overlap/README.md) | [Developmental opportunity](04_overlap/figures/development.pdf) and [ATAC comparisons](04_overlap/figures/adult.pdf) |
| Why did the spatial permutation return misleading expectations? | [65w–x · Legal placements](05_placement/README.md) | [Corrected expectations](05_placement/figures/placement.pdf) |
| Does the adult phenotype persist outside the adult peak list? | [65y–z · Direct count analysis](06_development/README.md) | [Paired results](06_development/tables/held.tsv) and [measurement width](06_development/tables/summit_share.tsv) |

Each guide distinguishes the primary interpretation from historical calculations. Use the [R root](../README.md) as your working directory. For a connected EC2 run first satisfy the listed [measurement prerequisites](../20_fragments/README.md), [ATAC](../64_atac/README.md), [public reference](../59_masking/README.md), [31b and 31i](../31_panels/README.md), then proceed through the subchapters. Run [65w](05_placement/section_65w_placement_inputs.R) before [65t2](04_overlap/section_65t2_overlap_membership.R), and 65t before 65s2. The supplied project tables let you start later. Historical permutation draws, old script variants and failed attempts are optional. No part of the direct developmental analysis requires significance from the old placement test.

The [run checks](../verification/rna/65_runs.md), [cross-mark checks](../verification/rna/65_crossmark.md), [SEACR checks](../verification/rna/65_adult.md), [overlap and direct measurement checks](../verification/rna/65_overlap.md) and [selected report checks](../verification/rna/reports/README.md) link the calculations to their recovered outputs and explain the remaining gaps.
