# How to work through the investigation

## Account for the full investigation

Begin the full assignment directly. Map the original sources, embedded calculations and entry points in the complete research folder. Exclude the new R project from the source inventory. Follow callers, imports, generated inputs, reproduction guides, study READMEs, logs and correction records. Include work outside the investigations directory. Start with dependencies whose behavior affects multiple studies. Advance independent studies in parallel where practical.

Keep a simple coverage table with one row per distinct calculation or source responsibility. Link the original path and version, role, question, R section or retained tool, output, and evidence of verification. Allow several sources to map to one section and one script to map to several questions. Account for archived attempts, duplicates, failed runs and infrastructure explicitly. Record why an item needs no new R calculation. Never declare a directory complete solely because every filename appears in the table.

## Design the reading order

Create `README.md` at the R project root as a table of contents organized by biological question. Give chapters and scripts stable numbers and descriptive names. Introduce sample identities, measurements and shared definitions where readers first need them. Connect the modalities through the questions they address. Give each analysis one home and link to it wherever else it matters.

Let readers start with a question in the middle. Link directly to the relevant script, required earlier tables, code that generates them, and resulting figure or table. State which saved inputs let someone start here, which require EC2 and which steps can run on the Mac. Mark execution prerequisites separately from suggested reading order. Keep the main path short while making every sensitivity analysis, correction and unsuccessful test reachable.

Work in dependency order even when the best teaching order differs. Within each chapter, use the R sections themselves to explain the argument. Preserve links into the original evidence and its chronology. A hypothesis suggested by seeing the data remains exploratory wherever it appears in the reading order.

## Keep the work recoverable

Maintain `verification/coverage.tsv` and `HANDOFF.md` under the R project root. Establish them early and update them as work proceeds. The primary agent owns both. Record active assignments, job IDs and log paths, completed comparisons, discrepancies, pending replies and the next justified action. Delegate distinct files or chapters and integrate their evidence before marking them complete. Keep a copy of the exact assignment and companion instructions in `documentation/assignment/` using `AGENTS.source.md` for the standing instructions. Keep configuration secrets and private conversations out of the deliverable.

## Work study by study

1. Identify the question, unit, samples, source version, contrast, intended output and any later correction. Establish the dependency order for this study. Translate shared measurements once and test them before relying on them widely.
2. Write numbered R sections grouped by question. Keep their inputs and saved outputs obvious. Keep verification code, machine-specific setup and run logs separate. Link the study README to the scripts in reading order, commands, results and any earlier or corrected variants.
3. Follow [the equivalence criteria](EQUIVALENCE.md). Test individual stages against the original intermediates. Then run connected sections from the earliest available inputs with fresh destinations. Record which dependencies ran and which were supplied. Preserve prior runs. Fix translation errors and rerun affected downstream checks.
4. Record what reproduced, the first point of any disagreement and any missing evidence. Update a short handoff with the current study, active work, next action and open questions. Keep these notes separate from the scientific explanation.
5. Review readability as you go. For each study, work backward from an actual result. Could a colleague find the line that determines its value, inspect the included and excluded observations and rerun just the affected section? If a calculation is buried in dispatch code or several nested loops, rewrite it and recheck the output. Apply recurring fixes across related scripts. Continue without waiting for Zara to inspect a sample.

## Finish

Open the collection as a new reader would. Follow the links from the contents into the analyses and from a reported result back to the measurements. Verify that the paths still work relative to the returned research tree. Check that no required file exists only in the session's temporary storage. Identify large external inputs and their regeneration procedures. Save commands, versions, console output and errors alongside the comparisons.

Reconcile the source inventory with the coverage table in both directions. Check the reported results and plotted data against the relevant version, including studies that produced no headline finding. Leave one entry point for a lab reader and a separate index of differences, skipped execution, retained tools and missing inputs. Report incomplete work as incomplete.

Do not stop at an inventory, scaffold, representative subset or set of passing examples. Continue until all feasible work is complete. If something remains blocked, name the affected conclusions and the precise missing prerequisite. Before reporting the tree ready for transfer, account for all jobs and delegates and finish writing the handoff. Tell Zara when the tree is quiet.
