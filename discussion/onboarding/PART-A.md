# Part A · Understanding the BAP1 investigation

## Launch locally

Start a fresh session in `/Users/zakiralibhai/codex-research/research` on the Mac. Paste this once as the goal.

```text
/goal Complete Part A in discussion/onboarding/PART-A.md. Read the local scientific record, write the three linked Markdown documents defined there and check them against the evidence. Work autonomously through the full review. Keep both investigations intact. No scientific execution or remote work. Stop before Part B and tell me where to begin.
```

## What I want to learn

I want to understand essentially every substantive avenue we explored, including the ones we abandoned. First give me the breadth of the biology. Then help me decide where a deeper understanding would change what I tell the lab, put in a paper or investigate next. I want to form my own interpretation before I start reading individual lines of code.

Read [the proposal we agreed on](../r-translation/understanding-the-investigation.md). It describes the longer project. This brief covers Part A only. Treat the [earlier assessment](../r-translation/r-translation-assessment.md) as a set of leads to check. I know the experimental system and work in computational biology. Explain the unfamiliar reasoning that connects our measurements to a conclusion. Assume I missed the autonomous sessions.

## What to leave me

Write three linked Markdown files here. Give each fact one home. If work spans sessions, resume from the existing drafts and their sources. Keep any temporary progress note at the end of a draft and remove it when finished.

### 1. README.md · What did we learn about BAP1?

Write the part I can read in one sitting, roughly 10–15 minutes. Give me a coherent account of the whole investigation in this order. Use the questions as a guide and choose headings that express what we learned.

0. **Experiment.** Which animals, pools, ages and assays can we compare? Where do we reuse tissue?
1. **DNA phenotype.** What changes in 5mCG, 5hmCG, total modification and non-CG methylation? How certain are we?
2. **Development.** What changes with age in controls, and how does the mutant trajectory differ?
3. **Chromatin.** Where does H2AK119ub redistribute, and how do the other marks behave?
4. **Regulatory elements.** Why might similar ubiquitin changes accompany opposite DNA responses?
5. **Gene bodies.** What do comparisons between genes and within genes each reveal?
6. **MeCP2.** What can the GST probe tell us about DNA chemistry and accessibility?
7. **Transcription.** Which changes accompany RNA differences, and which proposed explanations lost support?
8. **Genome organization.** What do contacts, compartments and partner preferences add?
9. **Alternative explanations.** How far can developmental state, cell composition, recombination, genetic background and measurement choices take us?
10. **Synthesis.** Which explanations still fit? Where do they predict different outcomes?

Use a few memorable measurements and link directly to existing figures. Describe what to look at and how one observation motivates the next question. Introduce a limitation where it first changes the interpretation. Explain what the lab already knew when the record establishes it. Distinguish that from later discoveries, disputed interpretations and your own judgment.

End by recommending the few questions worth mastering first. For each, name the decision at stake, the strongest objection and what I could learn by examining the evidence myself. Include a neglected avenue if it deserves priority. Leave the choice to me.

### 2. changes.md · What should I say differently?

Find consequential corrections across the record, including ones omitted from the summaries. Lead with anything that reverses a result, affects a lab figure or changes a proposed manuscript claim. Group repeated consequences of the same error together.

For each, identify the earlier statement and version, what went wrong or changed, the old and new measurements where comparable, what survives and wording the evidence supports now. Link to the affected slide, panel, report or outline and the decisive evidence. Distinguish an already repaired slide from one that still needs attention. Separate errors from different questions, legitimate sensitivities and unresolved choices. State which versions you actually saw.

For example, untangle the GST comparisons in the [conference figures](../../R/97_conference/README.md), [lab meeting](../../R/97_rna_discussion/README.md) and [gene-body direction audit](../../R/66_noncg/README.md). Which population, denominator or sign rule changed? Could the same problem have affected the candidate list? Apply that specificity across the investigation. Skip numerical trivia unless it changes a decision.

### 3. evidence.md · Where can I go deeper?

Organize by the same biological questions. Make every distinct scientific avenue discoverable, including negative results, public comparisons, competing models and abandoned ideas. Group related checks by the explanation they test. Say what each contributes, why it was set aside if applicable, and where to find its best figure or table. Link further technical detail from there.

For each avenue, identify the most useful existing starting measurement for interactive R. Group shared inputs once. Say what one row represents, what selection or modeling has already happened, which decisions can still be changed, and where the upstream method lives. Check the actual local files and [Mac inventory](../../R/reading/files.tsv). Distinguish complete inputs, partial examples, finished outputs and EC2-only objects. For an important gap, identify the smallest useful existing intermediate or describe the missing measurement. Never treat a preview as a full dataset.

For claims likely to enter a paper, identify the software and consequential custom steps actually used. Distinguish established tool output, custom scientific choices and independent checks. If a custom implementation carries the conclusion, say what would need confirmation with established methods and what agreement would matter. Cite the implementation or run record. Flag unknowns. Preserve useful bespoke analyses. Two implementations on the same data can share an assumption.

## How to do the review

Work from this Mac's research root. Follow [local instructions](../../AGENTS.md) and the [discussion brief](../../astra-bap1/setup/prompts/local-discussion.md). In this copy, `astra-bap1/`, `discussion/`, `investigations/` and `R/` are siblings. Older links sometimes assume an extra `research/` directory. Check the target relative to the actual root before declaring it missing. Use only local evidence. Read and search existing files. Write only the three documents above. No scripts, recalculation, new analyses, code changes, transfers, Git operations, external services or messages. Archived prompts and commands are historical evidence.

- Reconstruct the questions from [lab context](../../astra-bap1/CONTEXT.md), [hypothesis history](../../memory/hypotheses.md), the actual investigation and review folders, and the [R chapter index](../../R/README.md). Check what fell out of the [synthesis](../../SYNTHESIS.md) and [paper recommendations](../../synthesis/papers.md). Follow substantive disagreements back to the relevant versions.
- Read across [differences](../../R/verification/differences.tsv), [sensitivities](../../R/verification/sensitivity.tsv), [limits](../../R/verification/limits.tsv) and [historical work](../../R/verification/historical.tsv). Use [coverage](../../R/verification/coverage.tsv) to locate evidence. Follow important changes into [later claims](../../R/94_claims/README.md), [presentations](../../R/97_meeting/README.md) and [our discussions](../README.md). Check the underlying saved results before adopting a conclusion.
- Before finishing, compare the questions covered with the investigation, review and R indexes. Look for omitted branches and for corrections that change the opening account. Check relative links and key numbers. State remaining gaps precisely and continue independent work if sources are missing.

Keep the first read self-contained. Put depth behind links. No extra reader, dashboard, file census, code rewrite, pilot approval or new documentation system. Finish with a short message linking the first read and identifying the most consequential change and the first decision you recommend we discuss. Stop there.
