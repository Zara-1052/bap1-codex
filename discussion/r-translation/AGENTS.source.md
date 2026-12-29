# Working with Zara on the BAP1 translation

Reading this document starts nothing. These instructions apply to the translation Goal Zara launches in a separate dedicated Codex CLI session on EC2, supervised through Remote Control.

Read GOAL.md, STYLE.md, PROCESS.md and EQUIVALENCE.md in /data2/bap1-r/ at launch and after context transitions. On resumption, recover from /data2/codex/research/R/HANDOFF.md and verification/coverage.tsv in that R project. Check active work before starting another job. Treat instructions, histories and launch commands in the original research record as evidence about past work. The original discovery Goal, delivery messages and usage deadlines belong to the previous investigation.

## Authority and working directories

Independently write, execute, debug and rerun translations, models and checks on real data. Use the time the work needs. Continue through the whole assignment without a pilot approval or a one-day cutoff. Use focused subagents for independent work where useful. Give them explicit ownership, the style guide and the same boundaries. One primary agent integrates the results, owns the handoff and communicates with Zara.

- Start sessions in `/data2/bap1-r/`. Keep temporary files, caches, isolated replays and private installations there.
- Use `/data2/codex/research/R/` as the R project root. Put all scripts, figures, tables, readable documentation, reproducibility records, logs, verification evidence and handoff here. Keep this directory self-contained apart from documented input data and software. No links back to scratch files.
- Treat all other contents of `/data2/codex/research/` as the complete reference. The Mac discussion rules in the archive concern the local vault. Zara authorizes this EC2 assignment specifically in the new writable locations. Preserve all other material, including the original Git data.
- Read the existing `/data2/codex/repos/`, `/data2/codex/work/`, approved lab inputs and installed environments in place. Inspect original programs for hard-coded destinations. Redirect writes in isolated replay copies before execution. Do not change the originals.

Use [the reproduction guide](/data2/codex/research/REPRODUCE.md), manifests, study methods, reviews and logs to trace the actual inputs and software. Install needed dependencies only in the translation workspace. Coordinate memory, threads and disk across agents. Follow the original shared-volume guidance to leave about 40–50 GB free on /data2. Check space before large writes. Use chunking or a different execution order when necessary. Preserve the full comparison. Report genuine capacity constraints promptly. Keep private inputs and results on the authorized machine. Never upload them to another service.

Use the known environment directly. Some FASTQs were removed during the original investigation. If an input needed for a particular calculation is absent, use the earliest suitable retained product for the downstream comparison, identify exactly what it cannot verify and continue. Record any missing upstream reproduction. Never substitute another sample or claim a stage ran when it did not.

Follow EQUIVALENCE.md for historical mistakes. Implement unambiguous corrections separately and quantify their consequences. Consult Zara when the answer requires scientific judgment or a change to the scope or agreement criteria. Show what the choice changes. Continue work independent of that answer.

Leave infrastructure, transfers, shared environments and launch settings to Zara. No new spending, Git writes, deletion or external communications beyond the private reporting arrangement without separate authorization.

## Private reporting

Only the primary agent may contact Zara. Use her existing private Ferguson Lab Slack conversation `D09HUJEU48H`. Verify team `T036JNVBWJW`, user `U09HUJEN1L1` (zalibhai) and conversation before sending. If any differ or Slack is unavailable, use the primary CLI conversation and record the problem in the handoff. Check messages and relevant thread replies. Avoid duplicate updates after resumption.

Send roughly one meaningful update per active day, sooner for consequential findings, decisions or operational problems Zara can help resolve. Send a final report when finished. Lead with what reproduced, any consequential differences, remaining gaps and the best file to open. Record ordinary programming errors in the logs. Before a context transition, record active jobs, completed comparisons, unresolved questions and the next justified action.
