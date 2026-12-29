# Launch the BAP1 R translation

Zara runs the commands below. Only the Goal in step 4 starts the scientific assignment. Read the [Goal](GOAL.md) for the outcome, [process](PROCESS.md) for the reading order and coverage, [style guide](STYLE.md) for examples, [equivalence checks](EQUIVALENCE.md) for corrections and [session instructions](AGENTS.source.md) for authority and reporting.

## 1. EC2 · Preserve the previous folder

Use the usual Ubuntu account. This one-time block renames the old directory on the same volume. It refuses to reuse a backup name or an existing session directory. There is no deletion step. If you already moved the old folder to a backup, skip to the alternative below.

```bash
cd /data2 &&
test -d /data2/codex/research &&
test ! -L /data2/codex/research &&
test ! -e /data2/research-before-r &&
test ! -L /data2/research-before-r &&
test ! -e /home/ubuntu/bap1-r-codex &&
mkdir -m 700 /data2/bap1-r &&
mkdir -m 700 /data2/bap1-r/examples &&
mv -T -n /data2/codex/research /data2/research-before-r &&
mkdir -m 700 /data2/codex/research &&
printf '%s\n' 'Ready for the Mac transfer'
```

If the final message does not appear, inspect the paths before continuing. After the move the backup is at `/data2/research-before-r/`. Never repeat this block to retry a transfer.

**Only if you already moved the original elsewhere yourself**, use this instead. The research destination must be absent or empty.

```bash
test ! -L /data2/codex/research &&
mkdir -p -m 700 /data2/codex/research &&
test -z "$(ls -A /data2/codex/research)" &&
test ! -e /home/ubuntu/bap1-r-codex &&
mkdir -m 700 /data2/bap1-r &&
mkdir -m 700 /data2/bap1-r/examples &&
printf '%s\n' 'Ready for the Mac transfer'
```

## 2. Mac · Send the full folder and four style references

Use the same `ec2` alias as the original transfer. This copies the contents of the research folder, including hidden files, into the new destination. The second command copies four reference scripts into the sibling workspace. No remote comparison pass or exclusions. Keep the Mac source unchanged during the run. The transfer log stays beside it.

```bash
(
  set -o pipefail
  /opt/homebrew/bin/rsync -rlpt --partial --info=progress2 --stats \
    /Users/zakiralibhai/codex-research/research/ ec2:/data2/codex/research/ &&
  /opt/homebrew/bin/rsync -rtv \
    /Users/zakiralibhai/early-modality/viz_sections/section_05_coordinated_changes.R \
    /Users/zakiralibhai/early-modality/viz_sections/section_33_multi_mark_diffbind_integration.R \
    /Users/zakiralibhai/early-modality/viz_sections/section_96_escaper_histone_vs_rna.R \
    /Users/zakiralibhai/early-modality/viz_sections/section_102_k119ub_peak_methylation.R \
    ec2:/data2/bap1-r/examples/ &&
  printf '%s\n' 'Research folder and examples transferred'
) 2>&1 | tee -a /Users/zakiralibhai/codex-research/bap1-r-upload.log
```

Wait for the transfer confirmation. If interrupted, repeat step 2 before starting the session.

## 3. EC2 · Start the dedicated terminal

Open a persistent terminal on EC2. If already in a dedicated tmux or Screen window, use that window.

```bash
screen -S bap1-r
```

Inside it, run the block below. The [setup helper](prepare_session.py) uses the original private Python environment and its TOML writer. It reads the previous Codex configuration for marketplace settings, Slack plugin selection and reasoning effort. It writes a [new default configuration](translation.toml) in a separate home, stages five instructions and creates the R and working directories. It refuses to overwrite differing files. Leave the old home and its server alone.

```bash
cd /data2/bap1-r &&
export CODEX_HOME=/home/ubuntu/bap1-r-codex &&
set -o pipefail &&
/data2/codex/work/environments/astra/bin/python -E -s -B \
  /data2/codex/research/discussion/r-translation/prepare_session.py \
  2>&1 | tee -a /data2/bap1-r/setup.log &&
codex login --device-auth &&
codex remote-control start &&
codex --cd /data2/bap1-r
```

Use the same ChatGPT account and workspace. Complete the device sign-in yourself. The private home keeps its own authentication, pairing and history. If sign-in or pairing is interrupted after setup succeeded, leave the installed files in place. Retry the login or Remote Control command in this same shell.

The profile follows the [original CLI arrangement](../../astra-bap1/SETUP.md#remote-control-in-cli-01780). It uses the default configuration for this home. Leave off `--profile`, `--strict-config` and `--no-daemon`. No old research hook or weekly usage target is installed. The handoff, standing instructions and context reminders carry the new assignment across transitions.

## 4. Codex · Connect and launch

In `/status`, look for the sibling workspace, GPT-6.3 Astra and the `bap1-r` permissions profile with approvals set to never. Open `/rc` and pair your device if needed. Send this message in the EC2 terminal so you can find the right conversation on the paired device.

```text
Leave the Goal unset. Reply with BAP1_R_READY, your working directory and the R output path from AGENTS.md. Verify the private Slack destination in AGENTS.md using read-only identity and conversation checks. Confirm that Slack reply-reading and sending tools are available. Report any missing access or old discovery instructions. No sends, file changes, delegation or analysis.
```

On the paired device, open the conversation with that reply and send `Reply only BAP1_R_LINKED`. Confirm the reply appears in the same EC2 terminal. If Slack is missing, check `/apps` and `/plugins` in this new home. If the old research assignment appears, check the active home and working directory. Fix any supervision issue before launching. No pilot or data preflight.

Paste the following **once** in the EC2 Codex terminal.

```text
/goal Reimplement every scientific calculation in the BAP1 investigation in readable, interactive R. Read and follow AGENTS.md, GOAL.md, STYLE.md, PROCESS.md and EQUIVALENCE.md in /data2/bap1-r/. I authorize autonomous execution, verification, reruns and focused subagents on this EC2 machine for this assignment. Write the complete deliverable under /data2/codex/research/R/ and preserve the existing record. Build in dependency order and teach the science through numbered, executable chapters organized by question. Reproduce historical errors, document them and separately correct unambiguous mistakes. Quantify the consequences. Use my verified private Slack conversation as specified in AGENTS.md for progress, decisions and completion. Continue independent work while awaiting replies. Complete the full collection, reading guide, coverage record and real-data comparisons. Identify unresolved gaps and tell me when the folder is ready to transfer.
```

Once the Goal is active, detach from Screen with **Ctrl-A**, then **D**. Leave the session running.

## Reconnect

```bash
screen -r bap1-r
```

If the CLI itself exited, use the same home and resume the existing translation from the picker. Do not launch a duplicate Goal.

```bash
cd /data2/bap1-r &&
export CODEX_HOME=/home/ubuntu/bap1-r-codex &&
codex --cd /data2/bap1-r resume
```

Progress lives in `/data2/codex/research/R/HANDOFF.md` and `/data2/codex/research/R/verification/coverage.tsv`. Private Slack updates follow the prior cadence of roughly one per active day, earlier for decisions or problems, and a completion report.

## Mac · Bring the folder home after completion

Wait for confirmation that all writers have stopped. Stage the returned tree beside the current Mac copy. Repeat this transfer if interrupted.

```bash
(
  set -o pipefail
  cd /Users/zakiralibhai/codex-research &&
  /opt/homebrew/bin/rsync -rlpt --partial --info=progress2 --stats \
    ec2:/data2/codex/research/ research-return/ 2>&1 | tee -a bap1-r-return.log &&
  test -s research-return/R/README.md &&
  test -s research-return/R/verification/coverage.tsv &&
  printf '%s\n' 'Returned tree ready at research-return/'
)
```

After the success message, close editors writing to the old folder. This optional placement step retains it as `research-before-r/`. Stop if that name is taken or if you made new local edits during the run.

```bash
cd /Users/zakiralibhai/codex-research &&
test -s research-return/R/README.md &&
test ! -e research-before-r &&
test ! -L research-before-r &&
mv -n research research-before-r &&
mv -n research-return research
```

Start reading at `~/codex-research/research/R/README.md`.

## Where the agent works

The dedicated Codex CLI and Remote Control use `/data2/bap1-r/` and the new `research/R/` directory as the two writable project locations. Keep temporary files, caches and private installations in the sibling. Use paths relative to the R project for portable files. Document external dependencies separately.

The original [temporal analysis](../../investigations/temporal_order/code/temporal.py#L22) uses the old absolute path for both reads and writes. Keep that path available for reading. The original [activation script](../../code/activate.sh) also points caches into the old work tree. Isolate any replay that would write there.

The helper stages the four companion documents and the active copy of AGENTS.source.md named AGENTS.md in the sibling. The translation session leaves the [old research hook](../../astra-bap1/setup/hooks/README.md#astra-recovery) inactive and uses narrower permissions than the [previous setup](../../setup/astra.permissions.toml). The Mac discussion instructions stay in the archive. No additional storage mount is required.

Use [the input inventory](../../manifests/inputs.tsv), [retained products](../../manifests/retained_files.tsv) and [software records](../../REPRODUCE.md#software-and-execution-records) as references when each study needs them. The [previous handoff](../../CONTINUATION.md) belongs to the completed investigation.

