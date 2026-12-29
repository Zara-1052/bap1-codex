"""Run with astra -B from research/R after combining the local evidence.
A recorded command is different from a completed scientific comparison.
Read the source-specific limitations in coverage.tsv alongside these logs.
"""
from pathlib import Path
from collections import defaultdict,Counter
import csv,hashlib,re

def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def save(path,header,lines):
    with path.open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header.split())
        w.writerows(lines)
def file_hash(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
sections={str(p):file_hash(p) for p in sorted(Path().glob("[0-9][0-9]_*/**/section_*.R"))}
records=defaultdict(list)
for n,r in enumerate(read(Path("verification/coverage.tsv")),2):
    records[r["section"]].append((n,r["status"],r["evidence"]))
commands=defaultdict(list)
inspected=0
# Direct one-section receipts only. Multi-command drivers are documented
# separately. A literal error printed by an intentional stop can occur
# inside an overall successful command. The exit line takes priority.
find=re.compile(r"\bRscript[ \t]+(?:\./)?([\w./-]*/section_[\w.-]+\.R)\b")
status=re.compile(r"^\s*(?:status=|exit=|exit |Exit status: )(\d+)\s*$",re.M)
dated=re.compile(r"^(?:Sun|Mon|Tue|Wed|Thu|Fri|Sat) \w{3} +\d+ \d\d:\d\d:\d\d UTC 2026\s*$")
logs=sorted(Path("logs").glob("*/*.log"))
logs+=sorted(Path("verification/core/reading").glob("refresh_*/*.log"))
logs+=sorted(Path("verification/core/reading").glob("reader_*/*.log"))
for log in logs:
    data=log.read_bytes()
    text=data.decode(errors="replace")
    lines=text.splitlines()
    head="\n".join(lines[:12])
    tail="\n".join(lines[-12:])
    hits=set(find.findall(head)).intersection(sections)
    quant=log==Path("logs/rna/10b.1.log")
    if quant:
        assert sum(x.startswith("Processed ") for x in lines)==14
        hits.add("10_rna/section_10b_reads.R")
    if len(hits)!=1:continue
    script=hits.pop()
    signatures=re.findall(r"^([a-f0-9]{64})\s+[*]?(?:\./)?"+re.escape(script)+r"\s*$",head,re.M)
    assert len(set(signatures))<=1
    if not signatures and log.parent.name.startswith("reader_"):
        signatures=[r["sha256"] for r in read(log.parent/"inputs.tsv") if r["path"]==script]
    version=signatures[0] if signatures else ""
    identity="not recorded" if not version else ("same bytes" if version==sections[script] else "other revision")
    exits=status.findall(tail)
    if exits: completed="exit "+exits[-1]
    elif quant:completed="14 paired libraries reported"
    elif "Execution halted" in tail:completed="halted"
    elif lines and dated.fullmatch(lines[-1]):completed="terminal date only"
    else:completed="no terminal status"
    commands[script].append([str(log),hashlib.sha256(data).hexdigest(),version,identity,completed])
    inspected+=1

details=[]
overview=[]
keys=Counter()
for section,h in sections.items():
    run=commands[section]
    details.extend([[section,*c] for c in run])
    current=[c for c in run if c[3]=="same bytes" and c[4]=="exit 0"]
    explicit=[c for c in run if c[4]=="exit 0"]
    ended=[c for c in run if c[4]=="terminal date only"]
    evidence=records[section]
    if current:
        chosen=current[-1]
        signal="exit 0 and matching script"
    elif explicit:
        chosen=explicit[-1]
        signal="exit 0 without current script hash"
    elif ended:
        chosen=ended[-1]
        signal="terminal date without exit code"
    elif section=="10_rna/section_10b_reads.R":
        chosen=run[0]
        signal="14 adult library totals"
    elif section=="65_histones/01_runs/section_65a_early_ub_counts.R":
        chosen=run[0]
        signal="interrupted after full spans, separate paired pass in 65a2–7"
    elif section.startswith("67_snp_blocks/"):
        chosen=run[-1] if run else None
        signal="missing strain panel"
    else:
        chosen=run[-1] if run else None
        signal="inspect other evidence"
    keys[signal]+=1
    overview.append([section,h,signal,chosen[0] if chosen else "",len(run),len(current),
                    ",".join(str(e[0]) for e in evidence),
                    " | ".join(dict.fromkeys(e[1] for e in evidence)),
                    " | ".join(dict.fromkeys(e[2] for e in evidence))])
    if signal=="inspect other evidence":print("Inspect",section,run[:1])
save(Path("verification/core/direct_commands.tsv"),"section log log_sha256 recorded_script_sha256 identity end_record",details)
save(Path("verification/commands.tsv"),"section current_sha256 recorded example_log direct_logs matching_exits ledger_rows role_status evidence",overview)
print(len(overview),"numbered sections",inspected,"individual logs")
print(dict(keys))
print("Recorded identity and exit",Counter((c[4],c[5]) for c in details))
print("No role yet",sum(not t[6] for t in overview))
