# From research/R. Use astra python -B verification/contacts/check_log_review.py
# Reconcile the scoped log list with the reviewed program roles and
# original text hashes. No commands from the historical logs are run.
import hashlib
import csv,collections,re,pathlib,os
v=pathlib.Path('verification/contacts')
root=pathlib.Path('..')
files=list(csv.DictReader(open("verification/reference_files.tsv"),delimiter="\t"))
done=collections.defaultdict(list)
for x in csv.DictReader(open(v/'coverage.tsv'),delimiter='\t'):done[x['source']].append(x)

scope=r"^(investigations/(contacts|architecture|nuclear|gene_contacts|noncg|kinetics)|paper|reviews/(audit_contacts|architecture|paper[^/]*|synthesis_contacts|synthesis_partner_check|synthesis_gene_check|synthesis_scale_check|synthesis_reading|opus_audit/(hic_outside_note|astra_trans|genotype_sweep_dna_hic_rna|align_filters|code_main|upstream|coverage_matrix|provenance|astra_unreviewed|docfix|factcheck|final_factcheck)|opus_factcheck|opus_freshread)|synthesis/hic)/"
def within(s):
 if re.search(scope,s) or s in done:return True
 if s.startswith('logs/') and re.search(r'^logs/(nuclear|public_nuclear|external_hic|contact|kinetics|synthesis_(gene|partner|contacts)|lit_kinetic)',s):return True
 if s.startswith('synthesis/logs/') and re.search(r'(scale|brief|gene|contact|hic|refresh|chemistry|plot|label|figure|browser|viewer|explore|versions)',s):return True
 if s.startswith('logs/') and s.endswith('.log'):
  x=(root/s).read_bytes()[:2800].decode(errors='replace')
  if re.search(r'investigations/(contacts|architecture|nuclear|gene_contacts|noncg|kinetics)/',x):return True
 return False
def log_name(s):
 return (s.endswith(('.log','.log.txt','.out','.err','.log.gz')) or '/logs/' in s and s.endswith(('.txt','.tsv','.json','.bash','.sh')) or s.startswith('logs/') and s.endswith(('.txt','.tsv')))
logs=[x['source'] for x in files if log_name(x['source']) and within(x['source'])]
def role(s):
 if s.startswith('logs/'):return 'central'
 if s.startswith('reviews/opus_audit/'):return s.split('/')[2]
 return s.split('/')[1] if not s.startswith('paper/') else 'paper'


roles=list(csv.DictReader(open("verification/coverage.tsv"),delimiter="\t"))
for group in done.values():
    roles.extend(group)
links={(r["source"],r["section"],r["evidence"]) for r in roles}
mapping=list(csv.DictReader(open(v/"log_review.tsv"),delimiter="\t"))
assert len(mapping)==len(set(r["source"] for r in mapping))
assert sorted(logs)==sorted(r["source"] for r in mapping)
integrity=[]
for r in mapping:
    name=r["source"]
    payload=(root/name).read_bytes()
    text=payload.decode(errors="replace")
    if hashlib.sha256(payload).hexdigest()!=r["sha256"]:
        raise ValueError("Source version changed: "+name)
    if len(text.splitlines())!=int(r["lines"]):
        raise ValueError("Line count changed: "+name)
    if (r["reference"],r["section"],r["evidence"]) not in links:
        raise ValueError("No role remains for "+name)
    for key in ["section","evidence"]:
        if not pathlib.Path(r[key]).exists():
            raise FileNotFoundError(r[key])
    # Recover unexpected failures without equating a command's failure
    # with the status of the separate restored comparison.
    warning=bool(re.search(r"\b(?:exit|status)[=: ]+[1-9]\d*|Traceback \(|Execution halted|Command terminated by signal",text,re.I))
    if warning and r["record"] not in ("failed","mixed","interrupted"):
        raise ValueError("Unclassified execution exception: "+name)
    integrity.append((role(name),r["record"],warning))
counts=collections.Counter(integrity)
with (v/"log_groups.tsv").open("w") as h:
    out=csv.writer(h,delimiter="\t",lineterminator="\n")
    out.writerow(("area","record","explicit_failure","files"))
    for (area,record,failure),n in sorted(counts.items()):
        out.writerow((area,record,failure,n))
print("Scoped historical records",len(mapping))
print("Explicit failure markers",sum(warning for _,_,warning in integrity))
print("Zero exit examples are not a substitute for output comparisons.")
for label,n in collections.Counter(r["record"] for r in mapping).items():
    print(label,n)
