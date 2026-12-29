# verification/rna/replay_69gd_control.py
# From research/R in astra. Remeasure the stored Parquet calls with the
# historical source. Never execute its command to collect external reads.
import hashlib
import inspect
import json
import os
from pathlib import Path
import sys
import pandas as pd

research=Path.cwd().parent
work=Path(os.environ.get('BAP1_WORK','/data2/codex/work'))
os.environ.update(RESEARCH=str(research),WORK=str(work),REPOS=str(work.parent/'repos'))
source=research/'investigations/granule_dna'
sys.path[:0]=[str(source),str(research/'code/core')]
import lambda_qc as q

out=Path(os.environ.get('GRANULE_CONTROLS_REPLAY','verification/rna/iterations/granule/lambda'))
out.mkdir(exist_ok=False,parents=True)
def retained(r,slot):
    assert slot=='prefix'
    path=work/'retained/granule_dna/controls'/(r.run+'_prefix')
    doc=json.loads((path/'complete.json').read_text())
    assert all(q.hash_file(path/k)==v for k,v in doc['products'].items())
    return doc
q.stream.stage=retained
records=[]
subsample=[]
def capture_calls(run,tag,strand,mode,h):
    code=hashlib.sha256(h.index.to_numpy(dtype='<i4').tobytes()).hexdigest()
    records.append(dict(run=run,rule=tag,strand=strand,context=mode,n=len(h),ordered_sha=code))
def chosen(run,mate,sub):
    for i in sub.index[::max(1,len(sub)//1000)]:
        subsample.append(dict(run=run,mate=mate,source_index=i))
q.capture_calls=capture_calls
q.chosen=chosen
text=inspect.getsource(q.run_lane)
for original,addition in [('                h=group[group.cg==c]','                capture_calls(r.run,tag,side,mode,h)'),
                          ('        sub=x[x.mate==mate]','        chosen(r.run,mate,sub)')]:
    assert text.count(original)==1
    text=text.replace(original,original+'\n'+addition)
exec(compile(text,'<run_lane with saved identities>','exec'),vars(q))
lanes=q.read(source/'results/runs.tsv')
results=[q.run_lane(r) for r in lanes.itertuples()]
calls=pd.DataFrame([row for y,d in results for row in y])
assert calls.to_csv(sep='\t',index=False)==(source/'results/control_calls.tsv').read_text()
q.write(pd.DataFrame(records),out/'members.tsv')
q.write(pd.DataFrame(subsample),out/'readback.tsv')
print(len(records),'exact subsets,',len(subsample),'direct checks')
