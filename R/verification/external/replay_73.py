"""Original functions only for checking memberships. No analysis reads these replays."""
from pathlib import Path
import hashlib, os, sys
import numpy as np
import pandas as pd
root=Path('..').resolve()
os.environ.update(RESEARCH=str(root), WORK=os.getenv('BAP1_WORK','/data2/codex/work'),
                  REPOS=os.getenv('BAP1_REPOS','/data2/codex/repos'))
study=root/'investigations/tet_reference'
code=study/'code'
sys.path[:0]=[str(code),str(root/'code/core')]

import raw_profiles as raw, calibrate as cal, direct, quality_summary as qual
dest=Path('verification/external/iterations/73')
dest.mkdir(parents=True,exist_ok=True)
for src in ['raw_profiles.py','calibrate.py','transfer_genes.py','pair_genes.py','quality_summary.py','direct.py']:
    print(src,hashlib.sha256((code/src).read_bytes()).hexdigest(),flush=True)
q=raw.windows()
key=['group','window','chrom','start','end']
q[key].to_parquet(dest/'windows.parquet',index=False)
targets=direct.targets()
targets[key].to_parquet(dest/'targets.parquet',index=False)
# Capture every raw call index before and after the core priority rule.
# The index on the pandas input repeats between chromosomes. Use its
# physical record number in the ordered parquet stream as a unique key.
for run,label in raw.RUNS.items():
    x=pd.read_parquet(raw.K/f'{label}.parquet').reset_index(drop=True)
    x['event']=np.arange(len(x),dtype='i4')
    rows=[]
    for num,d in x.groupby('chr'):
        parts=cal.assign_group(d[['pos','event']],f'chr{num}',q)
        rows.append(parts[['event','group','window']])
    hit=pd.concat(rows,ignore_index=True)
    print(label,len(hit),flush=True)
    hit.to_parquet(dest/f'{label}.parquet',index=False)
keep=['pc_late','pc_late_distal','pc_early','pc_late_p7_0','pc_late_p7_2','pc_both_p7_2_distal',
      'long_both','long_neither','DMV','gc_late_pc_late','pc_late_isolated']
selected=q[q.group.isin(keep)]
z=pd.concat([cal.annotate(k,v,selected) for k,v in raw.RUNS.items()],ignore_index=True)
z['ch']=pd.Categorical(z.channel,categories=list(raw.RUNS.values())).codes.astype(int)
# Per-event fields retain order inside each group and window.
rows=[]
for (name,w),a in z.groupby(['group','window']):
    t=a[['group','window','channel','chr','pos','strict','y','cpd']].copy()
    for strict in [0,1]:
        yes=a.strict>=strict
        for code in ['none','density','p7','wt']:
            t.loc[yes,code+str(strict)]=cal.weights(a[yes],code)
    rows.append(t)
pd.concat(rows,ignore_index=True).to_parquet(dest/'weights.parquet',index=False)
# The independent .qual streams remain available for all six runs.
# Replay every archived sequence and high-quality identity assertion.
for run in direct.ORDER:
    a=qual.extract(run,run)
    high=a.quality>=20
    columns=['chrom','pos','strand','offset']
    pd.DataFrame(dict(first=~a.duplicated(columns),first_q=high&~a.assign(selected=high).duplicated(columns+['selected']))).to_parquet(dest/f'{run}_first.parquet',index=False)
    print(run,len(a),high.sum(),flush=True)
