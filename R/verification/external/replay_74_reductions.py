"""Replay weights and locate the first rounding step for near-zero directions."""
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

import direct_summary as summary,direct
import inspect
dest=Path('verification/external/iterations/74')
print(hashlib.sha256((code/'direct_summary.py').read_bytes()).hexdigest())
# Record each weight before applying to a chromosome sample, without
# changing the mathematical operations of the source generator.
source=inspect.getsource(summary.binned)
line="        for adjustment in ['none','p7']:"
assert source.count(line)==1
obs=[]
def capture(match,q,active,tot,w,eff):
    d=pd.DataFrame(tot,columns=direct.LABELS)
    d[['%s_weight'%col for col in direct.LABELS]]=w
    obs.append(d.assign(mode=mode,group=group,window=window,match=match,bin=np.arange(q),common=active,
                        computed=eff.min()))
patched=source.replace(line,'        capture(match,q,active,tot,w,eff)\n'+line)
exec(compile(patched,'recorded_weights.py','exec'),dict(vars(summary),capture=capture),globals())
frame=pd.read_parquet(summary.O/'direct_bins.parquet')
for (mode,group,window),x in frame.groupby(['mode','group','window']):
    list(binned(x))
pd.concat(obs,ignore_index=True).to_parquet(dest/'weights.parquet',index=False)
cases=pd.read_csv('verification/external/74cd_near_zero.tsv',sep='\t')
p=summary.O/'direct_position_sums.tsv.gz'
d=summary.read(p)
roundtrip=pd.read_csv(p,sep='\t',float_precision='round_trip')
info=[]; numbers=[]
for ix,row in cases.iterrows():
    tags=['mode','group','window','support']
    select=(d[tags]==row[tags]).all(axis=1)
    chosen=d[select]
    input_bytes=roundtrip[select]
    for label,sub in [('stored',input_bytes),('parsed',chosen)]:
        values,_=summary.strict(sub)
        result=values[row.contrast,row.mark]
        interval=np.quantile(result[1:],[.025,.975]) if np.isfinite(row.lo_ref) else [np.nan,np.nan]
        info.append(dict(case=ix+1,stage=label,value=result[0],lo=interval[0],hi=interval[1]))
        cols=['tk_'+row.mark] if row.mark in ('one_each','projected') else []
        if cols:cols+=['comparator_'+row.mark] if row.support=='dyad4_wt2' else ['wt1_'+row.mark,'wt2_'+row.mark]
        else:cols=['wt1Bs','wt2Bs']
        numbers.append(sub[['chrom','n']+cols].melt(['chrom','n'],var_name='measure',value_name='total').assign(case=ix+1,stage=label))
pd.concat(numbers,ignore_index=True).to_parquet(dest/'case_inputs.parquet',index=False)
pd.DataFrame(info).to_parquet(dest/'case_steps.parquet',index=False)
print(pd.DataFrame(info).to_string(index=False))
