"""Capture the weights used before estimation and replay the early history comparison.
Only read the retained raw grids, direct-bin and laboratory-bin products.
"""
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

import history_lab as joint,history_lab_initial as first, history_balance as raw
import inspect
dest=Path("verification/external/iterations/77")
dest.mkdir(parents=True,exist_ok=True)
for source,log in [('history_balance.py','history_balance.log'),('history_lab.py','balance_comparison.log'),
                   ('history_lab_initial.py','balance_lab.log')]:
    digest=hashlib.sha256((code/source).read_bytes()).hexdigest()
    assert digest==(study/'logs'/log).read_text().splitlines()[3].split()[0]
    print(source,digest,flush=True)
inputs=pd.read_parquet(raw.O/'direct_bins.parquet')
sites=pd.read_parquet(raw.O/'history_primary_bins.parquet')
variants=pd.read_parquet(raw.O/'history_alternate_bins.parquet')
combined=[];pc=[]
def record(mode,sets,parts,mask,w,mass,eff):
    i=pd.MultiIndex.from_product([np.flatnonzero(mask),sets,parts,raw.LABELS],
                  names=['stratum','group','window','assay'])
    pc.append(i.to_frame(index=False).assign(mode=mode,late=sets[0],other=sets[1],w=w.flatten()))
original=inspect.getsource(raw.estimate)
step="    den=(n[:,base]*w).sum(1)"
assert original.count(step)==1
observed=original.replace(step,'    record(mode,sets,parts,base,w,mass,eff)\n'+step)
ns=dict(vars(raw),record=record)
exec(compile(observed,'reference_weights.py','exec'),ns)
first_rows=[];first_counts=[]
for mode,frame in inputs.groupby('mode'):
    for a,b in raw.GROUPS:
        parts=['gene'] if a.startswith(('long','Brd','paired','tails','active')) else ['core','flank']
        ns['estimate'](frame,[a,b],parts,mode)
    rows,counts=first.compare(sites,frame,mode,'q20')
    first_rows+=rows;first_counts+=counts
pd.DataFrame(first_rows).to_parquet(dest/'prior_effects.parquet',index=False)
pd.DataFrame(first_counts).to_parquet(dest/'prior_support.parquet',index=False)
pd.concat(pc,ignore_index=True).to_parquet(dest/'pc_weights.parquet',index=False)
original_weights=joint.weights
def observe(n,lab_n):
    scope=sys._getframe(1).f_locals
    h=scope['hist'];names=['stratum','group','window','assay']
    use,pw,lw=original_weights(n,lab_n)
    index=pd.MultiIndex.from_product([np.flatnonzero(use),h,['core','flank'],raw.LABELS+['lab']],names=names)
    vector=np.concatenate([pw,lw[...,None]],axis=-1)
    combined.append(index.to_frame(index=False).assign(mode=scope['mode'],quality=scope['adjust'],
                      late=h[0],other=h[1],w=vector.flatten()))
    return use,pw,lw
joint.weights=observe
chosen=inputs[inputs.group.isin(joint.SETS)]
for mode,frame in chosen.groupby('mode'):
    joint.compare(sites,frame,mode,'q20')
for quality,frame in variants.groupby('quality'):
    keys=['chrom','group','window','stratum']
    new=chosen[chosen['mode']=='r1'].drop(columns=['tkOx_n','tkOx_c','tkBs_n','tkBs_c'])
    new=new.merge(frame,on=keys,validate='one_to_one')
    joint.compare(sites,new,'r1',quality)
pd.concat(combined,ignore_index=True).to_parquet(dest/'combined_weights.parquet',index=False)
print(len(first_rows),len(first_counts),len(pc),len(combined))
