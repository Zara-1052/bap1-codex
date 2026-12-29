"""Compact position identities from the original direct.py helpers.
Check the approved retained input path. Only write new verification files.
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

import direct
dest=Path("verification/external/iterations/74")
dest.mkdir(parents=True,exist_ok=True)
print('direct',hashlib.sha256((code/'direct.py').read_bytes()).hexdigest())
def signature(y):
    return hashlib.sha256(np.ascontiguousarray(y,dtype='<i4')).hexdigest()
q=direct.targets()
rows=[]
sets=[]
bins=[]
def capture(c,n,minimum,tag,out,p7,wt,tk):
    # Record precisely the uses in direct.matched. Grids of
    # identical channel counts make all later site arithmetic testable.
    use=(n>=minimum).all(1)
    rows.append(dict(chrom=chrom,mode=mode,support=tag,n=use.sum(),
                    positions=signature(np.flatnonzero(use)),
                    totals=signature(n.T),C=signature(c.T)))
direct.matched=capture
for chrom in direct.AUTO:
    with np.load(direct.K/f'{chrom}.npz') as f:
        p=f['p']
        early=f['raw'][:,::-1,1,:].reshape(-1,2).clip(0)
    for (group,win),j in direct.indexsets(p,q[q.chrom==chrom]):
        sets.append(dict(chrom=chrom,group=group,window=win,n=len(j),positions=signature(j)))
    density=np.searchsorted(p,p+101)-np.searchsorted(p,p-100)
    d=np.digitize(density,[3,6,10]).repeat(2).astype('i4')
    b=lambda v: np.digitize(v,[.15,.50,.85]).astype('i4')
    state=16*d+4*b(early.sum(1))+b(early[:,0])
    valid=np.isfinite(early[:,0])
    bins.append(dict(chrom=chrom,n=valid.sum(),indices=signature(np.flatnonzero(valid)),bin=signature(state[valid])))
    # Reference values enter only the omitted sums in matched(),
    # so a single unused row suffices for the support replay.
    unused=np.zeros((2,2))
    total=np.empty((len(p)*2,6),dtype='i4')
    mods=np.empty_like(total)
    for mode in direct.MODES:
        for j,run in enumerate(direct.ORDER):
            with np.load(direct.K/'full'/run/f'{chrom}.npz') as f:
                if mode=='r1_or_r2':
                    a=f['r1'];b=f['r2'];absent=~a.any(axis=1)
                    a[absent]=b[absent]
                else:a=f[mode]
                total[:,j]=a.sum(1)
                mods[:,j]=a[:,1]
        direct.sites(mods,total,unused,unused,unused)
    print(chrom,len(p),len(sets),len(rows),flush=True)
for label,data in [('windows',sets),('counts',rows),('strata',bins)]:
    pd.DataFrame(data).to_csv(dest/f'{label}.tsv',sep='\t',index=False)
