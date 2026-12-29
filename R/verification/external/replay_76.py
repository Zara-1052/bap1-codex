"""Identity checks on all technical and quality supports.
Use the archived functions without entering any main or write block.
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

import technical as tech, rescan_summary as quality
dest=Path('verification/external/iterations/76')
dest.mkdir(parents=True,exist_ok=True)
for source in ['technical.py','technical_plot.py','chemistry.py','rescan_summary.py']:
    print(source,hashlib.sha256((code/source).read_bytes()).hexdigest(),flush=True)
genes,peaks=tech.definitions()
genes.to_parquet(dest/'bodies.parquet',index=False)
peaks.to_parquet(dest/'anchors.parquet',index=False)
qg,qe=quality.setup()
qg.to_parquet(dest/'q_bodies.parquet',index=False)
qe.to_parquet(dest/'q_anchors.parquet',index=False)
def digest(x):
    return hashlib.sha256(np.ascontiguousarray(x,dtype='<i4')).hexdigest()
def hash_regions(name,chrom,p,genes,elements,**meta):
    def n(starts,ends):
        return np.searchsorted(p,ends)-np.searchsorted(p,starts)
    body=n(genes.start,genes.end)
    core=n(elements.center-200,elements.center+201)
    flank=n(elements.center-2000,elements.center+2001)-n(elements.center-500,elements.center+501)
    valid=(core>0)&(flank>0)
    support.append(dict(kind=name,chrom=chrom,**meta,positions=digest(p),bodies=digest(body),
                  cores=digest(core),flanks=digest(flank),n=len(p),pairs=valid.sum()))
# Reuse only the original chemistry and eligibility steps. The
# program receives the same input arrays as in the referenced run.
support=[];early=[]
def screens(chrom):
    p,x,v=tech.get_grid(chrom)
    g=genes[genes.chrom==chrom]
    available=np.isfinite(x[:,:,:2,0]).all(2)
    y=np.where(available[:,:,None,None],x[:,:,:2],0).sum((1,3))
    live=available.any(1)
    y=y[live]/available[live].sum(1)[:,None]
    n,s=tech.rangesum(p[live],y,g)
    low=(n>=20)&(s<=.10*n[:,None]).all(1)
    early.append(g.assign(n=n,p0=s[:,0],p7=s[:,1],low=low))
    return p,x,v
def measure(chrom):
    p,x,ev=screens(chrom)
    g=early[-1]
    g=g[(g.group!='early_low_CGI')|g.low]
    e=peaks[peaks.chrom==chrom]
    common=np.isfinite(x[:,:,:,0]).all(2).any(1)&(ev[:,:,0]>=0).all(1)
    p=p[common];x=x[common];ev=ev[common]
    z=[]
    for run in tech.ORDER:
        with np.load(tech.K/'full'/run/f'{chrom}.npz') as f:
            z.append([f[k].reshape(-1,2,2)[common] for k in ['r1','r2','r1_allpaired']])
    full=np.stack(z,axis=-2)
    for control,subset in [('WT1',[0,1,2,3]),('WT2',[0,1,4,5]),('both',list(range(6)))]:
        m=full[:,:,:,subset,:]
        for mode,a in [('r1',m[0]),('r2',m[1]),('r1_or_r2',np.where(m[0].any(3,keepdims=True),m[0],m[1]))]:
            for layer in ['strand','dyad']:
                for spec in (['six','pooled'] if len(subset)==6 else ['single']):
                    pos,val=tech.measure(p,x,ev,a,layer,m[2],spec,mode)
                    hash_regions('technical',chrom,pos,g,e,control=control,mode=mode,layer=layer,support=spec,selection='main')
def record_quality(pos,measures,g,e):
    import sys
    scope=sys._getframe(1).f_locals
    hash_regions('quality',scope['chrom'],pos,g,e,control='both',mode=scope['mode'],
                 layer='dyad',support=scope['support'],selection=scope['search'])
    return pd.DataFrame(dict(i=[0]))
quality.aggregate_ranges=record_quality
for chrom in tech.AUTO:
    measure(chrom)
    quality.per_chrom(chrom,qg,qe)
    print(chrom,len(support),flush=True)
pd.DataFrame(support).to_csv(dest/'support.tsv',sep='\t',index=False)
pd.concat(early,ignore_index=True).to_parquet(dest/'early.parquet',index=False)
