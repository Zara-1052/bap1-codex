"""Verify common grids before grouping. Recover the first WT1 calculation."""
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

import same_regions as same
dest=Path('verification/external/iterations/75')
dest.mkdir(parents=True,exist_ok=True)
def signature(x):
    return hashlib.sha256(np.ascontiguousarray(x,dtype='<i4')).hexdigest()
source=(code/'same_regions.py').read_text()
initial=source.replace("('r2',counts[1]),","")
for s,log in [(initial,"region_wt1.log"),(source,"region_wt1_r2.log")]:
    digest=hashlib.sha256(s.encode()).hexdigest()
    print(log,digest)
    assert digest==(study/'logs'/log).read_text().splitlines()[3].split()[0]
(dest/'first_wt1.txt').write_text(initial)
# Import the original functions into an isolated namespace. The
# original guarded command block is never run.
first=dict(__name__='initial_same_regions')
exec(compile(initial,'initial_same_regions.py','exec'),first)
readout=[]
profiles=[]
q=first['sections']()
for chrom in same.AUTO:
    p,x,ev=same.get_grid(chrom)
    flag=np.isfinite(x[:,:,:,0]).all(2)
    present=flag.any(1)&(ev[:,:,0]>=0).all(1)
    for j,run in enumerate(same.ORDER):
        with np.load(same.K/'full'/run/f'{chrom}.npz') as f:
            for mode in ['r1','r2','r1_allpaired']:
                counts=f[mode].reshape(-1,2,2)[present]
                readout.append(dict(chrom=chrom,mode=mode,run=run,positions=signature(p[present]),
                   strands=signature(flag[present]),totals=signature(counts.sum(2)),C=signature(counts[:,:,1])))
    profiles.append(first['inputs'](chrom,q[q.chrom==chrom],[0,1,2,3]))
pd.DataFrame(readout).to_csv(dest/'strand_keys.tsv',sep='\t',index=False)
data=pd.concat(profiles,ignore_index=True)
assert not (data['mode']=='r2').any()
s,c=first['summaries'](data)
s.to_parquet(dest/'first_estimates.parquet',index=False)
c.to_parquet(dest/'first_associations.parquet',index=False)
final=pd.read_parquet(same.K/'same_regions_WT1.parquet')
assert data.equals(final[final['mode']!='r2'].reset_index(drop=True))
print('Identical shared WT1 windows before and after adding R2',len(data))
# Record eligibility before the window filters, including the
# symbol-only definition of the two paired sets in this study.
g,_=same.primary()
gp=dict(same.gene_groups(g))
pairs=same.read(same.O/'raw_gene_pairs.tsv')
for label in ['weak_loss','strong_loss']:
    gp[label]=g.name.isin(pairs.loc[pairs['tail']==label,'name'])&g.segment.eq('body')
pd.DataFrame(gp).to_parquet(dest/'gene_sets.parquet',index=False)
