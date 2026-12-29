"""Capture the reference cut points, ranks, standardized design and pair costs."""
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

import transfer_genes as tg,pair_genes as pair,alternate_genes as alt
dest=Path("verification/external/iterations/73")
dest.mkdir(parents=True,exist_ok=True)
g,_=tg.primary()
p=tg.split_panels()
folds=tg.split_values(g)
n=p.groupby('group').train.transform('size')
r=p.groupby('group').train.rank(method='first')
pd.DataFrame(dict(id=p.index,group=p.group,tail=p['tail'],size=n,rank_in_cell=r)).to_parquet(dest/'tail_ranks.parquet',index=False)
bins=[]
for col,num in [('gc56',4),('pc56',4),('length',3)]:
    classes,limits=pd.qcut(p[col],num,retbins=True,labels=False)
    for i,x in enumerate(limits):
        bins.append(dict(variable=col,edge=i,boundary=x,n_equal=sum(p[col]==x)))
pd.DataFrame(bins).to_parquet(dest/'boundaries.parquet',index=False)
# No original output calls may write into the reference folder.
written=[]
pair.write=lambda x,path: written.append(path.name)
optimal=pair.optimal
def observe(a,b,n):
    print('Capturing',a.shape,b.shape,n,flush=True)
    assert n==100
    z=pd.concat([a,b])
    z.assign(id=z.index).to_parquet(dest/'z.parquet',index=False)
    np.save(dest/'distances.npy',pair.cdist(a,b,metric='sqeuclidean'))
    return optimal(a,b,n)
pair.optimal=observe
pair.main()
assert written==['raw_gene_pairs.tsv','raw_gene_balance.tsv']
for fold in [0,1]:
    p,comparisons,pairs=alt.choose(g,folds[fold],folds[1-fold],p.index,fold)
    a,b,mode=comparisons[0]
    pd.DataFrame(dict(id=p.index,group=p.group,strong=p.index.isin(a),
                      weak=p.index.isin(b))).to_parquet(dest/f'fold_{fold}.parquet',index=False)
