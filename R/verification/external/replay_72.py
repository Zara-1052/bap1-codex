"""Preserve design membership, input features, fold and loss for reference fits.
Called from research/R with the original astra interpreter (-B).
Only the source functions are imported. All recorded outputs are new.
"""
from pathlib import Path
import hashlib,os,sys
import numpy as np
import pandas as pd
root=Path("..").resolve()
os.environ.update(RESEARCH=str(root),WORK=os.getenv("BAP1_WORK","/data2/codex/work"),
                  REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"))
code=root/'investigations/tet_reference/code'
sys.path[:0]=[str(code),str(root/'code/core')]
dest=Path("verification/external/iterations/72")
dest.mkdir(parents=True,exist_ok=True)
import genes, crossed
from sklearn.model_selection import LeaveOneGroupOut
for src in ['genes.py','crossed.py','spatial.py']:
    print(src,hashlib.sha256((code/src).read_bytes()).hexdigest(),flush=True)

# Full membership of each factorial comparison, including excluded rows.
e,c,f=crossed.paired('common')
wide={}
for label in ['gc','frank']:
    for previous in ['early','both','neither']:
        ok=(c.n>0)&(f.n>0)&(e.source==label)&e.pc_hist.isin(['late',previous])
        masks,weights=crossed.contrast(ok,e.category,e.pc_hist,previous)
        wide[label+'_'+previous]=np.select(masks,[1,2,3,4],default=0).astype('i1')
pd.DataFrame(wide).to_parquet(dest/'cells.parquet',index=False)

# Source observations in current gene-table order. Save the row
# positions because gene bodies and valleys can have the same name.
g,d=genes.primary()
s=genes.assess(d)
s.to_parquet(dest/'states.parquet',index=False)
pd.DataFrame(dict(genes.gene_groups(g))).to_parquet(dest/'primary.parquet',index=False)
halves=genes.split_values(g)
original=genes.cross_val_predict
calls=[]
def capture(model,features,y,groups,cv):
    stop=original(model,features,y,groups=groups,cv=cv)
    assert isinstance(cv,LeaveOneGroupOut)
    calls.append((features,y,groups,stop))
    return stop
genes.cross_val_predict=capture
comparisons=[]
for fold in [0,1]:
    calls.clear()
    t,v=halves[1-fold],halves[fold]
    v.to_parquet(dest/f'states{fold}.parquet',index=False)
    panel=pd.DataFrame(dict(genes.trajectories(g,t,v)))
    panel.to_parquet(dest/f'test{fold}.parquet',index=False)
    summary=genes.predict(g,t,v,fold)
    assert len(calls)==3*len(summary)
    for j,row in enumerate(summary.itertuples()):
        a,b,z=calls[3*j:3*j+3]
        assert a[0].equals(b[0]) and a[1].equals(z[1]) and b[1].equals(z[0].pcKO)
        frame=pd.DataFrame(dict(id=a[0].index,chrom=a[2],pcKO=b[1],baKO=a[1],
                               pc_pred=b[3],ba_pred=a[3],ba_extended=z[3]))
        frame['fit']=j+len(summary)*fold
        frame.reset_index(drop=True).to_parquet(dest/f"estimates{frame.fit.iloc[0]}.parquet",index=False)
        if row.degree==1 and row.mark=='m':
            a[0].rename_axis('id').reset_index().to_parquet(
             dest/f"features_{row.group}_{fold}_{row.recipe}.parquet",index=False)
        comparisons.append(dict(fit=j+len(summary)*fold,group=row.group,n=row.n,test_fold=fold,
                               recipe=row.recipe,degree=row.degree,mark=row.mark,chromosomes=a[2].nunique()))
    print("Held out fold",fold,len(summary),"models",flush=True)
pd.DataFrame(comparisons).to_csv(dest/'fits.tsv',sep='\t',index=False)
