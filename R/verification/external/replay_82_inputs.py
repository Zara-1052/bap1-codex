"""Capture the historical inputs to the entropy fit, before optimization."""
from pathlib import Path
import sys,os,hashlib,inspect
import numpy as np
import pandas as pd
root=Path('..').resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                   JOBLIB_MULTIPROCESSING="0")
study=root/'investigations/discordance'
code=study/'code'
tab=study/'results'
sys.path[:0]=[str(code),str(root/'code/core')]

import balance as b
dest=Path("verification/external/iterations/82/inputs")
dest.mkdir(parents=True,exist_ok=True)
reg,support,selection,_=b.load()
meta=b.assay_meta()
rotations=b.rotations(meta)
def save(x,key):
    x.to_parquet(dest/(key+'.parquet'),index=False,compression="zstd")
    print(key,x.shape)
def hash_array(a,kind):
    return hashlib.sha256(np.ascontiguousarray(a,dtype=kind).tobytes()).hexdigest()
def digest_columns(c):
    return {k:hash_array(c[k],'<f8') for k in c}
records=[];diagnostics=[];members=[]
for mask in b.PRIMARY:
    r=reg.loc[support[mask]]
    mark={z:b.input_marks(z,r.index,meta) for z in b.MAIN}
    dna={z:b.dna_table(z).loc[r.index] for z in b.MAIN}
    if mask in ['main','full']:
        for z,y in mark.items():save(y.assign(row=r.row),mask+'_'+z)
    for z,y in mark.items():
        diagnostics.append(dict(mask=mask,zone=z,rows=len(r),**digest_columns(y)))
    for fold in [0,1]:
        fixed=b.static(r,mark,dna,fold,mask=='full')
        if mask in ['main','full']:save(fixed.assign(row=r.row),mask+'_fold'+str(fold))
        ext=['core','mid','outer'] if mask!='full' else ['full']
        changes=pd.concat([mark[z][['adult_atac_D','adult_k27_D','adult_k4_D','adult_k36me2_D']].add_prefix(z+'_') for z in ext],axis=1)
        for rot,q in enumerate(rotations.itertuples()):
            start,probe=b.data_design(q,mark,dna,r)
            if mask=='full':start=start[['full_ac','full_ub']]
            terms=pd.concat([fixed,start],axis=1)
            for spec in ['group','rank']:
                d=selection.loc[selection.ref.isin(r.index)&selection[spec].isin(b.GROUPS)&selection.split.eq(q.split),['ref',spec]].set_index("ref")
                if fold==0:
                    members.append(dict(mask=mask,spec=spec,rot=rot,rows=len(d),
                       row_hash=hash_array(d.index,'<i4'),
                       group_hash=hash_array([b.GROUPS.index(t) for t in d[spec]],'<i4')))
                for model in (['control','other_response'] if mask in ('main','distal') else ['control']):
                    values=terms if model=='control' else pd.concat([terms,changes],axis=1)
                    x=values.loc[d.index].to_numpy('f8')
                    p=probe.loc[d.index].to_numpy('f8')
                    records.append(dict(mask=mask,spec=spec,rot=rot,fold=fold,model=model,
                           n=len(x),columns=x.shape[1],fortran=x.flags.f_contiguous,
                           terms=' '.join(values),names=' '.join(probe),
                           design=hash_array(x,'<f8'),probe=hash_array(p,'<f8')))
for name,rows in [('design',records),('membership',members),('libraries',diagnostics)]:
    pd.DataFrame(rows).to_csv(dest/(name+'.tsv'),sep='\t',index=False)
    print(name,len(rows))
