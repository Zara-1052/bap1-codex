"""Original restriction tests and estimates before 10-digit export.
Run in the existing astra interpreter. All reference outputs are read only.
"""
from pathlib import Path
import sys,os,hashlib
import numpy as np
import pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
       MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
study=root/"investigations/masking"
sys.path[:0]=[str(study),str(root/'code/core')]

import compare
dest=Path("verification/external/iterations/59")
dest.mkdir(exist_ok=True,parents=True)
def write(frame,path,**kwargs):
    out=dest/(path.name.split('.')[0]+'.parquet')
    print('Unrounded',out,len(frame),flush=True)
    frame.to_parquet(out,index=False)
compare.write=write
for source in ['panels','compare']:
    print(source,hashlib.sha256((study/f"{source}.py").read_bytes()).hexdigest())
masks=[]
def signature(x):
    return hashlib.sha256(np.ascontiguousarray(x,dtype='<i4')).hexdigest()
for chrom in compare.AUTO:
    mask=compare.mask(chrom)
    pos,_,_=compare.load_grid(chrom)
    cs=np.empty(len(mask)+1,dtype='i4')
    cs[0]=0
    np.cumsum(mask,dtype='i4',out=cs[1:])
    visible=(mask[pos]&mask[pos+1])>0
    wide=(cs[pos+77]-cs[pos-75])==152
    masks.append(dict(chrom=chrom,all=signature(pos),unmasked=signature(pos[visible]),
                      masked=signature(pos[~visible]),flanks75=signature(pos[wide])))
    del mask,cs
pd.DataFrame(masks).to_csv(dest/'dyads.tsv',sep='\t',index=False)
x=pd.read_parquet(study/'results/locus_mask.parquet')
pd.DataFrame(dict(compare.sets(x))).to_parquet(dest/'panels.parquet',index=False)
compare.summary()
