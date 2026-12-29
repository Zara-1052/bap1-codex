"""Capture every landmark count on the retained alignments for exact testing.
No historical script is entered through its driver or given an output path.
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

import landmarks as lm
from concurrent.futures import ThreadPoolExecutor
dest=Path("verification/external/iterations/59")
dest.mkdir(parents=True,exist_ok=True)
def signature(x):return hashlib.sha256(np.ascontiguousarray(x,dtype='<i4')).hexdigest()
x,sets=lm.loci()
pd.concat([pd.DataFrame(dict(screen=key,group=label,position=i))
           for key,panel in sets.items() for label,i in panel.items()],ignore_index=True).to_parquet(dest/'landmarks.parquet',index=False)
metadata=pd.concat([lm.read(lm.RESULT/f'paired_counts_{key}.tsv')
                       for key in ['ac_2','ub_3','ub_6','normal']],ignore_index=True)
libraries=metadata.drop_duplicates(['run','index'])
def record(index):
    r=next(libraries.iloc[[index]].itertuples())
    observed,total=lm.counts(r,x)
    print(r.run,r.index,total,flush=True)
    return dict(run=r.run,index=r.index,n=observed.size,digest=signature(observed.T))
with ThreadPoolExecutor(max_workers=2) as workers:
    rows=list(workers.map(record,range(len(libraries))))
pd.DataFrame(rows).to_csv(dest/'summit_counts.tsv',sep='\t',index=False)
