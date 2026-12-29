"""Read the original spatial weights and retain the assigned and final unrounded measurements."""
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

import estimate as e
dest=Path("verification/external/iterations/82/outcomes")
dest.mkdir(parents=True,exist_ok=True)
def save(x,label):
    x.to_parquet(dest/(label+'.parquet'),index=False,compression='zstd')
    print(label,x.shape)
r,d,w=e.read_designs()
save(w[e.LABELS+['row','w']],'matched')
fits=e.panel(r,d.loc[d['mask'].eq('full')],False,['full'])
fits+=e.panel(r,d.loc[~d['mask'].eq('full')],False,e.MAIN)
fits+=e.panel(r,w,True,e.MAIN)
table=[]
for mask,spec,model,group,zone,metric,y in fits:
    z=pd.DataFrame(y,columns=e.FEMALE)
    table.append(z.assign(mask=mask,spec=spec,model=model,group=group,zone=zone,metric=metric,omit=np.arange(len(y))))
save(pd.concat(table,ignore_index=True),'assigned_profiles')
save(e.finish(fits),'effects')
