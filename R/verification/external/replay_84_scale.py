"""Record the pre-exclusion nomination scores for every unique date split."""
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

review=root/'reviews/synthesis_recount'
sys.path.insert(0,str(review/'code'))
import paths as review_paths

dest=Path("verification/external/iterations/84/scale")
dest.mkdir(exist_ok=True)
def capture(d,key):
    print(key,d.shape)
    d.to_parquet(dest/(key.split('.')[0]+'.parquet'),index=False,compression='zstd')
review_paths.write=lambda d,k: None
import screen,refit
review_paths.versions()
peaks,d=screen.centers()
y,gen,eligible,samples=screen.signal(peaks)
scores=[]
def keep(m,method,rule,selection):
    if rule!='group':return
    scores.append(pd.DataFrame(dict(method=method,dates='|'.join(selection['ub']+selection['ac']),row=m['ub'].index,
                                     u=m['ub'].to_numpy(),a=m['ac'].to_numpy())))
sc=inspect.getsource(screen.build_groups)
assert sc.count("    u=m['ub']")==1
sc=sc.replace("    u=m['ub']","    keep(m,method,rule,selection)\n    u=m['ub']")
scope=dict(vars(screen),keep=keep)
exec(compile(sc,'scale.py','exec'),scope)
screen.build_groups=scope['build_groups']
groups,rot=screen.reconstruct(peaks,gen,eligible,samples)
capture(pd.concat(scores,ignore_index=True),'scores')
r=next(rot.itertuples())
rows=groups[r.split,'depth','group']
rows=rows[rows!='other']
x=refit.covariates(peaks,d,y,r,0).loc[rows.index]
capture(x.assign(row=x.index),'first_design')
