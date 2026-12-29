"""Retain the individual bin weights and leave-one-chromosome arrays from raw_check.py."""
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

import inspect
import raw_check as audit
dest=Path('verification/external/iterations/59/rematch')
bins=[]; omitted=[]
def capture_bins(rows,weights,meta):
    group=rows.assign(**meta)
    group['bin_weight']=weights
    cols=[*meta,'site','arm','bin_weight']
    bins.append(group[cols])
def capture_omit(meta,arm,y,cols):
    omitted.append(pd.DataFrame(y,columns=cols).assign(**meta,arm=arm,omit=['full']+audit.AUTO))
code=inspect.getsource(audit.score)
assert code.count("arms=[]")==1 and code.count("arms.append(y)")==1 and 'write(' not in code
code=code.replace('arms=[]','capture_bins(sub,weights,meta)\n                arms=[]')
code=code.replace('arms.append(y)','arms.append(y)\n                    capture_omit(meta,arm,y,cols)')
ns=dict(vars(audit),capture_bins=capture_bins,capture_omit=capture_omit)
exec(compile(code,'raw_check_bins.py','exec'),ns)
for tag in ['ub_6','ub_3']:
    z=audit.get_table(tag)
    ns['score'](tag,z)
for key,frames in [('bins',bins),('omissions',omitted)]:
    x=pd.concat(frames,ignore_index=True)
    print(key,len(x))
    x.to_parquet(dest/f'checked_{key}.parquet',compression='zstd',index=False)
