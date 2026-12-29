"""Compare original memberships, orientation and omitted differences before printing."""
from pathlib import Path
import sys,os,hashlib
import numpy as np
import pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
       MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
study=root/"investigations/evoc_strands"
sys.path[:0]=[str(study),str(root/'code/core')]

import inspect
import verify
import observed as original
dest=Path("verification/external/iterations/58/rates")
dest.mkdir(parents=True,exist_ok=True)
def write(frame,file,**kwargs):
    assert file.parent==dest
    frame.to_parquet(dest/(file.name.split('.')[0]+'.parquet'),index=False)
def signature(ids,reverse):
    return hashlib.sha256(np.column_stack([ids,reverse]).astype('<i4').tobytes()).hexdigest()
subsets=inspect.getsource(original.subsets)
assert subsets.count('yield info,')==1
subsets=subsets.replace('yield info,','info["membership"]=signature(i,target)\n                    yield info,')
runs=inspect.getsource(original.run)
assert runs.count('rule=row')==1
runs=runs.replace("rule=row","save_omitted(row,v,tags)\n        rule=row")
parts=[]
def save_omitted(row,v,tags):
    data=pd.DataFrame(v.reshape(-1,4),columns=original.SIDES)
    data['omit']=np.repeat(np.arange(20),len(tags))
    for k in ('group','rule','method','screen','sex'):data[k]=row[k]
    data['effect'],data['chemical']=zip(*(tags*20))
    parts.append(data)
namespace=dict(vars(original),OUTPUT=dest,write=write,signature=signature,save_omitted=save_omitted)
exec(compile(subsets+'\n'+runs,'replay_rates.py','exec'),namespace)
namespace['run']()
data=pd.concat(parts,ignore_index=True)
data.to_parquet(dest/'omitted.parquet',compression='zstd',index=False)
print(len(data),'full and omission rows')
