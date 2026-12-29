"""Capture original screen weights and all omitted-chromosome trajectories."""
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

import comparison as original
import inspect
dest=Path("verification/external/iterations/59/windows")
dest.mkdir(parents=True,exist_ok=True)
source=inspect.getsource(original.run)
# The original run() is called once per comparison. Redirect every
# output including the final genome-wide Parquet before executing it.
assert source.count("outpath=RESULT/")==1 and source.count("to_parquet")==1
source=source.replace("outpath=RESULT/","outpath=dest/")
source=source.replace("    design=list(masks(x))","    design=list(masks(x))\n    capture_masks(tag,design)")
source=source.replace("    table=[]","    capture_omissions(tag,summary)\n    table=[]")
def capture_masks(tag,design):
    if tag=='ac_2':
        pd.DataFrame({str(split)+'_'+name:w for split,name,w in design}).to_parquet(dest/'weights.parquet',index=False)
def capture_omissions(tag,summary):
    data=[]
    for (index,rule,band,group),v in summary.items():
        data.append(pd.DataFrame(v,columns=original.FIELDS).assign(index=index,rule=rule,band=band,group=group,
                    omit=['full']+original.AUTO))
    pd.concat(data,ignore_index=True).to_parquet(dest/f'{tag}_omissions.parquet',index=False)
ns=dict(vars(original),dest=dest,capture_masks=capture_masks,capture_omissions=capture_omissions)
exec(compile(source,'comparison_replay.py','exec'),ns)
for study_name in original.GROUPS:
    ns['run'](study_name)
