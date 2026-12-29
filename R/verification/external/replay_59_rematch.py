"""Isolated capture of original rematch and independent check, before text rounding."""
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
import rematch as original
import raw_check as audit
dest=Path("verification/external/iterations/59/rematch")
dest.mkdir(parents=True,exist_ok=True)
def save(x,file,*args,**kwargs):
    assert file.parent == original.RESULT
    x.to_parquet(dest/(file.name.split('.')[0]+".parquet"),index=False,compression="zstd")
def capture(meta,scenario,z,features,group,weight,result,fields):
    # Include zero weights and the model matrix even for the two screens
    # for which the archive only saved summary estimates.
    rows=pd.DataFrame(dict(**meta,scenario=scenario,site=z.index,case=z.case.values,
                           cell=group,weight=weight.sum(0)))
    fits.append(rows)
    design=pd.DataFrame(z[features].to_numpy(float))
    features_by_fit.append(" ".join(features))
    predictors.append(design)
    for arm,arr in zip(["Ac","KR","difference"],result):
        code=dict(**meta,scenario=scenario,arm=arm)
        omissions.append(pd.DataFrame(arr,columns=fields).assign(**code,omit=['full']+audit.AUTO))
source=inspect.getsource(original.run)
assert source.count("wfile=RESULT/")==1 and source.count("to_parquet")==1
source=source.replace("wfile=RESULT/","wfile=dest/")
assert source.count("            for j,(arm,v)")==1
source=source.replace("            for j,(arm,v)",
         "            capture(meta,scenario,z,features,group,weight,result,fields)\n            for j,(arm,v)")
ns=dict(vars(original),dest=dest,capture=capture,write=save)
exec(compile(source,"rematch_replay.py","exec"),ns)
libraries=[];support=[];estimates=[];curves=[]
for tag in ['ub_6','ub_3']:
    fits=[];predictors=[];features_by_fit=[];omissions=[]
    ns["run"](tag)
    for key,frames in [('omissions',omissions),('all',fits),('design',predictors)]:
        df=pd.concat(frames,ignore_index=True)
        df.columns=df.columns.map(str)
        df.to_parquet(dest/f'{tag}_{key}.parquet',compression='zstd',index=False)
    (dest/f'{tag}_terms.txt').write_text('\n'.join(features_by_fit)+'\n')
    z=audit.get_table(tag)
    libraries.extend(audit.recount(tag,z))
    checks,summary,cdf=audit.score(tag,z)
    support.extend(checks);estimates.extend(summary);curves.extend(cdf)
for label,v in [('libraries',libraries),('support',support),('estimates',estimates),('curves',curves)]:
    pd.DataFrame(v).to_parquet(dest/f'checked_{label}.parquet',compression='zstd',index=False)
    print(label,len(v))
