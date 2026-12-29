"""Point queries and independent portable replay in an isolated result location."""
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

import traceback
dest=Path('verification/external/iterations/84/reads')
dest.mkdir(exist_ok=True,parents=True)
def save(frame,name):
    x=frame.copy()
    if 'rot' in x:x['rot']=x.rot.astype(str)
    if 'mtime' in x:x['mtime']=x.mtime.astype(str)
    x.to_parquet(dest/(name.split('.')[0]+'.parquet'),index=False,compression='zstd')
    print(name,x.shape)
review_paths.write=save
import source,recount
old=review/'logs/recount_initial.py.source'
assert hashlib.sha256(old.read_bytes()).hexdigest()+'  code/recount.py' in (review/'logs/verify.log').read_text()
scope=dict(__name__='earlier',__file__=str(old))
exec(compile(old.read_text(),str(old),'exec'),scope)
try:scope['main']()
except AssertionError as err:
    trace=traceback.extract_tb(err.__traceback__)
    assert trace[-1].name=='summarize' and trace[-1].lineno==108
    local=err.__traceback__.tb_next.tb_next.tb_frame.f_locals
    print('Rejected false equality',local['panel'],local['name'],local['zone'],local['m'],local['z'])
    (dest/'failure.log').write_text(traceback.format_exc())
else:raise AssertionError('expected failure did not occur')
raw=recount.raw_values
def capture():
    d=raw();save(d,'individual.tsv')
    return d
recount.raw_values=capture
recount.main()
members=[]
def keep(row,z,ref,cg,keep,new_support,motif,a):
    def digest(i):return hashlib.sha256(np.asarray(i+a,dtype='<i4').tobytes()).hexdigest()
    row=dict(row=row,zone=z,ref=digest(ref[keep[ref]]),CG=digest(cg[keep[cg]]),
             coverage=digest(new_support[keep[new_support]]))
    for k in ['CAC','CC','other_CA','CTC']:row[k]=digest(np.flatnonzero(keep&(motif==k)))
    members.append(row)
code=inspect.getsource(source.compute)
assert code.count('        output.append(out)')==1
code=code.replace('        output.append(out)','        capture_members(reg.row,z,ref,cg,keep,new_support,motif,a)\n        output.append(out)')
namespace=dict(vars(source),capture_members=keep)
exec(compile(code,'direct_replay.py','exec'),namespace)
source.compute=namespace['compute']
source.main()
pd.DataFrame(members).to_csv(dest/'members.tsv',sep='\t',index=False)
