"""Replay the exact unguarded expression documented in the first log.
The complete earlier program is not retained. Test all seven output hashes.
"""
from pathlib import Path
import sys,os,gzip,hashlib,warnings
import numpy as np
import pandas as pd

base=Path.cwd().parent
src=base/"investigations/progression"
out=Path("verification/external/iterations/47_ratio").absolute()
out.mkdir(exist_ok=True,parents=True)
os.environ.update(RESEARCH=str(base),WORK="/data2/codex/work",REPOS="/data2/codex/repos")
sys.path[:0]=[str(src),str(base/"code/core")]
import check_switch as s
import data
source=(src/"check_switch.py").read_text()
assert hashlib.sha256(source.encode()).hexdigest() in (base/"logs/progression_check_switch_mask.log").read_text()
original=(base/"logs/progression_check_switch.log").read_text()
assert "rate=np.stack([m[:,:,0],m[:,:,1],s,100*m[:,:,1]/s],axis=-1)" in original
def redirect(df,path,**opt):
    assert path.parent==data.TAB
    return data.write(df,out/path.name,**opt)
s.write=redirect
g,guarded=s.collection()
m,h,total=guarded[:,:,0],guarded[:,:,1],guarded[:,:,2]
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    unguarded=np.stack([m,h,total,100*h/total],axis=-1)
print(len(caught),str(caught[0].message),np.sum(total==0),"zero denominators",flush=True)
np.testing.assert_array_equal(guarded,unguarded)
redirect(g[["id",*s.REFS,"early_class","secondary_class","adult_pool_both"]],s.TAB/"signal_validation.tsv.gz")
s.nonoverlapping(g,unguarded)
s.halves(g,unguarded)
def digest(path):
    contents=gzip.open(path,"rb").read() if path.suffix==".gz" else path.read_bytes()
    return hashlib.sha256(contents).hexdigest()
audit=[]
for line in (base/"logs/switch_outputs_before.tsv").read_text().splitlines():
    file,before=line.split()
    after=digest(data.TAB/file)
    replay=digest(out/file)
    audit.append(dict(file=file,before=before,after=after,replay=replay))
    print(file,before==after==replay)
pd.DataFrame(audit).to_csv(out.parent.parent/"47_ratio.tsv",sep="\t",index=False)
assert all(d["before"]==d["after"]==d["replay"] for d in audit)
