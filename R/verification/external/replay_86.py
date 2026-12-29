"""Check both original composition scripts and holdout IDs without touching the historical paths."""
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

import types
from scipy.stats import rankdata
dest=Path('verification/external/iterations/86')
dest.mkdir(exist_ok=True,parents=True)
old_write=pd.DataFrame.to_parquet
def save(d,p,**kwargs):
    name=Path(p).name.split('.')[0]
    print(prefix,name,d.shape)
    old_write(d,dest/(prefix+name+'.parquet'),index=False,compression='zstd')
def check(d,p,**kw):
    prior=pd.read_parquet(p)
    pd.testing.assert_frame_equal(d.reset_index(drop=True),prior,check_exact=True)
    print('All source rows exact',Path(p).name,d.shape)
pd.DataFrame.to_parquet=check
ids=[]
def sha(a,typ):
    return hashlib.sha256(np.asarray(a,dtype=typ).tobytes()).hexdigest()
def record(unit,label,task,d,details):
    key='\n'.join(d.row_id.astype(str))+'\n'
    ids.append(dict(unit=unit,group=label,task=task,details=details,n=len(d),
       sha=hashlib.sha256(key.encode()).hexdigest()))
def record_split(unit,k,split,train,limit,e):
    record(unit,k,split,e,','.join(map(str,train))+' '+str(int(limit)))
early=study/'logs/before_denominators/composition.py.txt'
for f,log,prefix in [(early,'decompose','initial_'),(code/'composition.py','denominator_check','')]:
    ids=[]
    assert hashlib.sha256(f.read_bytes()).hexdigest()+'  code/composition.py' in (study/'logs'/(log+'.log')).read_text()
    text=f.read_text()
    assert text.count('        assert len(d)>100')==1 and text.count('                    obs=values(e,test)')==1
    text=text.replace('        assert len(d)>100','        record(unit,label,"eligible",d,"all")\n        assert len(d)>100')
    text=text.replace('                    obs=values(e,test)','                    record_split(unit,k,split,train,limit,e)\n                    obs=values(e,test)')
    namespace=types.ModuleType('composition')
    sys.modules['composition']=namespace
    namespace.__file__=str(f)
    namespace.record=record
    namespace.record_split=record_split
    exec(compile(text,str(f),'exec'),vars(namespace))
    namespace.write=save
    namespace.main()
    pd.DataFrame(ids).to_csv(dest/(prefix+'ids.tsv'),sep='\t',index=False)
    if prefix:historical=namespace
sys.modules['composition']=historical
import disjoint
f=code/'disjoint.py'
assert hashlib.sha256(f.read_bytes()).hexdigest()+'  code/disjoint.py' in (study/'logs/disjoint.log').read_text()
disjoint.write=save
rank_checks=[]
def order(group,source,readout,k,a,b,ok,d,omit):
    rank_checks.append(dict(genes=group,predictor=source,CG_evaluation=readout,metric=k,n=ok.sum(),
       genes_sha=hashlib.sha256(('\n'.join(d.gene_id[ok])+'\n').encode()).hexdigest(),
       x_sha=sha(rankdata(a[ok]),'<f8'),y_sha=sha(rankdata(b[ok]),'<f8'),
       **dict(zip(disjoint.AUTO,omit))))
text=inspect.getsource(disjoint.gene_correlations)
assert text.count('                else:half=np.nan')==1
text=text.replace('                else:half=np.nan','                else:half=np.nan;omit=[]\n                rank_check(group,source,readout,k,a,b,ok,d,omit)')
scope=dict(vars(disjoint),rank_check=order)
exec(compile(text,'associations.py','exec'),scope)
scope['gene_correlations']()
save(pd.DataFrame(rank_checks),'ranks')
