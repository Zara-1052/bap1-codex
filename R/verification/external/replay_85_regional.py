"""Collect complete held chromosome predictions for disjoint donors and two independent regressions."""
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

study_review=root/'reviews/synthesis_region_check'
scripts=study_review/'code'
sys.path.insert(0,str(scripts))
pointer=tab/'regional.parquet'
key=pointer.read_text().splitlines()[1].split(':')[-1]
archive=root/'.git/lfs/objects'/key[:2]/key[2:4]/key
assert archive.stat().st_size==184678272
with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==key
original_read=pd.read_parquet
def read(file,*args,**opts):
    return original_read(archive if Path(file)==pointer else file,*args,**opts)
pd.read_parquet=read
proof=Path("verification/external/iterations/85/regional")
proof.mkdir(parents=True,exist_ok=True)
sys.argv=[sys.argv[0],str(proof)]
import shared as src
def save(t,n):
    p=proof/Path(n).with_suffix('.parquet')
    print(n,t.shape)
    assert not p.exists(),p
    t.to_parquet(p,index=False,compression='zstd')
src.emit=save
def file_sha(f):
    with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def module_text(name):
    f=scripts/(name+'.py')
    assert file_sha(f)+'  code/'+f.name in (study_review/'logs'/('sources_first.log' if name=='sources' else name+'_checked.log')).read_text()
    return f.read_text()

import types
early=study/'logs/before_denominators/composition.py.txt'
assert file_sha(early)+'  code/composition.py' in (study/'logs/disjoint.log').read_text()
module=types.ModuleType('composition')
module.__file__=str(early)
exec(compile(early.read_text(),str(early),'exec'),vars(module))
sys.modules['composition']=module
import disjoint
def write(t,path,**opts):save(t,path.name)
disjoint.write=write
for name in ['regional_model','disjoint']:
    f=code/(name+'.py')
    assert file_sha(f)+'  code/'+f.name in (study/'logs/disjoint.log').read_text()
# Preserve every bin for each reference fit. Keep its true chromosome
# and start in the same order as the source estimator's prediction loop.
def record(df,target,columns,est):
    d=df[['chrom','start']+columns].reset_index(drop=True)
    fields={f'{k}_{c}':v[:,j] for k,v in est.items() for j,c in enumerate(columns)}
    save(pd.concat([d,pd.DataFrame(fields)],axis=1),target)
original=disjoint.standardized_predict
def inspect_fit(d,models,y):
    fit=original(d,models,y)
    record(d,'disjoint_'+str(len(y))+'_'+str(len(d)),y,fit)
    return fit
disjoint.standardized_predict=inspect_fit
disjoint.pilot()
# Check the numerical review against its old software settings and
# retain individual forecasts, which were only summarized in the archive.
def capture_ridge(z,pop,targets,configs,fit):
    cols={f'{i}_{s}':v[:,j] for i,v in enumerate(fit) for j,s in enumerate(targets)}
    d=pd.concat([z[['chrom','start']].reset_index(drop=True),pd.DataFrame(cols)],axis=1)
    save(d,'ridge_'+pop+'_'+targets[0])
    with (proof/f"ridge_{pop}_{targets[0]}.txt").open('w') as f:
        for v in configs:f.write(','.join(v)+'\n')
text=module_text('models')
assert text.count('    def train(indices):')==1 and text.count('            crit[cfg]=')==1
text=text.replace('    def train(indices):','    preds=[np.zeros_like(y) for cfg in configs]\n    def train(indices):')
text=text.replace('            crit[cfg]=','            preds[configs.index(cfg)][test_idx]=pred\n            crit[cfg]=')
text=text.replace('    denom=np.vstack','    record_ridge(z,pop,targets,configs,preds)\n    denom=np.vstack')
exec(compile(text,'models.py','exec'),dict(__name__='__main__',record_ridge=capture_ridge))
def capture_shape(x,y,o,tag,indices,p):
    shape_values[(o,tag)][indices]=p
shape_values={(o,j):np.zeros((85645,4)) for o in ['alone','chromatin_RNA_PC'] for j in range(3)}
def dump_shape(x,exposure):
    fields={f'{k}_{j}_{n}':v[:,n] for (k,j),v in shape_values.items() for n in range(4)}
    save(pd.concat([x[['chrom','start']].reset_index(drop=True),pd.DataFrame(fields)],axis=1),'shape_'+exposure)
text=module_text('shape')
assert text.count('                    sse[j,tag]=')==1 and text.count('    idx=[')==1
text=text.replace('                    sse[j,tag]=','                    capture_shape(x,y,model,tag,te,p)\n                    sse[j,tag]=')
text=text.replace('    idx=[','        dump_shape(x,exposure)\n    idx=[')
exec(compile(text,'shape.py','exec'),dict(__name__='__main__',capture_shape=capture_shape,dump_shape=dump_shape))
print('complete')
