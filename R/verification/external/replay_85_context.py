"""Read-only recovery of the pre-model panel, all masks and the chromosome holdout inputs."""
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

import io
dest=Path('verification/external/iterations/85/review')
dest.mkdir(exist_ok=True,parents=True)
import context_data as build,regions
def identify(f,key,script):
    sha=hashlib.sha256(f.read_bytes()).hexdigest()
    assert sha+'  code/'+script in (study/'logs'/(key+'.log')).read_text()
    print(f,sha,key)
def signature(x,kind):
    return hashlib.sha256(np.ascontiguousarray(x,dtype=kind).tobytes()).hexdigest()
def full_hash(x):
    a=np.asarray(x,dtype='<f8')
    mask=np.isnan(a)
    return signature(np.where(mask,0.,a),'<f8')+' '+signature(mask,'u1')
pointer=(tab/'context_input.parquet').read_text().splitlines()
digest=pointer[1].split(':')[1]
archive=root/'.git/lfs/objects'/digest[:2]/digest[2:4]/digest
assert archive.stat().st_size==int(pointer[2].split()[1])
with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
print('verified',digest)
old_read=pd.read_parquet
old_write=pd.DataFrame.to_parquet
def read(path,*args,**kwargs):
    return old_read(archive if Path(path)==tab/'context_input.parquet' else path,*args,**kwargs)
def guard(df,path,**kwargs):
    p=Path(path)
    assert p.parent==tab
    if p.name=='context_input.parquet':
        original=read(p)
        pd.testing.assert_frame_equal(df.reset_index(drop=True),original,check_exact=True)
        print('Reconstructed table',df.shape)
    elif p.name.startswith('pred_'):
        original=read(p)
        pd.testing.assert_frame_equal(df.reset_index(drop=True),original,check_exact=True)
        print('Original held cohort',p.stem,df.shape)
    else:raise ValueError(p)
pd.read_parquet=read
pd.DataFrame.to_parquet=guard
def write(df,path):
    print(prefix,Path(path).name,df.shape)
    if 'path' in df:df=df.assign(path=df.path.astype(str))
    old_write(df,dest/(prefix+Path(path).stem+'.parquet'),index=False,compression='zstd')
build.write=regions.write=write
prefix=''
identify(code/'context_data.py','context_data','context_data.py')
build.panel()
hits=[]
def capture(x,y):
    result=original_overlap(x,y)
    def keys(frame):
        return hashlib.sha256(('\n'.join(frame.chrom.astype(str)+':'+frame.start.astype(str)+'-'+frame.end.astype(str))+'\n').encode()).hexdigest()
    hits.append(dict(query=keys(x),reference=keys(y),n=len(x),positive=result.sum(),flags=signature(result,'u1')))
    return result
original_overlap=regions.overlap_mask
regions.overlap_mask=capture
for f,key,prefix in [(study/'logs/initial_overlap.py.source','eligibility','first_'),(code/'overlap.py','eligible_counts','final_')]:
    identify(f,key,'overlap.py')
    hits=[]
    exec(compile(f.read_text(),str(f),'exec'),dict(__file__=str(f),__name__='review'))
    pd.DataFrame(hits).to_csv(dest/(prefix+'overlap.tsv'),sep='\t',index=False)
prefix=''
import context_model as model,context_readout as report
identify(code/'context_model.py','context_0_F_core_0','context_model.py')
identify(code/'context_readout.py','ctx_readout','context_readout.py')
matrices=[]
for fold in (0,1):
    u,terms=model.inputs(fold)
    new=[k for k in u.columns if k.startswith('normal_') or k.endswith(('_F','_M'))]
    write(u[['site','x_fold','arm']+new],str(fold)+'_outcomes')
    for nm,col in terms.items():
        a=u[col].to_numpy('f8')
        matrices.append(dict(fold=fold,model=nm,n=len(u),p=len(col),sha=full_hash(a)))
    for block in range(5):
        for sex in ('F','M'):
            for term in ('shape','core'):
                identify(code/'context_model.py',f'context_{fold}_{sex}_{term}_{block}','context_model.py')
pd.DataFrame(matrices).to_csv(dest/'models.tsv',sep='\t',index=False)
tails=[]
def keep(t,name,subset,top,bottom):
    r=t.iloc[0]
    tails.append(dict(screen=r.screen,test_sex=r.test_sex,outcome=r.outcome,population=subset,model=name,
        low=signature(t.site.to_numpy()[bottom],'<i4'),high=signature(t.site.to_numpy()[top],'<i4')))
src=inspect.getsource(report.summarize_one)
assert src.count('        out.append(')==1
src=src.replace('        out.append(','        capture_tail(t,name,subset,top,bottom)\n        out.append(')
scope=dict(vars(report),capture_tail=keep)
exec(compile(src,'tails.py','exec'),scope)
report.summarize_one=scope['summarize_one']
report.write=write
report.main()
pd.DataFrame(tails).to_csv(dest/'tails.tsv',sep='\t',index=False)
print(len(hits),len(tails),'checks')
