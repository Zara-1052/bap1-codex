"""Capture each historical projection, input design, failed variant and unrounded result with writes redirected."""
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

import traceback
dest=Path('verification/external/iterations/87/precision')
dest.mkdir(exist_ok=True,parents=True)
pointer=tab/'regional.parquet'
key=pointer.read_text().splitlines()[1].split(':')[-1]
archive=root/'.git/lfs/objects'/key[:2]/key[2:4]/key
with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==key
reader=pd.read_parquet
def read(p,*a,**kw):return reader(archive if Path(p)==pointer else p,*a,**kw)
pd.read_parquet=read
def sha(x):
    return hashlib.sha256(np.ascontiguousarray(x,dtype='<f8').tobytes()).hexdigest()
def hash_code(script,key,name):
    f=hashlib.sha256(script.read_bytes()).hexdigest()
    assert f+'  code/'+name in (study/'logs'/(key+'.log')).read_text(),name
    print(key,script,f)
def record(df,prefix,**kw):
    name=Path(prefix).name.split('.')[0]
    print(name,df.shape)
    p=dest/(name+'.parquet')
    d=df.copy()
    if 'file' in d:d['file']=d.file.astype(str)
    if 'valid' in d: d['valid']=d.valid.astype(bool)
    if 'omit' in d:d['omit']=d.omit.astype(str)
    d.to_parquet(p,index=False,compression='zstd')
def guard(self,p=None,*a,**kw):
    assert p is not None and Path(p).parent==tab
    record(self,p)
pd.DataFrame.to_csv=guard
import activity_inputs as inputs,activity_error as err
hash_code(code/'activity_inputs.py','repeat_input','activity_inputs.py')
hash_code(code/'activity_error.py','joint_error','activity_error.py')
ids=[]
def design_capture(label,d,records,y,z,terms,**kw):
    coords=d[['chrom','start']].reset_index(drop=True)
    if 'ref' in d:coords['ref']=d.ref
    record(coords,'members_'+label)
losses=[]
grams={}
def original_grams(other,marks,y,chrom):
    stage=tag+'_'+model
    print(stage,other.shape,marks.shape,y.shape)
    values,residual=err.residual_covariances_original(other,marks,y,chrom)
    out=[stage,len(y),sha(other),sha(marks),sha(y),
         ' '.join(other.columns),' '.join('_'.join(k) for k in marks.columns),' '.join(y.columns)]
    ids.append(out)
    grams[stage]=np.stack(list(values.values()))
    return values,residual
err.residual_covariances_original=err.residual_covariances
err.residual_covariances=original_grams
def panel(d,recs,y,tag):
    info={'_'.join(k)+(f'_{j}'):v[:,j] for k,v in recs.items() for j in [0,1]}
    record(pd.DataFrame(info),tag+'_measurements')
    record(y,tag+'_outcomes')
    if 'neighbors' in d:record(d[['chrom','start','neighbors']],tag+'_neighbors')
d,r,y=inputs.bins()
panel(d,r,y,'grid')
d,r,y,z,a=inputs.elements()
panel(d,r,y,'peaks')
record(z,'controls')
record(a,'other_age')
del d,r,y,z,a
tag='main'
original=err.estimate
def observe(label,d,records,y,z,terms,*args,**kw):
    global model
    model=label
    design_capture('main_'+label,d,records,y,z,terms,**kw)
    return original(label,d,records,y,z,terms,*args,**kw)
err.estimate=observe
err.main()
np.savez_compressed(dest/'main_moments.npz',**grams)
grams={}
def capture_support(text,p,stage):
    source=dict(__name__='isolated',__file__=str(p))
    exec(compile(text,str(p),'exec'),source)
    analyze=source['analyze']
    def observe(label,d,records,y,z,terms,atac,*a,**kw):
        global model
        model=label
        if stage=='final':
            design_capture('bands_'+label,d,records,y,z,terms)
        return analyze(label,d,records,y,z,terms,atac,*a,**kw)
    source['analyze']=observe
    try:
        source['region_study']()
        source['peak_study']()
    except (IndexError,AttributeError) as e:
        error=traceback.format_exc()
        assert stage!='final'
        if stage=='width':assert 'out of bounds for axis 1 with size 2' in error
        else:assert "object has no attribute 'row'" in error
        (dest/(stage+'_failure.log')).write_text(error)
        print(stage,'stopped after',len(source['RECORDS']),'fits',e)
        record(pd.DataFrame(source['RECORDS']),stage+'_before_error')
        return
    assert stage=='final'
    source['finish']()
for script,log,stage in [(study/'logs/initial_sensitivity.py.txt','activity_bands','width'),
                          (study/'logs/missing_row.py.txt','band_replay','missing'),
                          (code/'activity_sensitivity.py','band_index','final')]:
    tag='bands'
    hash_code(script,log,'activity_sensitivity.py')
    if stage!='final':
        err.residual_covariances=err.residual_covariances_original
    else:err.residual_covariances=original_grams
    capture_support(script.read_text(),script,stage)
pd.DataFrame(ids,columns=['model','n','x','marks','y','cols','measure','outcomes']).to_parquet(dest/'inputs.parquet',index=False)
np.savez_compressed(dest/'sensitivity_moments.npz',**grams)
print('All captures completed')
