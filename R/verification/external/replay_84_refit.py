"""Recover refit variants and retain their actual input rows and all individual weights."""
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
dest=Path('verification/external/iterations/84/fits')
dest.mkdir(exist_ok=True,parents=True)
def capture(d,name):
    key=name.split('.')[0]
    d.to_parquet(folder/(key+'.parquet'),index=False,compression='zstd')
    print(stage,key,d.shape)
review_paths.write=capture
import screen,refit,residual
releases=[('refit','refit_initial.py.source','refit'),('four','refit_four.py.source','refit_final'),
          ('current','refit.py',None),('early_pair','residual_initial.py.source','residual'),
          ('pairs','residual.py','residual_checked')]
def archive_fit(x,v,group,w):
    i=len(calls)
    rows.append(pd.DataFrame(dict(fit=i,row=x.index.to_numpy(),group=v,w=w)))
    calls.append(dict(fit=i,n=len(x),fields=' '.join(x.columns),arms=' '.join(group),
         design=hashlib.sha256(np.ascontiguousarray(x,dtype='<f8').tobytes()).hexdigest()))
def archive_profiles(subs):
    data=[]
    for (comparison,step,rot,fold),x in subs.items():
        for j,zone in enumerate(['core','mid','outer']):
            data.append(pd.DataFrame(x[j],columns=['F','M','CAC']).assign(contrast=comparison,
                         step=step,rot=rot,fold=fold,zone=zone,omit=np.arange(20)))
    capture(pd.concat(data,ignore_index=True),'omit')
for stage,name,log in releases:
    folder=dest/stage
    folder.mkdir(exist_ok=True)
    path=review/('logs' if name.endswith('.source') else 'code')/name
    src=path.read_text()
    digest=hashlib.sha256(src.encode()).hexdigest()
    if log:assert digest in (review/'logs'/(log+'.log')).read_text()
    print(stage,digest)
    assert not any(s in src for s in ['to_csv','to_parquet','unlink','.write_text'])
    rows=[];calls=[]
    scope=dict(__file__=str(path),__name__='replay')
    if stage=='pairs':
        assert src.count("    p=pd.DataFrame(examples)")==1
        src=src.replace("    p=pd.DataFrame(examples)","    archive_profiles(subs)\n    p=pd.DataFrame(examples)")
        scope['archive_profiles']=archive_profiles
    exec(compile(src,str(path),'exec'),scope)
    solver=scope['solve_weights']
    if stage in ('current','pairs'):
        def check(x,v,*args):
            out=solver(x,v,*args)
            archive_fit(x,v,args[0] if args else screen.GROUPS,out)
            return out
        scope['solve_weights']=check
    try:scope['main']()
    except KeyError as err:
        if stage!='refit' or err.args!=('split',):raise
        (folder/'failure.log').write_text(traceback.format_exc())
        print('reproduced expected earlier summary failure')
    else:assert stage!='refit'
    if calls:
        capture(pd.DataFrame(calls),'inputs')
        capture(pd.concat(rows,ignore_index=True),'weights')
    if stage=='current':
        peaks,d=screen.centers()
        y,gen,eligible,samples=screen.signal(peaks)
        computed,rotations=screen.reconstruct(peaks,gen,eligible,samples)
        info=[]
        for (split,method,rule),assignment in computed.items():
            info.append(pd.DataFrame(dict(split=split,method=method,rule=rule,row=assignment.index,group=assignment.to_numpy())))
        capture(pd.concat(info,ignore_index=True),'classifications')
        capture(pd.DataFrame({'_'.join(key):np.asarray(value) for key,value in y.items()}),'signals')
