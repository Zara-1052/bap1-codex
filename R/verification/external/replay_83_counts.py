"""Preserve the failed consistency check and record pre-calibration sets."""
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
dest=Path('verification/external/iterations/83/counts')
dest.mkdir(exist_ok=True,parents=True)
def save(df,name):
    file=dest/(name.split('.')[0]+'.parquet')
    df.to_parquet(file,index=False,compression='zstd')
review_paths.write=save
for label,path in [('counts',review/'logs/counts_initial.py.source'),('counts_review',review/'code/counts.py')]:
    source=path.read_text()
    digest=hashlib.sha256(source.encode()).hexdigest()
    log=(review/'logs'/(label+'.log')).read_text()
    assert digest+'  code/counts.py' in log
    assert not any(v in source for v in ['to_csv','to_parquet','.write_text','unlink'])
    print(label,digest)
    ns=dict(__file__=str(path),__name__='test')
    exec(compile(source,str(path),'exec'),ns)
    if label=='counts':
        try:ns['main']()
        except KeyError as err:
            assert err.args==('comparison',)
            (dest/'initial_failure.log').write_text(traceback.format_exc())
            print('reproduced',type(err).__name__,err)
        else:raise AssertionError('historical identity check did not stop')
    else:
        save(ns['eligible']().reset_index(),'eligible')
        disjoint=ns['disjoint']
        retained=[]
        def keep(frame):
            result=disjoint(frame)
            retained.append(result[['row','group']].assign(call=len(retained)+1))
            return result
        ns['disjoint']=keep
        ns['main']()
        save(pd.concat(retained,ignore_index=True),'disjoint')
