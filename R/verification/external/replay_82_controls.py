"""Retain raw measurements before rounding, including both exposure scales and CAC adjustments."""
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

import check_pilots as cp
import mark_ratios as mr
import dynamic_range as dy
import window_check as wc
import cac_balance as ca
dest=Path("verification/external/iterations/82/controls")
dest.mkdir(parents=True,exist_ok=True)
def save(frame,path,**options):
    assert path.parent==tab
    key=path.name.split('.')[0]
    frame.to_parquet(dest/(key+'.parquet'),index=False,compression='zstd')
    print(key,frame.shape)
def run(func):
    text=inspect.getsource(func)
    assert text.count('to_parquet(')==text.count('to_parquet(TAB/')
    text=text.replace('to_parquet(TAB/','to_parquet(dest/')
    if func==dy.main:
        text=text.replace('    o=gaps(den,','    save(den,TAB/"logit.tsv")\n    o=gaps(den,')
    ns=dict(func.__globals__,dest=dest,write=save,save=save)
    exec(compile(text,'replay_'+func.__module__+'.py','exec'),ns)
    ns[func.__name__]()
for entry in [cp.compare,mr.main,wc.main,dy.main,ca.run_comparison]:
    print('Starting',entry.__module__,flush=True)
    run(entry)
