"""Restore the documented failed diagnostic and capture the two completed analyses."""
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

import describe as dna
import profiles as marks
import traceback
dest=Path("verification/external/iterations/81/description")
dest.mkdir(parents=True,exist_ok=True)
lines=(code/'describe.py').read_text().splitlines(keepends=True)
old=''.join(lines[:77])+"""                mu=summarize(g[list(d)].mean()).rename_axis(['split','group'])
                mu['n']=g.size().to_numpy()
"""+''.join(lines[83:])
digest=hashlib.sha256(old.encode()).hexdigest()
assert digest+'  code/describe.py' in (study/'logs/describe.log').read_text().splitlines()
(dest/'initial.py.txt').write_text(old)
print('Exact prior program',digest)
def capture(frame,path,**kwargs):
    assert path.parent==tab
    frame.to_parquet(dest/(path.name.split('.')[0]+'.parquet'),index=False,compression='zstd')
def redirect(source):
    assert source.count("f.to_parquet(TAB/")==1 and source.count('to_parquet')==1
    return source.replace("f.to_parquet(TAB/","f.to_parquet(dest/")
ns=dict(vars(dna),__name__="earlier",dest=dest)
exec(compile(redirect(old),'describe_initial.py','exec'),ns)
ns['write']=lambda frame,path,**kwargs:frame.to_parquet(dest/'initial_screening.parquet',index=False)
try:
    ns['original']()
except AssertionError as e:
    trace=traceback.extract_tb(e.__traceback__)
    assert trace[-1].name=='summarize' and trace[-1].lineno==41
    previous=e.__traceback__.tb_next
    call=previous.tb_frame.f_locals
    row=previous.tb_next.tb_frame.f_locals
    bad=row['d'].loc[(row['T']<=0).any(1)]
    print('First failure',call['z'],call['mask'],call['key'],row['time'],row['letter'],bad.index.tolist())
    bad.to_csv(dest/'diagnostic_failure.tsv',sep='\t')
    (dest/'failure.log').write_text(traceback.format_exc())
else:raise AssertionError('no historical failure')
ns=dict(vars(dna),write=capture,dest=dest)
exec(compile(redirect(inspect.getsource(dna.original)),'describe_replay.py','exec'),ns)
ns['original']()
def save_arms(arms):
    tables=[]
    for (mask,spec),frame in arms.items():
        d=frame.stack().rename('weight').reset_index()
        d.columns=['row','group','weight']
        tables.append(d.assign(mask=mask,spec=spec))
    pd.concat(tables,ignore_index=True).to_parquet(dest/'mark_weights.parquet',index=False,compression='zstd')
ns=dict(vars(marks),write=capture,save_arms=save_arms)
source=inspect.getsource(marks.full)
assert source.count("    output=[]")==1 and 'to_parquet' not in source
exec(compile(source.replace("    output=[]","    save_arms(arms)\n    output=[]"),'profiles_replay.py','exec'),ns)
ns['full']()
