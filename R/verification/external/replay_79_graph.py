"""Read the two plot layouts and save their exact point and interval geometry."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys,os,hashlib,inspect
root=Path('..').resolve()
work=Path(os.getenv('BAP1_WORK','/data2/codex/work'))
os.environ.update(RESEARCH=str(root),WORK=str(work))
old=root/'verification'
study=root/'reviews/audit_primary'
sys.path[:0]=[str(study),str(old)]
dest=Path("verification/external/iterations/79")
dest.mkdir(parents=True,exist_ok=True)

os.environ['MPLBACKEND']='Agg'
for name,source in [('first','first_layout.py.txt'),('final','figure.py')]:
    folder=dest/name
    folder.mkdir(exist_ok=True)
    text=(old/source).read_text()
    # Redirect all writes. Keep the original SOURCE for the two TSVs.
    assert text.count('HERE/')==2 and text.count('fig.savefig(')==1
    code=text.replace('HERE/','folder/')
    ns=dict(__file__=str(old/source),__name__="replay",folder=folder)
    exec(compile(code,'replay_plot.py','exec'),ns)
    points=[];interval=[]
    for key,ax in zip(['mean','slope'],ns['axes']):
        print(name,key,ax.get_xlim(),ax.get_ylim())
        for entry in ax.collections:
            for x,y in entry.get_offsets():
                points.append(dict(panel=key,x=x,y=y))
        for line in ax.lines[1:]:
            lo,hi=line.get_xdata()
            interval.append(dict(panel=key,lo=lo,hi=hi,y=line.get_ydata()[0]))
    assert len(points)==80 and len(interval)==16
    pd.DataFrame(points).to_parquet(folder/'points.parquet',index=False)
    pd.DataFrame(interval).to_parquet(folder/'limits.parquet',index=False)
