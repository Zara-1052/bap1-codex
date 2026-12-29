"""Recover plotted point, curve, mean and interval coordinates from both layouts."""
from pathlib import Path
import sys,os,hashlib
import numpy as np
import pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
       MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
study=root/"investigations/masking"
sys.path[:0]=[str(study),str(root/'code/core')]

os.environ['MPLBACKEND']='Agg'
import matplotlib.pyplot as plt
dest=Path('verification/external/iterations/59/figure')
dest.mkdir(parents=True,exist_ok=True)
for file,version in [(study/'figure.py','final'),(root/'reviews/final/initial/masking_figure.py.txt','initial')]:
    source=file.read_text()
    path=dest/version
    path.mkdir(exist_ok=True)
    assert source.count("write(")==2
    assert source.count("fig.savefig(")==1
    ns=dict(__file__=str(study/"figure.py"),__name__="replay")
    exec(compile(source,str(file),'exec'),ns)
    def capture(frame,out,**kwargs):
        assert out.parent==study/'results'
        frame.to_csv(path/out.name,sep='\t',index=False)
    ns['write']=capture
    ns['FIG']=path
    fig,ax=plt.subplots(1,5)
    ns['libraries'](ax[0])
    ns['curves'](ax[1],'B','lab_logFC',(.38,1.86),'')
    ns['curves'](ax[2],'C','total_adult',(-40,40),'')
    ns['chemistry'](ax[3])
    ns['forest'](ax[4])
    records=[]
    def save(panel,obj,x,y):
        for a,b in zip(x,y):
            records.append(dict(panel=panel,kind=obj,x=a,y=b))
    for label,axis in zip('ABCDE',ax):
        print(version,label,axis.get_xlim(),axis.get_ylim())
        for item in axis.collections:
            if hasattr(item,'get_segments'):
                for segment in item.get_segments():
                    save(label,'segment',*segment.T)
            else:
                save(label,'point',*item.get_offsets().T)
        if label in 'BC':
            for group,line in zip(ns['ARMS'],axis.lines):
                save(label,group,line.get_xdata(),line.get_ydata())
    pd.DataFrame(records).to_parquet(path/'layers.parquet',index=False)
    print(version,len(records))
    plt.close(fig)
