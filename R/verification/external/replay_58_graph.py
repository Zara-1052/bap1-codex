"""Capture the historical plotting coordinates without writing into the source study."""
from pathlib import Path
import sys,os,hashlib
import numpy as np
import pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
       MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
study=root/"investigations/evoc_strands"
sys.path[:0]=[str(study),str(root/'code/core')]

os.environ['MPLBACKEND']='Agg'
import figure as g
dest=Path("verification/external/iterations/58/figure")
dest.mkdir(parents=True,exist_ok=True)
def write(frame,file,**kwargs):
    assert file.name=="figure_chemistry.tsv"
    frame.to_csv(dest/file.name,sep='\t',index=False)
g.write=write
def save(figure,path):
    records=[]; labels=[]
    for panel,ax in zip("ABCDE",figure.axes):
        print(panel,ax.get_xlim(),ax.get_ylim())
        for dots in ax.collections:
            for x,y in dots.get_offsets():
                records.append(dict(panel=panel,x=x,y=y))
        for word in ax.texts:
            x,y=word.get_position()
            labels.append(dict(panel=panel,x=x,y=y,label=word.get_text()))
    pd.DataFrame(records).to_parquet(dest/'points.parquet',index=False)
    pd.DataFrame(labels).to_parquet(dest/'labels.parquet',index=False)
    print(len(records),'points and',len(labels),'labels')
g.save=save
g.make()
