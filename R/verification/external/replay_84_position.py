"""Inspect the two charts and all positional omissions without writing into synthesis."""
from pathlib import Path
import os,sys,inspect,hashlib
import numpy as np
import pandas as pd
root=Path('../synthesis').resolve()
sys.path.insert(0,str(root/'code'))
import verify
out=Path('verification/external/iterations/84/position')
out.mkdir(exist_ok=True)
for name in ['verify.py','brief.py','figures.py']:
    p=root/'code'/name
    print(p,hashlib.sha256(p.read_bytes()).hexdigest())
verify.figure_sources()
def record(values):
    d=[]
    for (zone,arm,pair),rows in values.items():
        for i,omit in enumerate(rows):
            d.append(pd.DataFrame(dict(zone=zone,group=arm,pair=pair,allocation=i,drop=np.arange(20),change=omit)))
    df=pd.concat(d,ignore_index=True)
    print('All individual positions',df.shape)
    df.to_parquet(out/'positions.parquet',index=False)
src=inspect.getsource(verify.positions)
assert src.count('    for row in expected.itertuples():')==1
src=src.replace('    for row in expected.itertuples():','    record(values)\n    for row in expected.itertuples():')
scope=dict(vars(verify),record=record)
exec(compile(src,'position-check.py','exec'),scope)
scope['positions']()
import matplotlib
matplotlib.use('Agg')
import figures,brief
installed=[]
def save_table(d,name):
    assert name=='position'
    d.to_csv(out/'source.tsv',sep='\t',index=False,float_format='%.12g')
    assert (out/'source.tsv').read_bytes()==(root/'data/position.tsv').read_bytes()
    return d
original=figures.dot
def keep(ax,x,r,color,style='o',tiny=True,labels=True,top=True):
    original(ax,x,r,color,style,tiny,labels,top)
    a=ax.texts[-1]
    points=ax.collections[-1].get_offsets()
    for i,(xp,yp) in enumerate(points):
        installed.append(dict(comparison=r.comparison,zone=r.zone,x=x,effect=r.effect,lo=r.lo,hi=r.hi,
                    color=color,marker=style,top=top,text=a.get_text(),tip=a.xy[1],pool=figures.POOL[i],pool_x=xp,pool_y=yp))
figures.table=save_table
figures.dot=keep
figures.finished=lambda f,n:figures.plt.close(f)
figures.shape()
pd.DataFrame(installed).to_csv(out/'points.tsv',sep='\t',index=False)
print(len(installed),'open circles')
with brief.pdf.open() as doc:
    brief.sites(doc)
    page=doc[0]
    bars=[d for d in page.get_drawings() if 530<d['rect'].y0<632 and d['rect'].height==0 and d['width']==1.5]
    dots=[d for d in page.get_drawings() if 530<d['rect'].y0<632 and 6<d['rect'].height<6.2]
    assert len(bars)==len(dots)==6
    values=[]
    for b,d in zip(bars,dots):
        r=b['rect']; e=d['rect']
        values.append(dict(y=r.y0,lo=r.x0,hi=r.x1,x=(e.x0+e.x1)/2))
    pd.DataFrame(values).to_csv(out/'brief.tsv',sep='\t',index=False)
    with brief.pdf.open(root.parent/'Synthesis.pdf') as original:
        assert page.get_text()==original[1].get_text()
    print('brief page two matched')
