"""Capture the six direct audit tables and the input decisions behind them."""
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

import inputs
def save(frame,name):
    assert Path(name).name==name and name.endswith('.tsv')
    frame.to_parquet(dest/name.replace('.tsv','.parquet'),index=False,compression='zstd')
    frame.to_csv(dest/name,sep='\t',index=False,float_format='%.12g')
inputs.save=save
import transfer,balance,agreement,unknown,verify
omitted=[];decisions=[];same=[];gap=[];leverage=[]
def record_transfer(mode,arm,label,s,k,i,u,v,fits,names):
    meta=dict(mode=mode,arm=arm,label=label,screen=s,pair=k)
    decisions.append(pd.DataFrame(dict(**meta,panel_index=i,site=u,weight=v)))
    omitted.append(pd.DataFrame(fits,columns=names).assign(**meta,omit=range(20)))
def capture_agreement(d,s,i,diffs,ab,rates,omit):
    same.append(pd.DataFrame(dict(depth=d,screen=s,panel_index=i,evoC=ab[:,0],EM=ab[:,1],
          evoC_F=diffs[0][:,0],EM_F=diffs[0][:,1],evoC_M=diffs[1][:,0],EM_M=diffs[1][:,1])))
    gap.append(pd.DataFrame(omit,columns=rates.keys()).assign(depth=d,screen=s,omit=range(20)))
def capture_weights(rule,label,w):
    for sample,x in w.items():
        i=np.flatnonzero(x[:,0])
        leverage.append(pd.DataFrame(dict(rule=rule,label=label,sample=sample,panel_index=i,w=x[i,0])))
def capture(module,before,add):
    source=inspect.getsource(module.run)
    assert source.count(before)==1 and ('save(' in source)
    source=source.replace(before,add+'\n'+before)
    ns=dict(vars(module),record_transfer=record_transfer,capture_agreement=capture_agreement,capture_weights=capture_weights)
    exec(compile(source,'replay_'+module.__name__+'.py','exec'),ns)
    ns['run']()
capture(transfer,'                    names.setdefault(label,tags)','                    record_transfer(mode,arm,label,s,k,i,u,v,fits,tags)')
balance.check()
capture(agreement,'            by.append(omit)','            capture_agreement(d,s,i,diffs,ab,rates,omit)')
capture(unknown,'        ref=(slopes.query','        capture_weights(rule,label,w)')
for label,parts in [('transferred',decisions),('omissions',omitted),('agreement_per_cpg',same),
                    ('agreement_omitted',gap),('leverage',leverage)]:
    x=pd.concat(parts,ignore_index=True)
    x.to_parquet(dest/(label+'.parquet'),index=False,compression='zstd')
    print(label,x.shape)
verify.ROOT=dest
verify.verify()
