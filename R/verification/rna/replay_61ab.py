"""From research/R in astra Python   python -B verification/rna/replay_61ab.py
Retain unrounded source matrices before the 32 nonlinear optimization runs.
"""
from pathlib import Path
import os, sys
import numpy as np
study = Path("../investigations/state_mixture").resolve()
work = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
os.environ.update(WORK=str(work),RESEARCH=str(study.parents[1]),SB=str(work/"retained/state_mixture"))
sys.dont_write_bytecode = True
sys.path.insert(0,str(study/"code"))
import witness as original
values={}
for arm in ["F","M"]:
    profiles,values_by_sample,keys,age=original.distant_panel(arm,original.STATES)
    spec=original.Spec(train=arm,reference=original.HELDOUT[arm])
    matched,counts,labels=original.weighted_data(spec,original.STATES)
    p=np.vstack([profiles,matched])
    y=np.vstack([values_by_sample,counts])
    pairs=original.PAIR_TARGETS[:3]
    comparisons=original.markers()+age+pairs+[("matched/"+a,"matched/"+b) for a,b in pairs]
    a,b,obs=original.ratio_table(p,y,keys+labels,comparisons)
    for label,value in dict(a=a,b=b,lab=y,effect=obs["effect"],se=obs["se"]).items():
        print(arm,label,value.shape,value.strides,flush=True)
        values[arm+"_"+label]=value
np.savez_compressed("verification/rna/61ab_inputs.npz",**values)
