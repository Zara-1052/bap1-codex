"""From research/R with astra Python   python -B verification/rna/replay_61p.py
Capture original matching features and weights, including the unsaved
distant-background fits. Never call the historical output routine.
"""
from pathlib import Path
import hashlib, os, sys
import numpy as np
import pandas as pd

study = Path("../investigations/state_mixture").resolve()
work = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
os.environ.update(WORK=str(work),RESEARCH=str(study.parents[1]),SB=str(work/"retained/state_mixture"))
sys.dont_write_bytecode = True
sys.path.insert(0,str(study/"code"))
import match, weighting

def digest(a):
    return hashlib.sha256(np.asarray(a,dtype="<f8").tobytes(order="F")).hexdigest()
x = match.positions()
p = match.read_panels()
counts = {s:match.normal_counts(x,s,True) for s in ["F","M","both"]}
raw = match.bulk_counts()
entries = []
for experiment in ["reference","control","sensitivity"]:
    mode_before = None
    step = 0
    saved = {}
    for mode,code,train,test,state,context,old,new,tests in match.choices(experiment):
        if mode_before!=mode:
            _,anchor = match.eligible(x,mode)
            profiles,relative,tech,controls = match.derive(counts,x,anchor,raw)
            mode_before=mode
        groups = match.sets(p,mode,code)
        for first,second in tests:
            step+=1
            tag = f"{experiment}_{step}"
            i,j = groups[first],groups[second]
            indices = np.r_[i,j]
            selection = profiles[train].iloc[indices].reset_index(drop=True)
            auxiliary = tech.iloc[indices].reset_index(drop=True)
            ctrl = controls[old][indices] if old!="none" else None
            f = weighting.features(selection,auxiliary,ctrl,match.class_names(state),context).to_numpy(float)
            z = weighting.transform(f)
            wa,wb,info = weighting.balance(f[:len(i)],f[len(i):],"fixed" if second=="anchor" else "overlap")
            saved[tag] = np.r_[wa,wb]
            entries.append(dict(fit_id=tag,n_a=len(i),n_b=len(j),columns=f.shape[1],rank=z.shape[1],
                features=digest(f),standardized=digest(z),weights=digest(saved[tag]),
                indices=digest(indices),iterations=info["iterations"]))
        print(experiment,mode,train,test,step,flush=True)
    np.savez_compressed(f"verification/rna/61p_{experiment}_weights.npz",**saved)
pd.DataFrame(entries).to_csv("verification/rna/61p_history.tsv",index=False,sep="\t")
