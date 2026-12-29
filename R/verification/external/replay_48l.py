"""Capture each retained set of weights and chromosome omissions in the NSD audit.
From the archived window and weight tables, evaluate only the comparison functions.
Discard the historical export call and send the new evidence to a separate path.
"""
from pathlib import Path
import ast, hashlib
import numpy as np
import pandas as pd
from scipy.stats import t

R=Path("../investigations")
OUT=R/"nsd_check/results"
src=OUT.parent/"compare.py"
AUTO=["chr"+str(i) for i in range(1,20)]
GROUPS=["ncwt","ncko"]
FOLDS=["11","12","21","22"]
dest=Path("verification/external/48l_replay")
dest.mkdir(exist_ok=True)
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def write(x,name):
    assert name in ("arms.tsv","groups.tsv","support.tsv","contrasts.tsv")

doc=ast.parse(src.read_text())
definitions=[node for node in doc.body if isinstance(node,(ast.Assign,ast.AugAssign,ast.FunctionDef))]
print(src,digest(src),flush=True)
exec(compile(ast.Module(definitions,type_ignores=[]),str(src),"exec"))
original_contrast=contrast
record={}
labels=[]
def contrast(x,weights,left,right,params):
    label=" ".join((params["fold"],params["support"],left,right,params["model"]))
    assert label not in labels
    labels.append(label)
    for side,arm,w in zip(["left","right"],[left,right],weights):
        idx=np.flatnonzero(w>0)
        assert len(idx)>1
        info,omit=estimate(x,w,arm)
        record[f"{len(labels)}_{side}_sites"]=idx.astype("i4")
        record[f"{len(labels)}_{side}_weights"]=w[idx]/w[idx].sum()
        record[f"{len(labels)}_{side}_omitted"]=omit
    return original_contrast(x,weights,left,right,params)
main()
record["labels"]=np.array(labels)
np.savez_compressed(dest/"decisions.npz",**record)
print(len(labels),"sets of positive-weight windows on both sides")
