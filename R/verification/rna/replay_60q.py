"""Expose unsaved original transfer-model inputs to check_60q_designs.R.

Use only the two original pure functions and the bootstrap draw statement.
No source path setup, downloads, writes, or program entry points are executed.
"""
import ast
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler as BaseScaler
from sklearn.linear_model import LogisticRegression as BaseLogistic

root = Path("..").resolve()
study = root / "investigations/composition"
source = study / "code/transfer.py"
archive = root.parent / "work/retained/atlas/dyads"
tiles = pd.read_parquet(archive / "context.parquet")
ok = np.load(archive / "late_export_available.npy")
first = tiles["first"].to_numpy()
last = first+tiles.n.to_numpy()
missing = np.r_[0,(~ok).cumsum()]
available = missing[first] == missing[last]
MAJOR = ["Granule","Purkinje","Golgi","MLI","Bergmann","Oligo"]

# Retain the design and the final fitted quantities from the archived fit.
class StandardScaler(BaseScaler):
    def fit_transform(self, data, *a, **k):
        global observed
        observed = super().fit_transform(data,*a,**k)
        return observed

class LogisticRegression(BaseLogistic):
    def fit(self, *a, **k):
        global beta, iterations
        result = super().fit(*a,**k)
        beta = np.r_[result.coef_.ravel(),result.intercept_]
        iterations = int(result.n_iter_[0])
        return result

tree = ast.parse(source.read_text())
keep = []
for definition in tree.body:
    if isinstance(definition,ast.FunctionDef) and definition.name in ("score","fit"):
        keep.append(definition)
    if isinstance(definition,ast.Assign) and getattr(definition.targets[0],"id","")=="DRAW":
        keep.append(definition)
assert len(keep)==3
exec(compile(ast.Module(body=keep,type_ignores=[]),str(source),"exec"))

def prepare(kind,train):
    global frame, good, profiles, degree
    frame = tiles if kind == "sum" else tiles.loc[available]
    good,profiles,degree = score(frame,train)

def model(panel,tag):
    positive, comparator = {"P63":("mature","quiet"),"P63_strong":("strong","quiet"),
                            "P60_DHS":("DHS","noDHS")}[panel]
    selected = {"greater15":degree>=15,"greater25":degree>=25,"variable":degree>=5,
                "all":degree>-101,"opposite":degree<=-15}[tag]
    idx = np.flatnonzero(good & selected & (frame[positive] | frame[comparator]))
    active = frame[positive].to_numpy()[idx]
    sub = frame.iloc[idx]
    w,imb = fit(sub,profiles[idx],active)
    return dict(index=sub.index.to_numpy(),active=active,degree=degree[idx],design=observed,
                beta=beta,iterations=iterations,weight=w.sum(0),imbalance=imb)
