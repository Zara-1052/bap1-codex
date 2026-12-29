"""Repeat the historical raw-gene selection and all 100 thinnings.
From research/R run with the astra interpreter and PYTHONDONTWRITEBYTECODE=1.
The prepare and thinning functions read source data only.
"""
from pathlib import Path
from hashlib import sha256
import sys, os
import numpy as np
import pandas as pd
study = Path("../investigations/long_genes").resolve()
root = study.parent.parent
os.environ.update(RESEARCH=str(root),WORK=str(root.parent/"work"),REPOS=str(root.parent/"repos"))
sys.path[0:0] = [str(study),str(root/"code/core")]
sys.dont_write_bytecode = True
from components import prepare, thinning, SEED, SOURCES

d, raw, pairs, sizes = prepare()
mask = (d.panel=="other").to_numpy() & np.logical_and.reduce([raw[key].mean(1)>=10 for key in SOURCES])
x = {key:raw[key][mask].astype("i8") for key in ("intron","junction")}
goal = np.minimum(x["intron"].sum(1),x["junction"].sum(1))
rng = np.random.default_rng(SEED)
rows = []
for i in range(100):
    for key,values in x.items():
        sampled = thinning(values,goal,rng)
        rows.append(dict(draw=i,measure=key,target=goal.sum(),
                         sha256=sha256(sampled.astype("<i4").tobytes(order="F")).hexdigest()))
pd.DataFrame(rows).to_csv("verification/rna/19m_reference_draws.tsv",index=False,sep="\t")
print(len(rows),"count matrices for",len(goal),"genes")
