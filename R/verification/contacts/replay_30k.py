"""Read-only first-version checks. Run with astra from research/R.
The original summarize function receives the original fits and labels.
Retain its intermediate width terms, normally discarded by classify.
"""
import ast
import hashlib
from pathlib import Path
import sys
import warnings
import numpy as np
import pandas as pd

root = Path("../reviews/audit_contacts")
out = Path("verification/contacts")
print(sys.version, pd.__version__, np.__version__)
def source(name):
    file = root / name
    print(hashlib.sha256(file.read_bytes()).hexdigest(), file)
    return file

old = source("archive/replacement_initial.py.txt")
source("archive/selection_first.py.txt")
chroms = [f"chr{i}" for i in range(1,20)]
weights = np.random.default_rng(8322).multinomial(19,np.ones(19)/19,10000)
function = next(item for item in ast.parse(old.read_text()).body
                if isinstance(item,ast.FunctionDef) and item.name=="summarize")
# Save the width-stratified per-chromosome table without changing the
# arithmetic in the archived function or running its surrounding driver.
function.body.insert(-1,ast.parse("stored.append(v.copy())").body[0])
stored = []
exec(compile(ast.Module(body=[function],type_ignores=[]),str(old),"exec"))

fits = pd.read_table(source("loops/adult_refits.tsv.gz"))
sets = {k:v for k,v in fits.groupby("rule") if k!="all"}
z = pd.read_table(source("loops/adult_cluster.tsv.gz"))
sets["cluster"] = z.assign(direction=z.cluster_direction)
cols = ["chrom","start","end"]
marks = pd.read_table(source("loops/anchor_labels.tsv.gz")).set_index(cols)
rows, discarded = [], []
for rule, d in sets.items():
    legacy = "legacy_" if rule=="historical" else ""
    def arm(j):
        keys = d[["chr"+j,"start"+j,"end"+j]].set_axis(cols,axis=1)
        return marks.loc[pd.MultiIndex.from_frame(keys)].reset_index()
    a,b = arm("1"), arm("2")
    x,y = a[legacy+"type"], b[legacy+"type"]
    ap, ae, pc = "Active_Promoter","Active_Enhancer","Polycomb"
    classes = dict(enh_enh=x.eq(ae)&y.eq(ae),
                   pro_enh=(x.eq(ap)&y.eq(ae))|(x.eq(ae)&y.eq(ap)),
                   pro_pro=x.eq(ap)&y.eq(ap),polycomb_polycomb=x.eq(pc)&y.eq(pc),
                   ctcf_ctcf=a[legacy+"ctcf"]&b[legacy+"ctcf"])
    for category,selected in classes.items():
        for direction,code in [("up","up_in_mutant"),("down","down_in_mutant")]:
            t=d[["chr1","start1","end1"]].set_axis(cols,axis=1).reset_index(drop=True)
            q=selected.to_numpy()
            result=summarize(t,q,d.direction.eq(code).to_numpy(),np.ones(len(t),dtype=bool))
            v=stored.pop()
            obs=weights@v[:,0]
            expected=weights@v[:,2]
            key=dict(rule=rule,category=category,direction=direction)
            rows.append(dict(**key,**result,n_zero=int((obs==0).sum())))
            for j in np.where(obs==0)[0]:
                discarded.append(dict(**key,draw=int(j+1),expected=expected[j]))
pd.DataFrame(rows).to_csv(out/"30k_initial.tsv",sep="\t",index=False,mode="x")
pd.DataFrame(discarded).to_csv(out/"30k_initial_zero.tsv",sep="\t",index=False,mode="x")
print("First pass",len(rows),"tests,",len(discarded),"zero draws")

file = source("replacement/membership.tsv.gz")
with warnings.catch_warnings(record=True) as seen:
    warnings.simplefilter("always",pd.errors.DtypeWarning)
    raw=pd.read_table(file)
print([str(w.message) for w in seen])
assert any(isinstance(w.message,pd.errors.DtypeWarning) for w in seen)
fixed=pd.read_table(file,dtype={"invariant":"boolean"})
for field in raw.columns:
    if field!="invariant": pd.testing.assert_series_equal(raw[field],fixed[field])
    else: pd.testing.assert_series_equal(raw[field].astype("boolean"),fixed[field])
print("All",len(fixed),"records preserve the labels and missing values")
