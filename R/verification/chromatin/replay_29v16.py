"""Verification only. Capture each original pre-averaging fit and all selected rows."""
import ast
import hashlib
import inspect
import os
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from replay_29_panels import retained_panels, W, P

out = Path(os.environ["BAP1_K36_REPLAY"])
out.mkdir(exist_ok=False,parents=True)
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response")
f = scratch/"fragment_quant.py"
raw = f.read_text()
assert raw.count("DEST.mkdir(exist_ok=True)")==1
f.write_text(raw.replace("DEST.mkdir(exist_ok=True)","assert DEST.is_dir()"))
from branches import BalanceFailure,PerfectSeparationWarning,weigh as native
from k36_six import pairs,assay_panels
from age_scores import design_for,setup
from helpers import TAB,fetch
import side_response as sides
from side_response import assign,K36_ALL

records = []


def capture(target,design):
    frame = inspect.currentframe().f_back
    if frame.f_code.co_name=="assign":
        fields = frame.f_locals
        selected = fields["d"][fields["use"]]
        values = frame.f_back.f_back.f_locals
    else:
        assert frame.f_code.co_name=="nominate_sites"
        fields = frame.f_locals
        selected = fields["d"][fields["tail"]]
        values = frame.f_back.f_locals
    number = len(records)
    index = selected.landmark.str.replace("ub_","",regex=False).astype(int)
    records.append(dict(record=number,n=len(index),columns=",".join(design.columns),**values["desc"]))
    upper,lower,diagnostic = native(target,design)
    np.column_stack([index,target,upper,lower]).T.astype("<f8").tofile(out/f"{number}.bin")
    return upper,lower,diagnostic


def load(name,keys):
    path = P/"code"/(name+".py")
    print(path,hashlib.sha256(path.read_bytes()).hexdigest())
    selected = [f for f in ast.parse(path.read_text()).body if isinstance(f,ast.FunctionDef) and f.name in keys]
    assert len(selected)==len(keys)
    exec(compile(ast.Module(body=selected,type_ignores=[]),str(path),"exec"),globals())


load("methyl_groups",["tag"])
load("k36_metrics",["transformed","evidence","controls","nomination","nominate_sites","nominate_sides"])
weigh = sides.weigh = capture
d = setup(pd.read_parquet(TAB/"rebalance/d.parquet"),None)
local = fetch("ub","local",columns=["row",*K36_ALL]).set_index("row").loc[d.row]
raw = local[K36_ALL].to_numpy(dtype="f8").reshape(len(d),2,6)
tri = assay_panels(d)["k36me3"]


pooled = dict(center=[],flanks=[])


def select(d,k,tri,region):
    keep = k.reshape(len(d),-1).min(axis=1)>0
    choices = {"all":np.ones(len(d),bool)}
    if not keep.all():
        choices["positive"] = keep
    for name,mask in choices.items():
        for stamp,valid,failed,w in nomination(d,k,tri,region,name,mask):
            print(stamp,"accepted",len(valid),"failed",len(failed),flush=True)
            assert len(valid)==36 and not failed
            group = "center" if region=="center" else "flanks"
            names = ["upper","lower"] if group=="center" else ["left","right"]
            pooled[group].append(pd.DataFrame(w,columns=names).assign(
                    **stamp,landmark=d.landmark,all_positive=keep))


select(d,raw,tri,"center")
flanks,_,values = sides.prepare(sides.matched("primary"))
for region,k in values.items():
    select(flanks,k.reshape(len(flanks),2,2,6),None,region)
for group,weights in pooled.items():
    pd.concat(weights,ignore_index=True).to_csv(out/f"k36_metrics_{group}_weights.tsv.gz",
                                              sep="\t",index=False,na_rep="NA")
pd.DataFrame(records).to_csv(out/"fits.tsv",sep="\t",index=False)
print(len(records),"fits",sum(row["n"] for row in records),"selected rows")
