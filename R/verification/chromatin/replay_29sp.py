"""Isolate original K36 sensitivity, normal ranks and prediction rows."""
import os
import inspect
import numpy as np
import pandas as pd
from pathlib import Path
from replay_29_panels import retained_panels

root = Path(os.environ["BAP1_SPECIFIC_REPLAY"])
root.mkdir(exist_ok=False,parents=True)
scratch = retained_panels("genes_link external_response joint specificity_panel specificity "
                          "k36_sensitivity k36_uniform laas_predict")
path = scratch/"specificity_panel.py"
original = path.read_text()
assert original.count("FOLDER.mkdir(exist_ok=True)")==1
path.write_text(original.replace("FOLDER.mkdir(exist_ok=True)","assert FOLDER.is_dir()"))
import k36_sensitivity as test
import k36_uniform as uniform
import laas_predict as public

source_fit = test.weigh
terms = []


def capture(target,x):
    frame = inspect.currentframe().f_back
    f = frame.f_locals
    high,low,quality = source_fit(target,x)
    i = len(terms)
    terms.append(dict(mark=f["marker"],mode=f["spec"],half=f["code"],n=len(x),number=i,
                      fields=",".join(x.columns)))
    key = f["q"].landmark.str.replace("ub_","",regex=False).astype(int)
    mat = np.column_stack([key,target,high,low,f["score"][f["keep"]]])
    mat.T.astype("<f8").tofile(root/f"{i}.bin")
    return high,low,quality


test.weigh = capture
test.run()
pd.DataFrame(terms).to_csv(root/"ranked.tsv",sep="\t",index=False)
source_models = public.grouped_analysis
d,vars = public.align()
d[["landmark","chrom",*vars]].to_csv(root/"ranks.tsv.gz",sep="\t",index=False,na_rep="NA")
public.correlations(d,vars)


def models(train,features,targets,test=None):
    scope = inspect.currentframe().f_back.f_locals["name"]
    fit,detail,trace = source_models(train,features,targets,test=test)
    trace.to_csv(root/f"predictions_{scope}.tsv.gz",sep="\t",index=False,na_rep="NA")
    pd.DataFrame([dict(model=k,fields=",".join(v)) for k,v in features.items()]).to_csv(
           root/f"columns_{scope}.tsv",sep="\t",index=False)
    return fit,detail,trace


public.grouped_analysis = models
public.predict_reference(d)
print("Captured",sum(row["n"] for row in terms),"rank rows and all 3 prediction sets.")
