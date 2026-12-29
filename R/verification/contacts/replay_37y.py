"""Run the released audit in a private namespace and retain its pre-summary measurements.
The three probes only copy local objects after the calculation, without replacing inputs.
Run from research/R under astra. All writes go to verification/contacts.
"""
from pathlib import Path
import hashlib
import os
import numpy as np
import pandas as pd

root = Path.cwd().parent
os.environ["RESEARCH"] = str(root)
os.environ.setdefault("WORK", "/data2/codex/work")
os.environ["JOBLIB_MULTIPROCESSING"] = "0"
source = root / "reviews/audit_contacts/verify_astra.py"
print(source, hashlib.sha256(source.read_bytes()).hexdigest())
out = Path("verification/contacts")
code = source.read_text()
assert all(term not in code for term in ("to_csv","to_parquet","to_pickle","unlink(",".write("))
copy_blocks, copy_bins, copy_fits, copy_terms = [], [], [], []
edits = {
    "                    expect+=x[u,v,k,j]*x[u,v,j,k]/x[u,v,k,k]":
      "                    copy_blocks.append((s,u+1,v+1,x[u,v,j,j],x[u,v,k,j],x[u,v,j,k],x[u,v,k,k]))",
    "    y=x[target].to_numpy(float)":
      "    copy_bins.append(x[keys+target].copy())",
    "            yhat[hold]=fit.predict(s.transform(arr[hold]))":
      "            copy_terms.extend((model,chrom,n,mu,sd,a,b) for n,mu,sd,a,b in zip(names,s.mean_,s.scale_,*fit.coef_))",
    "        for j,k in enumerate(['fraction','total']):":
      "            copy_fits.append((model,k,yhat[:,j].copy()))",
}
for statement, addition in edits.items():
    assert code.count(statement) == 1
    code=code.replace(statement,statement+"\n"+addition)
env=dict(__name__="__main__",copy_blocks=copy_blocks,copy_bins=copy_bins,
         copy_fits=copy_fits,copy_terms=copy_terms)
exec(compile(code,str(source),"exec"),env)
assert len(copy_bins)==1 and len(copy_fits)==10 and len(copy_blocks)==2052
measurements=copy_bins[0]
for model,outcome,values in copy_fits:
    measurements[model+"_"+outcome]=values
measurements.to_parquet(out/"37y_original_forecasts.parquet",index=False)
pd.DataFrame(copy_blocks,columns=["sample","u","v","observed","to_enh","from_enh","total"]).to_csv(
    out/"37y_original_blocks.tsv",index=False,sep="\t")
pd.DataFrame(copy_terms,columns=["model","chrom","term","center","scale","fraction","total"]).to_csv(
    out/"37y_original_terms.tsv",index=False,sep="\t")
print("Recorded",len(copy_blocks),"block pairs and",len(copy_terms),"training terms")
