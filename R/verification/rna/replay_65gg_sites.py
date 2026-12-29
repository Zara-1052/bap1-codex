"""Astra python -B verification/rna/replay_65gg_sites.py from research/R.
Capture held-out designs, all per-fold predictions and sampled identities
in a separate replay of the GST verification."""
import os,sys
from pathlib import Path
import pandas as pd
import numpy as np
root=Path.cwd()
study=(root.parent/"reviews/gst").resolve()
os.environ.update(RESEARCH=str(root.parent),WORK="/data2/codex/work",REPOS="/data2/codex/repos")
sys.path.insert(0,str(root.parent/"code/core"))
out=root/"verification/rna/iterations/gst"/os.environ.get("GST_SITE_REPLAY","verified_sites")
out.mkdir(exist_ok=False,parents=True)
code=(study/"verify.py").read_text()
assert code.count("HERE=Path(__file__).resolve().parent")==1
code=code.replace("HERE=Path(__file__).resolve().parent","HERE=destination")
assert "__file__" not in code
code=code.replace("a=a.sort_values(COLUMNS)","a[COLUMNS+['group']].to_csv(HERE/'sample_order.tsv.gz',sep='\\t',index=False)\n    a=a.sort_values(COLUMNS)")
ns=dict(__name__="verification",destination=out)
exec(compile(code,str(study/"verify.py"),"exec"),ns)
scores=[]
cv=ns["cross_val_predict"]
def trace(model,x,y,cv):
    i=len(scores)+1
    if i in [3,6]:
        print("Saving","design",i,flush=True)
        np.save(out/f"design_{i}.npy",x.to_numpy(dtype=float))
        pd.DataFrame(dict(row=x.index,fold=cv.test_fold,response=y)).to_csv(out/f"folds_{i}.tsv.gz",sep="\t",index=False)
    result=original(model,x,y,cv=cv)
    scores.append(result)
    np.save(out/f"prediction_{i}.npy",result)
    print("Fitted",i,len(x),x.columns.tolist(),flush=True)
    return result
original=cv
ns["cross_val_predict"]=trace
sites=ns["peak_counts"]()
sites[["chrom","start","end","Fold","FDR","row","group","artifact","nref_200","CAC_delta","CAC_n","n_CAC"]].to_csv(
       out/"tested.tsv.gz",index=False,sep="\t")
ns["prediction"](sites)
print("Complete",len(scores),"sets")
