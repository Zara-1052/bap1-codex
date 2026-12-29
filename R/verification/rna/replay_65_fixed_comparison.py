"""Astra Python -B from research/R. Save every original weight and assignment."""
from pathlib import Path
import sys,os,numpy as np,pandas as pd
old=Path("../reviews/final/histone")
out=Path("verification/rna/iterations/65_fixed/profiles")
out.mkdir(parents=True,exist_ok=False)
s=old/"compare.py"
code=s.read_text().replace("HERE = Path(__file__).resolve().parent","HERE = destination")
code=code.replace('return pd.read_table(HERE/name)','return pd.read_table(source/name)')
assert '__file__' not in code
weights={}
ids=[]
def save_weights(info,wa,wb):
    i=len(ids)+1
    ids.append(dict(index=i,**info))
    weights[f"group_{i}"]=wa
    weights[f"others_{i}"]=wb
def save_bins(x,region):
    fields=["dev_id","state","group","chrom","dp_length","late_density","dp_length10","dp_length20","late_density10","late_density20"]
    x[fields].to_csv(out/f"bins_{region}.tsv.gz",index=False,sep="\t")
def write(frame,name):
    frame.to_csv(out/name,sep="\t",index=False)
code=code.replace("                    coverage.append(","                    save_weights(info,wa,wb)\n                    coverage.append(")
code=code.replace("    metrics = x[col].to_numpy()","    save_bins(x,parts['region'])\n    metrics = x[col].to_numpy()")
ns=dict(__name__="replay",destination=out,source=old,save_bins=save_bins,save_weights=save_weights)
exec(compile(code,str(s),"exec"),ns)
ns["write"]=write
ns["main"]()
write(pd.DataFrame(ids),"weight_keys.tsv")
np.savez_compressed(out/"all_weights.npz",**weights)
np.save(out/"bootstrap.npy",ns["BOOT"])
print("Stored all weights",len(ids))
