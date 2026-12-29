"""Check 65gs01 heights at every bin start and recover retired exact BigWig summaries.
Run in research/R using astra, python -B verification/rna/replay_65gs_grid.py.
GST_GRID_SLICE can specify a zero-based part as i/n.
"""
import hashlib
import os
from pathlib import Path
import numpy as np
import pandas as pd
import pyBigWig
out = Path("verification/rna/iterations/gst/original/grids")
out.mkdir(parents=True,exist_ok=True)
i, n = map(int, os.getenv("GST_GRID_SLICE","0/1").split("/"))
assert 0 <= i < n
files=pd.read_csv("65_gst_runs/tables/normalization_files.tsv", sep="\t").set_index("name")
inventory=pd.read_csv("65_gst_scale/tables/grid_inventory.tsv",sep="\t").set_index(["name","chrom"])
genes=pd.read_csv("65_gst_scale/tables/bed/genes.bed",sep="\t",header=None)
rows=[]
for label in files.index[i::n]:
    path=files.loc[label,"path"]
    reader=pyBigWig.open(path)
    chromosomes=reader.chroms()
    for chrom in [f"chr{k}" for k in range(1,20)]+["chrX"]:
        L=chromosomes[chrom]
        v=np.zeros(L//50+1,dtype="<f4")
        for a in range(0,L,5000000):
            b=min(a+5000000,L)
            y=reader.values(chrom,a,b,numpy=True)[::50]
            v[a//50:a//50+len(y)]=np.nan_to_num(y,nan=0.0)
        checksum=hashlib.sha256(v.tobytes()).hexdigest()
        wanted=inventory.loc[(label,chrom)]
        diff=float(v.astype(float).sum()-wanted.total)
        rows.append(dict(name=label,chrom=chrom,bins=len(v),difference=diff,sha256=checksum,
                         match=checksum==wanted.height_sha256 and len(v)==wanted.bins))
        if not rows[-1]["match"]:
            print(rows[-1],flush=True)
    # No raw per-gene scores survived. Query the original full-resolution
    # tracks at both endpoints, independently of decoded grid values.
    if label.startswith(("adult_","pooled_")):
        means=[]
        for c,s,e,g,_ in genes.itertuples(index=False):
            left=int(s)
            right=min(int(e),chromosomes[c])
            value=reader.stats(c,left,right,type="sum",exact=True)[0]
            total=0.0 if value is None else value
            last=reader.values(c,right,right+1)[0] if right<chromosomes[c] else np.nan
            restored=total+(0 if np.isnan(last) else last)
            means.append((g,total/(right-left),restored/(min(right+1,chromosomes[c])-left)))
        pd.DataFrame(means,columns=["gene","first","restored"]).to_csv(
                       out/(label+".tsv.gz"),sep="\t",index=False,compression={"method":"gzip","mtime":0})
    reader.close()
    print(label,"verified",sum(row["match"] for row in rows if row["name"]==label),flush=True)
d=pd.DataFrame(rows)
d.to_csv(out/f"heights_{i}.tsv",sep="\t",index=False)
assert d["match"].all()
print("Checked",d.bins.sum(),"heights and",len(d),"vectors")
