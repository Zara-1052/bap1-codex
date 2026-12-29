"""Reconstruct unsaved ages, strength matches and decile labels for independent checking.
From research/R in astra use python -B verification/rna/replay_65g_strength.py
"""
import hashlib
from pathlib import Path
import bioframe as bf
import numpy as np
import pandas as pd
base = Path("/data2/rs_256/workdir/DPA/MeCP2")
out = Path("verification/rna/iterations/gst/original/strength")
out.mkdir(exist_ok=True,parents=True)
inputs = {}
labels = {}
for g in ["ctrl","mut"]:
    prefix = f"MeCP2_{g}_adultvsyoung"
    inputs[g] = pd.read_csv(base/prefix/(prefix+"_normalized_counts.csv"),index_col=0)
    labels[g] = dict(p90=['P90ctrl1','P90ctrl2'] if g=="ctrl" else ["P90_mut1","P90_mut2"],
            sep=[f"adult_{g}{i}" for i in range(1,6)],apr=[f"adult_{g}6"],
            p13=[f"P13_{g}{i}" for i in range(1,6)],p12=[f"P12_{g}{i}" for i in range(1,3)])
def lr(x,a,b,pc=1):
    return np.log2(x[a].mean(1)+pc) - np.log2(x[b].mean(1)+pc)
rows=[]
def digest(g,name,a):
    values=np.asarray(a,dtype="<i4")
    rows.append(dict(genotype=g,measurement=name,n=len(values),total=values.sum(),
                     sha256=hashlib.sha256(values.tobytes()).hexdigest()))
for g,o in [("ctrl","mut"),("mut","ctrl")]:
    x,y = inputs[g],inputs[o]
    e,f = labels[g],labels[o]
    keys=sum(e.values(),[])
    assert list(x.columns[5:])==keys
    filt=x[keys].mean(1)>=10
    digest(g,"all_filter",filt)
    digest(g,"D_filter",x[e["sep"]+e["p13"]].mean(1)>=10)
    digest(g,"P90_filter",x[e["p90"]].mean(1)>=10)
    for pc in [1,.5,5]:
        d=lr(x,e["sep"],e["p13"],pc)
        w=lr(x,e["apr"],e["p12"],pc)
        for name,v in [("D_sign",np.sign(d)),("W_sign",np.sign(w)),
               ("D_gt1",d>1),("D_gt2",d>2),("D_lt1",d< -1),("D_lt2",d< -2)]:
            digest(g,f"{name}_{pc:g}",v)
    z=x.loc[filt].reset_index(drop=True)
    ref=y.rename(columns={"seqnames":"chrom"}).reset_index(drop=True)
    for name,strength in [("p90",z[e["p90"]].mean(1)),("all15",z[keys].mean(1))]:
        digest(g,name,pd.qcut(np.log2(strength+1),10,labels=False)+1)
    other=sum(f.values(),[])
    ref["othergen"]=np.log2(ref[other].mean(1)+1)
    ref["otheryoung"]=np.log2(ref[f["p13"]+f["p12"]].mean(1)+1)
    query=z[["seqnames","start","end"]].rename(columns={"seqnames":"chrom"})
    for label in ["historical","closed"]:
        a=query.copy()
        b=ref[["chrom","start","end","othergen","otheryoung"]].copy()
        if label=="closed":
            a["start"]-=1
            b["start"]-=1
        ov=bf.overlap(a,b,how="left",return_overlap=True,return_index=True,suffixes=("","_o"))
        ov["olen"]=ov.overlap_end-ov.overlap_start
        ov=ov.sort_values("olen",ascending=False).drop_duplicates("index").set_index("index").sort_index()
        digest(g,label+"_other",ov.index_o.fillna(-1)+1)
        digest(g,label+"_bp",ov.olen.fillna(0))
        for field in ["othergen","otheryoung"]:
            s=ov[field+"_o"].dropna().reset_index(drop=True)
            digest(g,label+"_"+field,pd.qcut(s,10,labels=False,duplicates="drop")+1)
        print(g,label,"matched",ov.index_o.notna().sum())
pd.DataFrame(rows).to_csv(out/"keys.tsv",sep="\t",index=False)
