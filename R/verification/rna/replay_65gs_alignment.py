"""Recover missing original membership, strata and draw order on checked counts.
Run from research/R using python -B verification/rna/replay_65gs_alignment.py in astra.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
out=Path("verification/rna/iterations/gst/original/windows")
home=Path("../reviews/opus_audit/gst_scale")
C=pd.read_csv(out/"counts.tsv.gz",sep="\t").set_index("row")
lib=pd.read_csv(home/"results/lib_table.tsv",
                sep="\t",dtype={"batch":str})
lib["grp"]=lib.stage+"_"+lib.batch
assert list(C.columns)==list(lib.track)
ann=pd.read_csv("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt",
    sep="\t",quoting=3,usecols=["seqnames","Conc_ctrl","Fold","FDR"]).loc[C.index]
TOT={}
for line in (home/"verify/logs/v_wincov.log").read_text().splitlines():
    if "total_q30_aut_reads=" not in line:
        continue
    stamp,label,n,number=line.split()
    TOT[label]=int(number.split("=")[1])
source=(home/"verify/code/v_heldout.py").read_text()
first=source.index("# --- set A:")
last=source.index("allw = C.sum(0)")
snippet=source[first:last]
assert all(key not in snippet for key in ["to_csv","to_parquet","write(","exec(","open(","subprocess","system("])
probe="    return m\n"
assert snippet.count(probe)==1
snippet=snippet.replace(probe,"    collected.append((q,pick))\n"+probe)
collected=[]
exec(snippet)
assert len(collected)==4
v=pd.DataFrame(dict(row=C.index,eligible=elig.values,delta=d_.values,p=p_,q=pe.values,
                   A_ns=nsA.values,B_ns=lab_ns.values))
for label,x in sets.items(): v[label]=x.values
draws=[]
for label,(q,order) in zip("ABCD",collected):
    v[label+"_bin"]=q.reindex(C.index).values+1
    draws.extend((label,k,int(i)) for k,i in enumerate(order,start=1))
v.to_csv(out/"selection.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
pd.DataFrame(draws,columns=["set","order","peak_id"]).to_csv(out/"draws.tsv",sep="\t",index=False)
print("Recovered",len(v),"entries and",len(draws),"matched windows")
