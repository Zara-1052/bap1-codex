"""Recover unsaved GST overlap labels, the original failed operation and BH families.
From research/R use the astra environment, python -B verification/rna/replay_65g_pairs.py
"""
from pathlib import Path
import runpy
import numpy as np
import pandas as pd
import bioframe as bf
from scipy.stats import false_discovery_control
from statsmodels.stats.multitest import multipletests
out = Path("verification/rna/iterations/gst/original/pairs")
out.mkdir(exist_ok=True,parents=True)
source = Path("../reviews/opus_audit/gst_runs/code")
readers = runpy.run_path(str(source / "compare_runs.py"))
f, a = (readers["load"](readers[tag.upper()],tag) for tag in ["feb","aug"])
all_chrom = pd.read_csv(readers["FEB"],sep="\t",usecols=["seqnames","start","end"])
# Replay the single sequential pandas assignment in consensus_check.py.
statement = next(s.strip() for s in (source/"consensus_check.py").read_text().splitlines() if "feb_c = " in s)
assert statement == "feb_c = feb.rename(columns={'seqnames': 'chrom'}).assign(start=lambda x: (x.start + x.end) // 2 - 1, end=lambda x: (x.start + x.end) // 2)"
feb_c = all_chrom.rename(columns={'seqnames': 'chrom'}).assign(start=lambda x: (x.start + x.end) // 2 - 1, end=lambda x: (x.start + x.end) // 2)
feb_c.to_csv(out/"centers.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
print(statement,len(feb_c))
f=f[f.chrom.isin(readers["AUTO"])]
a=a[a.chrom.isin(readers["AUTO"])]
ov=bf.overlap(f,a,how='inner',suffixes=('','_a'))
ov["olen"]=np.minimum(ov.end,ov.end_a)-np.maximum(ov.start,ov.start_a)
try:
    ov.sort_values('olen',ascending=False).drop_duplicates('feb_id_')
    raise AssertionError("Historical failure unexpectedly succeeded")
except KeyError as err:
    assert "feb_id_" in str(err)
    print("Historical stop",repr(err))
p=all_chrom.assign(p=pd.read_csv(readers["FEB"],sep="\t",usecols=["p.value"])["p.value"]).p
for test in ["closed","direct","padded"]:
    if test!="closed":
        aa=a.assign(start=a.start+1,end=a.end)
        if test=="padded":
            aa=aa.assign(start=aa.start-1,end=aa.end+1)
        ov=bf.overlap(f.assign(start=f.start+1),aa,how='inner',suffixes=('','_a'))
        ov["olen"]=np.minimum(ov.end,ov.end_a)-np.maximum(ov.start,ov.start_a)
    index=ov.feb_id.unique()
    values=p.iloc[index].to_numpy()
    q=false_discovery_control(values,method="bh") if test=="closed" else multipletests(values,method="fdr_bh")[1]
    records=ov[["feb_id","aug_id_a","olen"]].rename(columns={"aug_id_a":"aug_id","olen":"bp"}).copy()
    records["first"]=~records.feb_id.duplicated()
    records["q"]=records.feb_id.map(dict(zip(index,q)))
    records.to_csv(out/f"{test}.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    print(test,len(ov),len(index))
