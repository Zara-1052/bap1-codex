"""Query pyBigWig exact sums after extending each gene by the final GTF base.
From research/R in astra run python -B verification/rna/replay_65gs_restored.py.
The native reader rounds each height-width product in single precision. A separate
one-base summand can differ from including that base in the previous run.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import pyBigWig
out=Path("verification/rna/iterations/gst/original/grids")
files=pd.read_csv("65_gst_runs/tables/normalization_files.tsv",sep="\t").set_index("name")
genes=pd.read_csv("65_gst_scale/tables/scale_genes.tsv",sep="\t")
assert (genes.restored_end==genes.b+1).all()
mean={}
for label in files.index:
    if not label.startswith(("pooled_","adult_")):
        continue
    bw=pyBigWig.open(files.loc[label,"path"])
    values=[]
    for chrom,a,b in genes[["chrom","a","restored_end"]].itertuples(index=False):
        y=bw.stats(chrom,a,b,type="sum",exact=True)[0]
        values.append((y or 0)/(b-a))
    mean[label]=values
    bw.close()
    print(label,len(values),max(values),flush=True)
d=pd.DataFrame(mean)
d.insert(0,"gene",genes.gene)
d.to_csv(out/"native_extended.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
