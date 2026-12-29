"""Run in research/R with Astra Python -B. Both archived probes are
read-only and take a BigWig path. Their pilot argument lists are gone.
Capture the calculated fields for every primary and validation file.
"""
from pathlib import Path
import contextlib
import csv
import io
import sys
import numpy as np
import pandas as pd

source=Path("../reviews/opus_audit/genotype_sweep_chromatin")
out=Path("verification/rna/iterations/63_probes")
out.mkdir(exist_ok=False)
with (source/"libraries.tsv").open() as f:
    catalog=[x for x in csv.DictReader(f,delimiter="\t") if x["source"]=="bigwig"]
probe=(source/"probe_inspect_bw.py").read_text()
calibrate=(source/"probe_bw_vs_bam.py").read_text()
rows,first=[],[]
for row in catalog:
    path=row["path"]
    sys.argv=["probe",path]
    base={}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(probe,"probe_inspect_bw.py","exec"),base)
    bw=base["bw"]
    levels=base["nz"]
    width=base["w"]
    runs=base["iv"]
    d=dict(file=Path(path).name,n_intervals=len(runs),**bw.header(),min_width=width.min(),median_width=np.median(width),
           max_width=width.max(),distinct=len(levels),levels=",".join(f"{x:.6f}" for x in levels[:8]))
    for x,y,value in runs[:6]: first.append(dict(file=d["file"],start=x,end=y,value=value))
    bw.close()
    measure={}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(calibrate,"probe_bw_vs_bam.py","exec"),measure)
    ratio=measure["ratio"]
    d.update(unit=measure["unit"],absolute_deviation=np.max(np.abs(ratio-np.round(ratio))),
             core=measure["core"],flank=measure["fl"],ratio=measure["core"]/measure["fl"])
    measure["bw"].close()
    rows.append(d)
pd.DataFrame(rows).to_csv(out/"probe.tsv",index=False,sep="\t",float_format="%.17g")
pd.DataFrame(first).to_csv(out/"examples.tsv",index=False,sep="\t",float_format="%.17g")
print(len(rows),"BigWigs",len(first),"example intervals")
