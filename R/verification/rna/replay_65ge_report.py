"""Astra python -B verification/rna/replay_65ge_report.py from research/R.
Recover the individual deletion estimates from verification/report_tables.py."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
root=Path.cwd()
source=root.parent/"verification/report_tables.py"
out=root/"verification/rna/iterations/gst"/os.environ.get("GST_REPORT_CAPTURE","report")
out.mkdir(exist_ok=False,parents=True)
code=source.read_text()
odds=[]
raw=[]
def capture(group,omit,cells):
    tag=["K119ub_Up","K119ub_Up","K119ub_Down","K119ub_Down","local_GST"][group]
    mark=["mc","modc","mc","modc","joint"][group]
    a,n,b,m=cells
    odds.append(dict(dataset=tag,mark=mark,omit=omit,agree=a,n=n,ref_agree=b,ref_n=m,OR=a*(m-b)/(b*(n-a))))
def exposure(count,omit,z):
    data=z.copy().reset_index()
    data["pairs"]=count
    data["omitted"]=omit
    data["amount"]/=data.weight
    data["exposure"]/=data.weight
    data=data.rename(columns={"weight":"mass"})
    raw.append(data)
old="        a, n, b, m = cells(group[keep], hit[keep])"
assert code.count(old)==1
code=code.replace(old,old+'\n        capture(len(saved)//20, (["none"]+CHROMS)[len(saved)%20],(a,n,b,m))')
old='            m = z[["amount", "exposure"]]'
assert code.count(old)==1
code=code.replace(old,"            exposure(pairs,omit,z)\n"+old)
scope=dict(__file__=str(source),__name__="replay",saved=odds,capture=capture,exposure=exposure)
exec(compile(code,str(source),"exec"),scope)
scope["corrected_dna"]()
scope["raw_exposure"]()
assert len(odds)==100 and len(raw)==40
pd.DataFrame(odds).to_csv(out/"odds.tsv",sep="\t",index=False)
pd.concat(raw,ignore_index=True).to_csv(out/"assignments.tsv",sep="\t",index=False)
print("All 100 odds and 640 weighted assignments captured")
