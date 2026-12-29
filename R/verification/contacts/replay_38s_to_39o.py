"""Save otherwise transient comparison values from the three read-only programs.
All inputs remain in the original tree and every saved probe goes to this
verification folder. No source file is imported with a write entry point.
Run with the original astra interpreter from research/R.
"""
from pathlib import Path
from types import ModuleType
import hashlib
import os
import sys
import numpy as np
import pandas as pd
from scipy import __version__ as scipy_version
from sklearn import __version__ as sklearn_version

print(sys.version,np.__version__,pd.__version__,scipy_version,sklearn_version,flush=True)
project=Path.cwd()
source=project.parent/"synthesis/code"
out=project/"verification/contacts/38_synthesis"
out.mkdir(exist_ok=False)
def program(name, probes):
    path=source/name
    print(path,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    code=path.read_text()
    for line,addition in probes.items():
        assert code.count(line)==1,line
        code=code.replace(line,line+"\n"+addition)
    unit=ModuleType(path.stem)
    unit.__file__=str(path)
    unit.__dict__.update(PROBE=probe)
    exec(compile(code,str(path),"exec"),unit.__dict__)
    return unit

# Preserve spectra, omitted values and held-out inputs before aggregation.
def tab(name,data):
    pd.DataFrame(data).to_csv(out/(name+".tsv"),sep="\t",index=False)
def probe(tag, **data):
    if tag=="arm":
        row=data["row"]
        label="age_"+row["stage"] if "stage" in row else row["metric"]
        arm=row["where"] if "where" in row else row["arm"]
        arm_omits.append(dict(arm=arm,label=label,**{"omit"+str(j):v for j,v in enumerate(data["series"])}))
    elif tag=="cov":
        cov_omits.append(dict(mark=data["name"],**{"omit"+str(j):v for j,v in enumerate(data["values"])}))
    elif tag=="local":
        frame=data["values"].copy()
        frame["mark"]=data["mark"]
        frame["side"]=data["side"]
        local.append(frame.reset_index())
    elif tag=="ranks":
        ranks.append(dict(group=data["key"],target=data["k"],rho_same=data["r1"],
                          rho_other=data["r2"],closer=data["win"]))
    elif tag=="set":
        membership[data["key"]]=data["take"]
    elif tag=="training":
        for j,term in enumerate(data["names"]):
            modelterms.append(dict(level=data["level"],test=data["test"],chrom=data["ch"],term=term,
                              center=data["scaler"].mean_[j],scale=data["scaler"].scale_[j],
                              **dict(zip(["T1","T2","F1","F2"],data["fit"].coef_[:,j]))))
    elif tag=="prediction":
        scale=data["level"]
        for j,term in enumerate(["T1","T2","F1","F2"]):
            predicted[scale][data["test"]+"_"+term]=data["y"][:,j]
    elif tag=="mutant":
        mutant.append(dict(cutoff=data["cutoff"],target=data["key"],
                  **{"omit"+str(j):x for j,x in enumerate(data["values"])}))
    elif tag=="chem":
        for j,measure in enumerate(data["names"]):
            chemistry.append(dict(comparison=data["name"],ranking=data["lab"],group=data["group"],
                             measure=measure,**{"omit"+str(i):v for i,v in enumerate(data["values"][:,j])}))
    else:
        raise ValueError(tag)

arm_omits,cov_omits,local,ranks,modelterms,mutant,chemistry=[],[],[],[],[],[],[]
membership={}
predicted={"between":{},"within":{}}
v=program("verify.py",{
    "        near(signed_interval(series),row[lab])":
    "        PROBE('arm',row=row,series=series)",
    "        near(signed_interval(np.array(measures)),fig.loc[name,['mean','lo','hi']])":
    "        PROBE('cov',name=name,values=measures)",
    "            acc.append(y.mean(axis=1))":
    "            PROBE('local',mark=name,side=arm,values=y)",
    "        ix=p[:,take].T":
    "        PROBE('set',key=key,take=take)",
    "            actual[k]=r1-r2":
    "            PROBE('ranks',key=key,k=k,r1=r1,r2=r2,win=win)",
    "            a=a[:,a.std(0)>1e-8]":
    "            keep=np.asarray(terms[test].split(','))[data[terms[test].split(',')].to_numpy(float).std(0)>1e-8]",
    "                out[~train]=fit.predict(st.transform(a[~train]))":
    "                PROBE('training',level=scale,test=test,ch=h,names=keep,scaler=st,fit=fit)",
    "            scores[test]=score":
    "            PROBE('prediction',level=scale,test=test,y=out)",
})
v.average_windows()
tab("arms",arm_omits)
grid=v.read(v.G/"grid.parquet")
changes=v.shares(grid)
x=v.grid_check(grid,changes)
tab("covariance",cov_omits)
pd.concat(local).to_parquet(out/"extremes.parquet",index=False)
v.compare_triplets(grid,changes)
tab("control_ranks",ranks)
pd.DataFrame(membership).to_parquet(out/"control_sets.parquet",index=False)
v.scale_model(x)
tab("training",modelterms)
for label,d in predicted.items():
    df=pd.DataFrame(d)
    df["gene"]=x.gene if label=="within" else np.sort(x.gene.unique())
    if label=="within": df["start"]=x.start
    df.to_parquet(out/(label+".parquet"),index=False)
sys.modules["verify"]=v
m=program("verify_mutant.py",{
    "            omits.append(arr)":
    "            PROBE('mutant',cutoff=cutoff,key=key,values=arr)"
})
m.main()
tab("mutant",mutant)
k=program("verify_chemistry.py",{
    "        counts.append(len(exp))":
    "        PROBE('chem',name=name,lab=lab,group=g,names=vars_,values=p)",
})
# The independent R raw pilot readback is separate from this portable
# reproduction of the chemistry test on its supplied site table.
k.main(False)
tab("chemistry",chemistry)
for path in sorted(out.iterdir()):
    print(hashlib.sha256(path.read_bytes()).hexdigest(),path,flush=True)
