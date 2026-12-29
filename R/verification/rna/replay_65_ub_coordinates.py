"""Astra python -B verification/rna/replay_65_ub_coordinates.py from research/R.
Reapply the source algorithms to the archived BEDs with inclusive starts
converted before mask removal. No historical result is used as an answer.
"""
from pathlib import Path
import os,sys,hashlib
import numpy as np
import pandas as pd
root=Path.cwd()
study=(root.parent/"reviews/final/histone").resolve()
os.environ.update(LAB_RS="/data2/rs_256",REPOS="/data2/codex/repos")
sys.path[:0]=[str(study),str(root.parent/"reviews/histone_overlap")]
import placement as p
import verify_placement as v
src=p.src
raw_intervals=src.intervals
variant=os.environ.get("HISTONE_COORDINATES","adult_full")
assert variant in ("adult_full","ub_reports")
out=root/"verification/rna/iterations/65_placement"/variant
out.mkdir(exist_ok=False)
def assigned(path):
    name=path.stem.removeprefix("U_")
    group=name.split("_")[0]
    x=raw_intervals(path)
    include=(group in {"GenoLate","glK119ub"} and "summit" not in path.parts)
    if variant=="ub_reports":
        include=group in {"Dev","GenoEarly","GenoLate","glK119ub"}
    if include:x["start"]-=1
    return x
src.intervals=assigned
analytic=[]
for tag,mode,base in [("S1G_candidate","fullpeak",src.AGE),("H2AZ","summit",src.RUN/"260818_H2Az_crosswise"),
                      ("H2AZ","fullpeak",src.RUN/"260818_H2Az_crosswise")]:
    d=base/"beds"
    if tag=="H2AZ":d=d/mode
    tables={f.stem:src.clean(assigned(f)) for f in sorted(d.glob("*.bed"))}
    for name,q in tables.items():
        key=name.rsplit("_",1)[0]
        space=src.union(src.clean(assigned(base/"universes"/("U_"+key+".bed"))))
        inside=p.contained(q,space)
        supported=q.copy()
        supported["inside"]=inside
        width=(q.end-q.start).to_numpy()
        widths,multiplicity=np.unique(width[inside],return_counts=True)
        sizes=p.starts(space.end-space.start,widths)
        rows=[]
        for other,b in tables.items():
            counts=src.counts(q,b)
            supported[other]=counts
            num=p.pair_mass(space,b,widths)
            rows.append(pd.DataFrame(dict(target=other,width=widths,occurrences=multiplicity,starts=sizes,pairs=num)))
            prefix=src.empirical_mean(space,b,width,False)
            analytic.append(dict(study=tag,geometry=mode,query=name,target=other,n=int(inside.sum()),archived_n=len(q),
                archived_hits=counts.sum(),hit_peaks=(counts[inside]>0).sum(),pairs=counts[inside].sum(),
                legal_expected=(num*multiplicity/sizes).sum(),prefix_expected=prefix[inside].sum(),
                duplicate_prefix_mean=prefix.sum()))
        tagname=f"{tag}_{mode}_{name}"
        supported.to_csv(out/(tagname+"_records.tsv.gz"),sep="\t",index=False)
        pd.concat(rows,ignore_index=True).to_csv(out/(tagname+"_mass.tsv.gz"),sep="\t",index=False)
        print(tagname,len(supported),inside.sum(),flush=True)
pd.DataFrame(analytic).to_csv(out/"pair_expectations.tsv",sep="\t",index=False)

# Generate the complete rank sequence and individual null counts. Override
# only the verification output directory and the BED reader in memory.
v.HERE=out
v.src.intervals=assigned
draw=v.draw
hashes=[]
def digest(x):
    return hashlib.sha256(np.asarray(x,dtype="<f8").tobytes(order="C")).hexdigest()
def trace(width,params,rng,repeats,ranks=None):
    x,y=draw(width,params,rng,repeats,ranks=ranks)
    if rng is not None: hashes.append(dict(index=len(hashes)+1,n=x.size,left=digest(x),right=digest(y)))
    return x,y
v.draw=trace
v.main()
pd.DataFrame(hashes).to_csv(out/"position_hashes.tsv",sep="\t",index=False)
