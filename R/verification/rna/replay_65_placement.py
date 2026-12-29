"""Recover unrounded verifier positions and every allowed status and width mass.
Astra Python -B from research/R. Only writes to fresh verification directories."""
import sys,os,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
root=Path.cwd()
study=(root.parent/"reviews/final/histone").resolve()
os.environ.update(RESEARCH=str(root.parent),WORK="/data2/codex/work",REPOS="/data2/codex/repos",
    LAB_RS="/data2/rs_256",MARINER="/data2/codex/work/environments/mariner_env",
    MPLCONFIGDIR=str(Path(os.environ["TMPDIR"])/"overlap_mpl"))
sys.path.insert(0,str(study))
sys.path.insert(0,str(root.parent/"reviews/histone_overlap"))
out=root/"verification/rna/iterations/65_placement"/("ranks_v2" if sys.argv[1]=="ranks" else sys.argv[1])
out.mkdir(exist_ok=False)
def digest(array):
    return hashlib.sha256(np.asarray(array,dtype="<f8").tobytes(order="C")).hexdigest()
if sys.argv[1]=="ranks":
    f=study/"verify_placement.py"
    code=f.read_text().replace('HERE = Path(__file__).resolve().parent','HERE = destination')
    code=code.replace('sys.path.insert(0,str(HERE.parents[1]/"histone_overlap"))','')
    code=code.replace('pd.read_table(HERE/"pair_expectations.tsv")','pd.read_table(input_study/"pair_expectations.tsv")')
    assert "__file__" not in code
    ns=dict(__name__="replay",input_study=study,destination=out)
    exec(compile(code,str(f),"exec"),ns)
    replay=ns["draw"]
    rows=[]
    def draw(width,params,rng,repeats,ranks=None):
        x,y=replay(width,params,rng,repeats,ranks=ranks)
        if rng is not None: rows.append(dict(index=len(rows)+1,n=x.size,left=digest(x),right=digest(y)))
        return x,y
    ns["draw"]=draw
    ns["main"]()
    pd.DataFrame(rows).to_csv(out/"position_hashes.tsv",sep="\t",index=False)
elif sys.argv[1]=="mass":
    import placement as p
    src=p.src
    src.test_sampler()
    p.test()
    for tag,mode,base in [("S1G_candidate","fullpeak",src.AGE),("H2AZ","summit",src.RUN/"260818_H2Az_crosswise"),
                          ("H2AZ","fullpeak",src.RUN/"260818_H2Az_crosswise")]:
        d=base/"beds"
        if tag=="H2AZ":d=d/mode
        tables={f.stem:src.clean(src.intervals(f)) for f in sorted(d.glob("*.bed"))}
        for name,q in tables.items():
            key=name.rsplit("_",1)[0]
            space=src.union(src.clean(src.intervals(base/"universes"/("U_"+key+".bed"))))
            inside=p.contained(q,space)
            supported=q.copy()
            supported["inside"]=inside
            w=(q.end-q.start).to_numpy()[inside]
            widths,multiplicity=np.unique(w,return_counts=True)
            sizes=p.starts(space.end-space.start,widths)
            rows=[]
            for other,b in tables.items():
                supported[other]=src.counts(q,b)
                num=p.pair_mass(space,b,widths)
                rows.append(pd.DataFrame(dict(target=other,width=widths,occurrences=multiplicity,starts=sizes,pairs=num)))
            tagname=f"{tag}_{mode}_{name}"
            supported.to_csv(out/(tagname+"_records.tsv.gz"),sep="\t",index=False)
            pd.concat(rows,ignore_index=True).to_csv(out/(tagname+"_mass.tsv.gz"),sep="\t",index=False)
            print(tagname,len(supported),len(w),flush=True)
else:raise ValueError(sys.argv[1])
