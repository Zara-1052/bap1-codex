"""Astra Python -B verification/rna/replay_65_overlap.py bounds|controls|sparse.
Capture original intermediate tables that were not retained, in a new destination.
All replay input paths are absolute. No working-directory output in the source tree."""
import os,sys
from pathlib import Path
import pandas as pd
import numpy as np
root=Path.cwd()
study=(root.parent/"reviews/histone_overlap").resolve()
os.environ.update(RESEARCH=str(root.parent),WORK="/data2/codex/work",REPOS="/data2/codex/repos",
                  LAB_RS="/data2/rs_256",MARINER="/data2/codex/work/environments/mariner_env",
                  MPLCONFIGDIR=str(Path(os.environ["TMPDIR"])/"overlap_mpl"))
sys.path.insert(0,str(study))
import source_check as src
import fixed
case=sys.argv[1]
out=Path("verification/rna/iterations/65_overlap")/case
out.mkdir(parents=True,exist_ok=False)
def table(d,k):
    d.to_csv(out/f"{k}.tsv.gz",sep="\t",index=False)
if case=="bounds":
    table(pd.DataFrame(fixed.boot,columns=src.AUTO),"bootstrap")
    for key in fixed.inputs:
        x=fixed.input_table(key)
        table(x,key)
        for mode in ("cap","full","summit","legacy_full","legacy_cap"):
            table(fixed.geometry(x,mode),key+"_"+mode)
    for series,keys in fixed.queries.items():
        primary="cap" if series=="adult" else "full"
        for mode in sorted(set([primary,"full","summit"])):
            frames={key:fixed.geometry(fixed.input_table(key),mode) for key in keys}
            for one,two in fixed.itertools.combinations(keys,2):
                a,b=frames[one],frames[two]
                first,second=fixed.links(a,b)
                for left,right,x,y,ii,jj in ((one,two,a,b,first,second),(two,one,b,a,second,first)):
                    flags={k:src.counts(x,y[y.label.eq(k)]) for k in ("up","dn","other")}
                    match=np.full(len(x),-1)
                    match[ii]=jj
                    d=x[src.POS+["row","label","Fold","FDR"]].assign(**flags)
                    d["partner_row"]=y.row.reindex(match).to_numpy()
                    # Width bins are chosen within each retained population.
                    ac=src.counts(x,src.intervals(fixed.CONS/"Epi/K27ac_ctrl.bed"))>0 if left=="Dev" else None
                    me=src.counts(x,src.intervals(fixed.CONS/"Epi/K27me3_ctrl.bed"))>0 if left=="Dev" else None
                    elig={"all":np.arange(len(x)),"target":np.where(sum(flags.values())>0)[0],"reciprocal":ii}
                    if mode==primary and left=="Dev":
                        d["context"]=np.select([ac&~me,me&~ac,ac&me],["ac_only","me3_only","both"],default="neither")
                        for group in ("ac_only","me3_only","neither","both"):
                            elig[group]=np.flatnonzero(d.context==group)
                            elig[group+"_recip"]=np.intersect1d(elig[group],ii)
                    for pop,index in elig.items():
                        if pop=="target" and mode!=primary:continue
                        g=x.iloc[index]
                        w=g.end-g.start
                        d.loc[index,pop+"_bin"]=w.groupby(g.chrom).transform(
                             lambda z:pd.qcut(z,q=10,labels=False,duplicates="drop") if z.nunique()>1 else 0)
                    table(d,"_".join((series,mode,left,right)))
            print(series,mode,"saved",flush=True)
elif case=="controls":
    import controls,control_link
    def hook(func):
        def read(path):
            z=func(path)
            stem=Path(path).stem
            if isinstance(z,tuple):
                v=z[0]
            else:v=z
            suffix="full" if "/masking/" in str(path) else "lab"
            np.save(out/f"{stem}_{suffix}.npy",v)
            print(stem,suffix,len(v),flush=True)
            return z
        return read
    controls.from_bam=hook(controls.from_bam)
    controls.from_public=hook(controls.from_public)
    captured=[]
    original=control_link.profile
    def profile(features,fragments):
        result=original(features,fragments)
        captured.append(pd.DataFrame(dict(i=len(captured)+1,row=features.row,counts=result)))
        return result
    control_link.profile=profile
    controls.main(out/"measurements")
    control_link.main(out/"measurements")
    table(pd.concat(captured,ignore_index=True),"raw_profile")
elif case=="sparse":
    for name,source in [("first","first_attempt/fixed.py.txt"),("broad","sparse_test/fixed.py.txt"),
                        ("before","sparse_test/fixed_before_sparse_mask.py.txt")]:
        text=(study/source).read_text()
        text=text.replace("        d=pd.DataFrame(data)","        d=pd.DataFrame(data)\n        record(d,name)")
        def record(d,label):
            table(d,name+"_"+label)
        env=dict(__name__="captured",record=record)
        exec(compile(text,str(study/source),"exec"),env)
        try:env["evaluate"](out/name)
        except AssertionError as err:
            expected={"first":"context","broad":"effects"}
            assert name in expected and str(err)==expected[name]
            print("Original stopped at",err,flush=True)
        else:assert name=="before"
else:raise ValueError(case)
print("Saved original data for",case)
