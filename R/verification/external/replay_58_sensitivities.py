# From research/R with the astra interpreter. Set STRAND_STAGE to
# products, timing or specificity. Capture only for verification.
from pathlib import Path
import sys, os, hashlib, traceback, gzip
import numpy as np, pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
    MARINER=str(work/"environments/mariner_env"),PY=sys.executable,JOBLIB_MULTIPROCESSING="0")
study=root/"investigations/evoc_strands"
stage=os.environ["STRAND_STAGE"]
dest=Path("verification/external/iterations/58")/stage
dest.mkdir(parents=True,exist_ok=False)
sys.path[:0]=[str(study),str(root/'code/core')]
import verify
sys.path.insert(0,str(study))
import observed
def store(frame,file,**kwargs):
    name=file.name
    target=dest/name
    original=study/"results"/name
    frame.to_parquet(dest/(name.split('.')[0]+'.parquet'),index=False,compression="zstd")
    frame.to_csv(target,sep="\t",index=False,na_rep="NA",**kwargs)
    content=lambda f:gzip.open(f,'rb').read() if f.suffix=='.gz' else f.read_bytes()
    print("Replayed",name,len(frame),"archived text exact",content(original)==content(target))
def signature(ids,reverse):
    return hashlib.sha256(np.column_stack([ids,reverse]).astype('<i4').tobytes()).hexdigest()
def version(name,changes=()):
    path=study/(name+".py")
    print(path,hashlib.sha256(path.read_bytes()).hexdigest())
    body=path.read_text()
    for a,b in changes:
        assert body.count(a)==1,a
        body=body.replace(a,b)
    scope=dict(__name__="audit",__file__=str(path))
    exec(compile(body,str(path),"exec"),scope)
    scope.update(write=store,signature=signature)
    if stage!="specificity":
        scope.update(harmonized=lambda:data)
    return scope
if stage!="specificity":
    data=observed.harmonized()
if stage=="products":
    partition=version("partition")
    partition["run"]()
    weighted=version("weighted",[("sizes.append(dict(**info,effect=label,**diag))","sizes.append(dict(**info,effect=label,**diag))\n                            signed.append(dict(**info,effect=label,sha=signature(idx,sign)))")])
    signed=[]
    weighted["signed"]=signed
    weighted["run"]()
    pd.DataFrame(signed).to_csv(dest/"weighted_sites.tsv",sep="\t",index=False)
elif stage=="timing":
    region=[]
    line=version("line",[("totals.append(dict(**meta,screen=screen,eligible=", "region.append(dict(**meta,screen=screen,sha=signature(idx,sign[idx])))\n                    totals.append(dict(**meta,screen=screen,eligible=")])
    line["region"]=region
    line["run"]()
    pd.DataFrame(region).to_csv(dest/"line_sites.tsv",sep="\t",index=False)
    early=version("earlier/scale_test_initial")
    early["synthetic"]()
    try: early["projected"]()
    except AssertionError:
        (dest/"failure.log").write_text(traceback.format_exc())
        assert "assert t.shape" in (dest/"failure.log").read_text()
    else: raise RuntimeError("Expected wrong sample axis")
    early["flexible"]()
    modified=version("scale_test",[("scales,folds=train(x[trained],rates[:,:,0]-rates[:,:,1],chrom[trained])",
      "scales,folds=train(x[trained],rates[:,:,0]-rates[:,:,1],chrom[trained])\n            for method,sq in scales.items(): grids[screen+'_'+background+'_'+method]=sq")])
    grids={}
    modified["grids"]=grids
    modified["synthetic"]()
    modified["projected"]()
    np.savez(dest/"multipliers.npz",**grids)
elif stage=="specificity":
    spec=version("specificity")
    series=spec["load"]()
    for name in ["slopes","sides","other"]:
        spec["fit"](series,name)
else: raise ValueError(stage)
