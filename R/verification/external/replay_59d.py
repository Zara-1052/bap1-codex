"""Recover the missing chromosome products and unrounded sufficient statistics.
Run with the astra interpreter, -B, from research/R. D59_STAGE can be extract,
measure, balance or conditional. Use a fresh D59_RUN for the extraction and
only new stage names for all subsequent comparisons. No raw-read transfers.
"""
from pathlib import Path
import os, sys, inspect, gzip, hashlib, importlib
import numpy as np
import pandas as pd

root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                  MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
folder=root/"investigations/cerebellar_dnmt"
target=Path("verification/external/iterations/59d")/os.getenv("D59_RUN","recovery")
assert target.parent==Path("verification/external/iterations/59d")
stage=os.environ["D59_STAGE"]
assert stage in ("extract","measure","balance","conditional")
if stage=="extract": target.mkdir(parents=True,exist_ok=False)
products=target/"chromosomes"
if stage=="extract": products.mkdir(exist_ok=False)
assert products.exists()
comparison=target/os.getenv("D59_COMPARE",stage)
assert comparison.parent==target
comparison.mkdir(exist_ok=False)
sys.path[:0]=[str(folder),str(root/"code/core")]
import study
from common import write
def contents(path):
    return gzip.decompress(path.read_bytes()) if path.suffix==".gz" else path.read_bytes()
def preserve(frame,path,**kw):
    assert path.parent==target
    write(frame,path,**kw)
    frame.to_parquet(comparison/(path.name.split(".")[0]+".parquet"),index=False)
    published=folder/"results"/path.name
    eq=contents(path)==contents(published)
    print(path.name,"equal original after decompression",eq,len(frame),flush=True)
    if not eq: assert sorted(contents(path).splitlines())==sorted(contents(published).splitlines())
study.SCRATCH=products
study.OUT=target
study.write=preserve
m=importlib.import_module(stage)
assert Path(m.__file__).resolve().parent==folder and m.OUT==target
print(stage,study.hash_file(Path(m.__file__)),flush=True)
observed=[]
def capture(tags,*cols):
    data=np.column_stack(cols).astype("<i4")
    observed.append(dict(**tags,n=len(data),sha=hashlib.sha256(data.tobytes()).hexdigest()))
def instrument(fn,edits,**kw):
    code=inspect.getsource(fn)
    env=dict(fn.__globals__,capture=capture,**kw)
    for old,new in edits:
        assert code.count(old)==1,old
        code=code.replace(old,new)
    exec(compile(code,"observation_"+fn.__name__+".py","exec"),env)
    return env[fn.__name__]
if stage=="extract":
    m.main()
elif stage=="measure":
    # Nothing was saved for the individual site and window comparisons.
    # Retain their ordered positions, masks and assignment matrices.
    m.selections=instrument(m.selections,[
       ("dict(tags=d['tags'][idx],gap=v[k]-u[j])",
        "dict(pos=d['pos'][idx],tags=d['tags'][idx],gap=v[k]-u[j])")])
    records=[]
    def store(stats):
        keys=[]
        for (mode,group,sample,screen),cells in stats.items():
            assert len(cells)==19
            keys.append(dict(mode=mode,group=group,sample=sample,screen=screen))
            records.append(np.stack(cells))
        pd.DataFrame(keys).to_csv(comparison/"order.tsv",sep="\t",index=False)
        np.savez_compressed(comparison/"measurements.npz",values=np.stack(records))
        m.report(stats)
    inspect_run=instrument(m.main,[
       ("packet_all=None","capture(dict(chrom=chrom,mode=mode,sample=sample),q['pos'],q['tags'],q.get('n',q['pos']*0))\n            packet_all=None"),
       ("report(stats)","store(stats)")],store=store)
    inspect_run()
elif stage=="balance":
    measured=instrument(m.collect,[
       ("assert cell.min()>=0","capture(dict(chrom=c,sample=LIBS[j],kind='level'),np.flatnonzero(keep),cell)\n            assert cell.min()>=0"),
       ("raw=obs[locus,face]","capture(dict(chrom=c,sample=LIBS[j],kind='motif'),np.flatnonzero(keep)[locus],face,observed)\n            raw=obs[locus,face]")])
    def collect(comp):
        stats=measured(comp)
        for kind in ["level","motif"]:
            rows=[key for key in stats if key[0]==kind]
            pd.DataFrame(rows,columns=["kind","group","screen","j"]).to_csv(comparison/(kind+".tsv"),sep="\t",index=False)
            np.savez_compressed(comparison/(kind+".npz"),values=np.stack([np.stack(stats[k]) for k in rows]))
        return stats
    m.collect=collect
    m.main()
elif stage=="conditional":
    m.main=instrument(m.main,[("a,b=d['g'][use,j,:,0].T",
       "capture(dict(chrom=chrom,sample=sample,group=group,screen=screen),np.flatnonzero(use),d['code'][use],d['g'][use,j,:,0])\n                a,b=d['g'][use,j,:,0].T")])
    m.main()
if observed:
    pd.DataFrame(observed).to_csv(comparison/"sites.tsv",sep="\t",index=False)
    print(len(observed),"membership hashes")
print(stage,"verified against release")
