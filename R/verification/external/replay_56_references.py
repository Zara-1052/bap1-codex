"""Recover unprinted selections, full precision and random assignments.
Use DIRECTION_STAGE=flank_basis, atlas_linear, mature, check_gain or cortical.
A fresh DIRECTION_TARGET names each attempt. The R analysis never reads
these audit outputs. All reference inputs are opened read-only.
"""
from pathlib import Path
import os, sys, importlib, gzip, inspect, hashlib
import numpy as np
import pandas as pd
record=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(WORK=str(work),RESEARCH=str(record),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                  MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
stage=os.environ["DIRECTION_STAGE"]
assert stage in ("flank_basis","atlas_linear","mature","check_gain","cortical")
directory=record/"investigations/direction"
output=Path("verification/external/iterations/56")/os.getenv("DIRECTION_TARGET",stage)
assert output.parent==Path("verification/external/iterations/56")
output.mkdir(parents=True,exist_ok=False)
sys.path[:0]=[str(directory),str(record/"code/core")]
import paired
from common import write
sys.path.insert(0,str(directory))
m=importlib.import_module(stage)
print(m.__file__,hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest())
assert directory in Path(m.__file__).resolve().parents
def save(frame,path,**kwargs):
    assert path.parent==directory/"results"
    new=output/path.name
    write(frame,new,**kwargs)
    def body(f):
        return gzip.decompress(f.read_bytes()) if f.suffix==".gz" else f.read_bytes()
    same=body(new)==body(path)
    print("equal text",path.name,same,len(frame),flush=True)
    frame.to_parquet(output/(path.name.split(".")[0]+".parquet"),index=False)
    if not same:
        assert sorted(body(new).splitlines())==sorted(body(path).splitlines())
def store(path,arrays):
    assert path.name=="flank_basis_jackknife.npz"
    with np.load(path) as z:
        for name,value in arrays.items():
            np.testing.assert_array_equal(value,z[name])
    return "verified original arrays"
rows=[]
def capture(label,*arrays):
    data=np.column_stack(arrays).astype("<i4")
    rows.append(dict(**label,size=len(data),sha=hashlib.sha256(data.tobytes()).hexdigest()))
def edited(fn,changes):
    code=inspect.getsource(fn)
    for old,new in changes:
        assert code.count(old)==1,old
        code=code.replace(old,new)
    env=dict(fn.__globals__,capture=capture)
    exec(compile(code,"replay_"+fn.__name__+".py","exec"),env)
    return env[fn.__name__]
m.write=save
m.store=store
if stage=="flank_basis":
    m.screen=edited(m.screen,[("frame=accumulate(d['code']",
      "capture(dict(dataset=stage,depth=coverage,group=group,split=split,sample=name),loc,d['code'][loc])\n                    frame=accumulate(d['code']")])
    m.main()
elif stage=="atlas_linear":
    m.measurements=edited(m.measurements,[("if support.sum()<100:",
          "capture(base,np.flatnonzero(support))\n                if support.sum()<100:")])
    m.main()
elif stage=="mature":
    m.reduce=edited(m.reduce,[("n=f.sum();size.append(n)",
          "capture(dict(**tags,split=s,arm=group),np.flatnonzero(f),count[f],dyads[f],wt[f])\n                n=f.sum();size.append(n)"),
          ("for tags,cells,ok,x,count,dyads,wt,panels in settings:",
           "capture(dict(half='draws'),resamples)\n    for tags,cells,ok,x,count,dyads,wt,panels in settings:")])
    m.main()
elif stage=="check_gain":
    m.t_critical=m.t.ppf(.975,18)
    m.alternate=edited(m.alternate,[("t=panel(mask)",
       "capture(dict(mode=label,group='input',screen=s),np.flatnonzero(mask),rows[mask])\n            t=panel(mask)"),
       ("section=v[selection]","section=v[selection]\n                capture(dict(mode=label,group=group,screen=s),section.index,section.n)")])
    m.main()
elif stage=="cortical":
    # Skip run() and all receipt and output writes. Compare each of
    # the fresh moment arrays to the archived one before retrieving
    # the memberships and signs that are absent from the archive.
    m.inputs()
    collect=edited(m.collect,[("a=np.column_stack([design,delta])",
       "capture(dict(**meta,mode='fit'),use,sub[use],g[use])\n                    a=np.column_stack([design,delta])"),
        ("sign=direction[j]<0",
       "sign=direction[j]<0\n                        capture(dict(**meta,mode=which),use[j],direction[j])")])
    frames=m.pop.regions()
    for c in m.AUTO:
        a,z,b=collect(c,frames)
        with np.load(m.OUTPUT/(c+".npz")) as ref:
            np.testing.assert_array_equal(z,ref["gram"])
        print(c,len(z),"chromosome matrices identical",flush=True)
if rows:
    pd.DataFrame(rows).to_csv(output/"sites.tsv",index=False,sep="\t")
    print(len(rows),"membership hashes")
print(stage,"verified against release")
