"""Archive comparison only. Retrieve original selection keys and unrounded
sufficient statistics absent from the exported direction tables.
Run from research/R with the astra Python interpreter and DIRECTION_STAGE.
"""
from pathlib import Path
import hashlib, sys, os, gzip, inspect, io, importlib
import numpy as np
import pandas as pd

root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(WORK=str(work),RESEARCH=str(root),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                  MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
study=root/"investigations/direction"
stage=os.environ["DIRECTION_STAGE"]
out=Path("verification/external/iterations/56")/os.getenv("DIRECTION_TARGET",stage)
assert out.parent==Path("verification/external/iterations/56")
out.mkdir(parents=True,exist_ok=False)
sys.path[:0]=[str(study),str(root/"code/core")]
import paired
sys.path.insert(0,str(study))
import same_sites,channels
from common import write as old_write
def save(frame,path,**kwargs):
    assert path.parent==study/"results"
    file=out/path.name
    old_write(frame,file,**kwargs)
    def contents(p):
        return gzip.decompress(p.read_bytes()) if p.suffix==".gz" else p.read_bytes()
    before,after=contents(path),contents(file)
    print("equal text",file.name,before==after,len(frame),flush=True)
    if before!=after:
        assert sorted(before.splitlines())==sorted(after.splitlines()),file
        print("only the order of printed rows differs",path.name)
    frame.to_parquet(out/(file.name.split(".")[0]+".parquet"),index=False)
ids=[]
def capture(label,*arrays):
    m=np.column_stack(arrays).astype("<i4")
    ids.append(dict(**label,n=len(m),sha=hashlib.sha256(m.tobytes()).hexdigest()))
def altered(fn,selection,replacement):
    code=inspect.getsource(fn)
    assert code.count(selection)==1,selection
    env=dict(fn.__globals__,capture=capture)
    exec(compile(code,"check_"+fn.__name__+".py","exec"),env)
    return env[fn.__name__]
for module in (paired,same_sites,channels):
    assert Path(module.__file__).resolve().parent==study
    module.write=save
    print(module.__file__,hashlib.sha256(Path(module.__file__).read_bytes()).hexdigest())
if stage.startswith("paired_"):
    name=stage.split("_")[1]
    assert name in ("WGBS","TAB","pilot","nano")
    paired.evaluate=altered(paired.evaluate,"yield from stats(tag,",
       "capture(tag,ids[test],loss[test],side[test],k[test],q[test,8:11])\n                yield from stats(tag,")
    paired.run(name)
elif stage.startswith("same_"):
    name=stage.split("_")[1]
    assert name in ("WGBS","TAB","Li39")
    d=same_sites.data(fields=["chrom","pos","masks","depth","he","grid","exact","code","shift","nano_main"],
                   stages=[name] if name!="Li39" else [])
    values,ok=same_sites.measure(d,name)
    accumulate=altered(same_sites.accumulate,"j=chrom[take]-1",
           "capture(dict(cohort=mode,coverage=spec,class_name=how,group=name,screen=split),idx[take],flip[take])\n                j=chrom[take]-1")
    table=accumulate(d,values,ok,name)
    save(table,study/"results"/("same_"+name+"_sums.tsv.gz"),float_format="%.13g")
    same_sites.summarize(table,name)
elif stage=="channels":
    channels.collapse=altered(channels.collapse,"n=np.bincount(c,minlength=19)",
       "capture(dict(support=support,class_name=key,group=group,screen=split),ix[g],flip[g])\n                    n=np.bincount(c,minlength=19)")
    channels.main()
else:
    raise ValueError(stage)
pd.DataFrame(ids).to_csv(out/"sites.tsv",index=False,sep="\t")
print(len(ids),"membership hashes")
print(stage,"verified against release")
