"""Recover site assignments and unrounded statistics missing from the EM review.
From research/R set EM_STAGE to a name below and use astra Python -B.
The original modules are read into memory with destinations redirected.
"""
import hashlib, importlib, os, sys, inspect, gzip
from pathlib import Path
import numpy as np
import pandas as pd

record=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(record),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                  MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
review=record/"reviews/em_alternatives"
sys.path[:0]=[str(review),str(record/"investigations/em_strands"),str(record/"code/core")]
import study
sys.path.insert(0,str(review))
stage=os.environ["EM_STAGE"]
assert stage in ("local","order","ordered_changes","sparse","sparse_initial","controls","latent","links","recovery","audit")
out=Path("verification/external/iterations/57x")/os.getenv("EM_TARGET",stage)
assert out.parent==Path("verification/external/iterations/57x")
out.mkdir(parents=True,exist_ok=False)
study.OUT=out
source_read=study.read
write=study.write
def look_up(file,**kwargs):
    if file.parent==out:
        file=review/"results"/file.name
    return source_read(file,**kwargs)
def text_file(file):
    return gzip.decompress(file.read_bytes()) if file.suffix==".gz" else file.read_bytes()
def compare(frame,file,**kwargs):
    assert file.parent==out
    write(frame,file,**kwargs)
    frame.to_parquet(out/(file.name.split(".")[0]+".parquet"),index=False)
    assert text_file(file)==text_file(review/"results"/file.name),file
    print("agrees with release",file.name,len(frame),flush=True)
study.write=compare
study.read=look_up
m=importlib.import_module(stage)
assert Path(m.__file__).resolve()==review/(stage+".py")
m.OUT=out
m.write=compare
m.read=look_up
print(stage,hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest())
# Back-convert all indices to zero based only in the R comparison.
captures=[]
def sites(fields,*arrays):
    data=np.column_stack(arrays).astype("<i4")
    captures.append(dict(pair=fields[0],screen=fields[1],key=" ".join(map(str,fields[2:])),
              n=len(data),sha=hashlib.sha256(data.tobytes()).hexdigest()))
def capture(fn,old,change):
    code=inspect.getsource(fn)
    if stage=="latent":
        code=code.replace("assert take.sum()>100","sites((pair,screen,'stratum',r,c),i[take])\n                                assert take.sum()>100")
    assert code.count(old)==1,old
    namespace=dict(fn.__globals__,sites=sites)
    exec(compile(code.replace(old,change),"check_"+fn.__name__+".py","exec"),namespace)
    return namespace[fn.__name__]
if stage=="local":
    m.main=capture(m.main,"stats=contrast(s.chrom","sites((pair,screen,group,limit,label,key),i[take],k[take],g[take],q[take])\n                        stats=contrast(s.chrom")
elif stage=="order":
    m.main=capture(m.main,"c=s.chrom[i[pick]]","sites((pair,screen,*key),i[pick],k[pick],np.sign(a[pick,0]))\n                        c=s.chrom[i[pick]]")
elif stage=="ordered_changes":
    m.main=capture(m.main,"assert min(a)>0","sites((pair,screen,mode,cut),i[take],side)\n                assert min(a)>0")
elif stage=="links":
    m.run=capture(m.run,"chrom=s.chrom[i]","sites((pair,screen,group,label,d,degree),i,side)\n    chrom=s.chrom[i]")
elif stage=="latent":
    m.main=capture(m.main,"chrom=s.chrom[i]","sites((pair,screen,name,cutoff),i)\n                chrom=s.chrom[i]")

elif stage=="controls":
    m.main=capture(m.main,"z=s.p[k]","sites((pair,screen,key,label),k,control[k],sign[k])\n                z=s.p[k]")
elif stage=="recovery":
    m.main=capture(m.main,"depth=oriented(s.n)","sites((pair,screen,cue,label,sample,name),i,side)\n                        depth=oriented(s.n)")
elif stage=="sparse":
    m.main=capture(m.main,"def compute(k):","sites((pair,screen,cutoff,'exclude_6_8_14' if omit else 'main'),i,side)\n            def compute(k):")
if stage=="sparse_initial":
    try:
        m.main()
    except AssertionError as ex:
        first,second,raw=ex.args[0]
        assert np.flatnonzero(second<=first**2).tolist()==[17]
        pd.DataFrame(dict(first=first,second=second,raw=raw)).to_csv(out/"stopped.tsv",sep="\t",index=False)
        print("Recovered historical termination at omission 17")
    else:
        raise ValueError("Historical failure missing")
else:
    m.main()
if captures:
    pd.DataFrame(captures).to_csv(out/"sites.tsv",sep="\t",index=False)
    print(len(captures),"membership hashes")
print(stage,"verified against release")
