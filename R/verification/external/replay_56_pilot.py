"""Inspect the pilot's original memberships and fits before text rounding.
DIRECTION_STAGE is one of pilot_all, pilot_report, pilot_initial,
pilot_support, pilot_allocation or offsets. From research/R use astra
Python -B. Always redirect new products to an unused directory.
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
assert stage in ("pilot_all","pilot_report","pilot_initial","pilot_support","pilot_allocation","offsets")
directory=record/"investigations/direction"
output=Path("verification/external/iterations/56")/os.getenv("DIRECTION_TARGET",stage)
assert output.parent==Path("verification/external/iterations/56")
output.mkdir(parents=True,exist_ok=False)
sys.path[:0]=[str(directory),str(record/"code/core")]
import pilot_all
from common import write
sys.path.insert(0,str(directory))
if stage=="pilot_initial":
    sys.path.insert(0,str(directory/"earlier"))
    import pilot_report_initial as m
else:
    m=importlib.import_module(stage)
print(m.__file__,hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest())
assert directory in Path(m.__file__).resolve().parents
def save(frame,path,**kwargs):
    assert path.parent==directory/"results"
    new=output/path.name
    write(frame,new,**kwargs)
    def body(f):
        return gzip.decompress(f.read_bytes()) if f.suffix==".gz" else f.read_bytes()
    identical=body(new)==body(path)
    print("equal text",path.name,identical,len(frame),flush=True)
    frame.to_parquet(output/(path.name.split(".")[0]+".parquet"),index=False)
    if not identical:
        assert sorted(body(new).splitlines())==sorted(body(path).splitlines())
def store(path,arrays):
    assert path.name=="offsets.npz"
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
if stage=="pilot_all":
    # Do not call main, which would use old receipts as a cache.
    calculate=edited(m.calculate,[
      ("packet,obs=records","capture(dict(chrom=c,sample=id0,mode=mode,group=gd,screen=key),grid[subset])\n                    packet,obs=records"),
      ("X=np.column_stack","capture(dict(chrom=c,sample='all',mode='eligible',group='any',screen='00'),grid,units,word,near,same,known)\n    X=np.column_stack")])
    frames=m.pop.regions()
    ids=m.definitions("pilot")
    age=m.definitions("WGBS")
    for chrom in m.AUTO:
        table,mat,signed=calculate(chrom,frames,ids,age)
        pd.testing.assert_frame_equal(table,pd.read_parquet(m.OUTDIR/(chrom+".parquet")),check_exact=True)
        with np.load(m.OUTDIR/(chrom+".npz")) as old:
            np.testing.assert_array_equal(mat,old["matrix"])
            np.testing.assert_array_equal(signed,old["signed"])
        print(chrom,len(table),"unaltered pilot matrices and counts",flush=True)
elif stage=="pilot_initial":
    try:
        m.main()
    except KeyError as exc:
        assert exc.args[0]==("ctrl_3139","both_2","gain")
        (output/"stopped.txt").write_text(str(exc))
    else:
        raise ValueError("Earlier verification did not stop")
elif stage=="pilot_report":
    m.main()
elif stage=="pilot_support":
    m.run=edited(m.run,[("if e['minimum_chrom']<100:",
           "capture(e,np.flatnonzero(subset))\n                    if e['minimum_chrom']<100:")])
    m.run()
elif stage=="pilot_allocation":
    m.group_row=edited(m.group_row,[("sign_totals=at_site",
          "capture(dict(**tags,class_name='adjusted'),idx)\n        sign_totals=at_site"),
        ("sub=np.flatnonzero(ok&mask)",
          "sub=np.flatnonzero(ok&mask)\n            capture(dict(**tags,class_name=seq),sub,direction[sub])")])
    m.main()
elif stage=="offsets":
    m.main=edited(m.main,[("support.append(info)",
           "capture(info,np.flatnonzero(valid))\n                support.append(info)")])
    m.main()
if rows:
    pd.DataFrame(rows).to_csv(output/"sites.tsv",index=False,sep="\t")
    print(len(rows),"membership hashes")
print(stage,"verified against release")
