"""Run the archived adult tests with captured selections. Verification only.
From research/R, use astra Python -B, one EM_STAGE per invocation.
All writes go to a fresh directory below verification/external/iterations/57.
"""
from pathlib import Path
import os, sys, io, inspect, hashlib, gzip, importlib
import numpy as np
import pandas as pd

root = Path("..").resolve()
work = Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root), WORK=str(work), REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                  MARINER=str(work/"environments/mariner_env"), PY=sys.executable)
study = root/"investigations/em_strands"
sys.path[:0] = [str(study),str(root/"code/core")]
stage = os.environ["EM_STAGE"]
assert stage in ["sides","plasmid","exchange","shared","proportions","partners","empirical","balance","rescale"]
dest = Path("verification/external/iterations/57")/os.getenv("EM_TARGET",stage)
assert dest.parent==Path("verification/external/iterations/57")
dest.mkdir(parents=True, exist_ok=False)
import primary, sides
# Imported direction helpers prepend acquisition/, which has an unrelated
# exchange.py. Keep the EM source first and check the resolved file.
sys.path.insert(0,str(study))
m=importlib.import_module(stage)
assert Path(m.__file__).resolve()==study/(stage+".py")
src=study/"results"
print(m.__file__,hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest())
# Capture actual floating values before the source's text formatting.
# Compare decompressed bytes separately to the historical release.
write_old=m.write
def export(frame, path, **kwargs):
    assert path.parent==dest
    write_old(frame,path,**kwargs)
    def payload(p):
        return gzip.decompress(p.read_bytes()) if p.suffix==".gz" else p.read_bytes()
    previous = payload(src/path.name)
    new = payload(path)
    print(path.name,len(frame),len(previous),"equal text",previous==new,flush=True)
    if len(frame.columns):
        frame.to_parquet(dest/(path.name.split(".")[0]+".parquet"),index=False)
    assert previous==new,path
def previous(path, **kwargs):
    return primary.read(src/path.name if path.parent==dest else path,**kwargs)
m.TAB=dest
m.write=export
m.read=previous
ids=[]
def capture(index, direction=None, **info):
    x=np.asarray(index,dtype="<i4")
    if direction is not None:
        x=np.column_stack([x,np.asarray(direction,dtype="<i4")])
    ids.append(dict(**info,sha=hashlib.sha256(x.tobytes()).hexdigest()))

def edit(fn,changes,**extra):
    code=inspect.getsource(fn)
    for before,after in changes:
        assert code.count(before)==1,before
        code=code.replace(before,after)
    env=dict(fn.__globals__,capture=capture,dest=dest)
    env.update(extra)
    exec(compile(code,"capture_"+fn.__name__+".py","exec"),env)
    return env[fn.__name__]

if stage=="sides":
    edit(m.main,[("if allowed<MIN_N:", "capture(i,direction[i],**info)\n                    if allowed<MIN_N:")])()
elif stage=="exchange":
    edit(m.main,[("response=np.column_stack", "capture(np.flatnonzero(sel),assignment=name,early=early,measured_batch=batch,depth=depth,group=group)\n                        response=np.column_stack")])()
elif stage=="shared":
    m.evaluate=edit(m.evaluate,[("assert len(subset)>100","capture(subset,**summary)\n                assert len(subset)>100")])
    for key,x in m.basis.basis().items(): np.save(dest/(key+".npy"),x)
    m.main()
elif stage=="partners":
    m.check()
    collected=edit(m.collect,[("assert len(sel)>=200","capture(sel,coverage=subset,screen=screen,group=name)\n                assert len(sel)>=200")])
    m.report(collected(*m.decode()[:3]))
elif stage=="empirical":
    edit(m.main,[("if len(idx)-np.bincount", "capture(idx,side[idx],**details)\n                        if len(idx)-np.bincount")])()
elif stage=="balance":
    # The original writes a second file underneath WORK. Compare the
    # in-memory weights before discarding them instead of writing there.
    def original_weights(w):
        ref=pd.read_parquet(work/"retained/em_strands/balance_weights.parquet")
        pd.testing.assert_frame_equal(w,ref,check_exact=True)
        print(len(w),"saved weights exactly recovered",flush=True)
    edited=edit(m.main,[("w,diag=fit(", "capture(ix,flag[ix],**info)\n                w,diag=fit("),
        ("file=W/'retained/em_strands/balance_weights.parquet'","original_weights(w)"),
        ("w.to_parquet(file,index=False,compression='zstd')",""),
        ("print(file,file.stat().st_size,hash_file(file))","")],original_weights=original_weights)
    edited()
elif stage=="rescale":
    code=edit(m.estimate,[("e1=gap[:,1]*between[:,0]", "capture(np.column_stack([l[who],r[who],endpoint]),pair=pair,screen=screen,**meta)\n                            e1=gap[:,1]*between[:,0]")])
    screens,accum=code(*m.decode()[:3])
    export(screens,dest/"rescaling_screens.tsv.gz",float_format="%.12g")
    export(m.report(accum),dest/"rescaling.tsv.gz",float_format="%.12g")
else:
    m.main()
if ids:
    pd.DataFrame(ids).to_csv(dest/"membership.tsv",sep="\t",index=False)
    print(len(ids),"membership hashes")
for f in dest.glob("*.npz"):
    with np.load(f) as x, np.load(src/f.name) as y:
        assert x.files==y.files
        for k in x.files:
            np.testing.assert_array_equal(x[k],y[k])
            print(f,k,x[k].shape,"exact")
print(stage,"verified against release")
