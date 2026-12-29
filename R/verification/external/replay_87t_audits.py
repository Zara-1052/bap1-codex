# Read-only audit replays. Only the verifier inputs and labels are
# supplied. Recompute every BigWig window and alternative membership.
from pathlib import Path
import hashlib, sys
import numpy as np
import os
audit=Path("../reviews/opus_audit/astra_timing").resolve()
code=audit/"code"
out=Path("verification/external/iterations/87t/audits2")
out.mkdir(parents=True,exist_ok=False)
sys.path.insert(0,str(code))
def load_source(path):
    print(path,hashlib.sha256(path.read_bytes()).hexdigest())
    return path.read_text()
def replay(path,edits):
    body=load_source(path)
    for old,new in edits.items():
        assert old in body,old
        body=body.replace(old,new)
    # Redirect every verifier table, including outputs made on import.
    assert ".to_csv(V /" not in body
    local=dict(__name__="audit_"+path.stem,__file__=str(path),folder=out,parallel=windows)
    exec(compile(body,str(path),"exec"),local)
    return local
def window_one(args):
    from tracks import window_means
    return window_means(*args)
def windows(c,libs):
    # One independent read handle per track, preserving library order.
    children=[]
    for shard in range(4):
        pid=os.fork()
        if pid==0:
            try:
                for i in range(shard,len(libs),4):
                    x=window_one((libs.path.iloc[i],c.chrom.to_numpy(),c.center.to_numpy()))
                    np.save(out/f'window_{i}.npy',x)
                    print(i,libs['sample'].iloc[i])
            except BaseException:
                import traceback
                traceback.print_exc()
                os._exit(1)
            os._exit(0)
        children.append(pid)
    status=[os.waitpid(p,0)[1] for p in children]
    assert not any(status),status
    return np.column_stack([np.load(out/f'window_{i}.npy') for i in range(len(libs))])
counts=audit/"results/counts"
# Two failed statements are preserved by traceback only.
lib=replay(code/"count.py",{})["libraries"]()
try:
    assert (lib.groupby(['stage','gt']).size().values==[5,5,4,4]).all()
    raise RuntimeError("Sort-order assertion unexpectedly passed")
except AssertionError:
    print("Reproduced count attempt 1, observed order",lib.groupby(['stage','gt']).size().to_dict())
vpath=audit/"verify/code/vestimate.py"
first=replay(vpath,{".to_csv(V /":".to_csv(folder /","d['gt'] == 'mut'":"d.gt == 'mut'"})
try:
    first["age_effect"](np.arange(len(lib)),lib,"P12",True)
    raise RuntimeError("Method attribute unexpectedly worked")
except AttributeError as error:
    assert "astype" in str(error)
    print("Reproduced vestimate attempt 1",repr(error))
for name in ["vestimate","vloo","vcap","vcre"]:
    mods={} if name=="vcre" else {".to_csv(V /":".to_csv(folder /"}
    if name!="vcre":
        mods.update({"%.4g" if name=="vcap" else "%.5g":"%.17g"})
    if name=="vestimate":
        mods["bj = np.array(bj)"]="bj = np.array(bj)\n    np.save(folder/'blocks.npy',bj)"
    src=replay(audit/"verify/code"/(name+".py"),mods)
    if name=="vestimate": src["main"]()
groups=replay(code/"groups.py",{"%.6g":"%.17g",
  "groups[target] = g":"groups[target] = g\n                    np.save(outdir/f'{zp}_{fcol}_{nbin}_{target}.npy',g.astype(np.int8))"})
groups["main"](counts,out)
tracks=replay(code/"tracks.py",{"%.6g":"%.17g",
    "np.column_stack([window_means(p, c.chrom.to_numpy(), c.center.to_numpy()) for p in libs.path])":"parallel(c,libs)",
    "for (adj, k), r in effects(v, libs).items():":"np.save(folder/f'{name}_{est}.npy',v)\n            for (adj, k), r in effects(v, libs).items():"})
tracks["main"](counts,out)
