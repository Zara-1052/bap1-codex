"""python -B verification/external/replay_68nm.py
Replay historical failures and capture unrounded coefficient arrays, separately
from the R analysis. Only original study reads and redirected copies are used.
"""
from nano_replay import isolated, use_copy, sys, study, output, sha
import subprocess
import shutil
from unittest.mock import patch
from types import SimpleNamespace

dest=output/"projections"
dest.mkdir(parents=True,exist_ok=True)
stages=("core","laboratory","support","specificity")
tables=[s+"_moments.tsv" for s in stages]
modules=("summarize","pilot_external","bounded")
def execute(early,command):
    root,env=isolated(modules,tables,early)
    x=subprocess.run([sys.executable,"-B",*command],cwd=root,env=env,capture_output=True,text=True)
    print(command,"historical",early,"exit",x.returncode,x.stderr[-550:],flush=True)
    return x,root

err,_=execute(("regions","pilot_external"),["pilot_external.py"])
assert err.returncode==1 and "cannot import name 'OUTCOMES'" in err.stderr and "sequence/summarize.py" in err.stderr
pilot,root=execute(("pilot_external",),["pilot_external.py"])
assert pilot.returncode==0
shutil.copyfile(root/"results/pilot.tsv.gz",dest/"early_pilot.tsv.gz")
err,_=execute(("summarize",),["summarize.py","specificity"])
assert err.returncode==1 and "min(xvar.min(),tvar.min())>0" in err.stderr

root,env=isolated(modules,tables)
use_copy(root,env)
import numpy as np
import fetch, bounded, summarize
# Use exactly the logged free bytes without allocating dummy data or
# changing the current volume. Then verify every reused prefix file.
with patch.object(fetch.shutil,"disk_usage",return_value=SimpleNamespace(free=63053889536)):
    try:
        fetch.disk(20*2**20)
    except RuntimeError as e:
        print("Reproduced early stop",e)
    else: raise AssertionError("free-space guard failed")
done=bounded.verified([study/"logs/support_moments.log"],"support")
assert list(done)==["chr1","chr2","chr3","chr4"]
for chrom,value in done.items():
    print("Verified before historical resume",chrom,value)

# Expose each pre-average row including columns not written in summaries.
base=summarize.summary
def capture(meta,params,est,version,kind):
    name=f"{version}_{kind}"
    print(name,est.shape,flush=True)
    np.savez_compressed(dest/(name+".npz"),coefficients=est,
        parameter=np.array([" ".join(z) for z in params]),outcome=summarize.OUTCOMES)
    meta.to_csv(dest/(name+".tsv"),sep="\t",index=False)
    return base(meta,params,est,version,kind)

summarize.summary=capture
for stage in stages:
    summarize.run(stage)
    for suffix in ("slopes.tsv.gz","differences.tsv.gz","support.tsv.gz","conditioning.tsv"):
        name=f"{stage}_{suffix}"
        import gzip
        def contents(path):
            return gzip.open(path,"rb").read() if name.endswith(".gz") else path.read_bytes()
        assert contents(root/"results"/name)==contents(study/"results"/name),name
    print("Uncompressed outputs verified",stage,flush=True)
