"""Compare both failed Gabel attempts to the logged source versions.
Only the first problematic library is needed. All writes go to a new
directory. Neither program can create a receipt beside a reference.
"""
from pathlib import Path
import os, sys, traceback, hashlib, gzip
import numpy as np
import pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                  MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
directory=root/"investigations/direction"
sys.path[:0]=[str(directory),str(root/"code/core")]
import gabel_map as m
source=directory/"gabel_pooled.py"
target=Path("verification/external/iterations/56")/os.getenv("DIRECTION_TARGET","gabel_failures")
assert target.parent==Path("verification/external/iterations/56")
target.mkdir(parents=True,exist_ok=False)
m.MAPPED=target
m.write=lambda *args,**kwargs: (_ for _ in ()).throw(RuntimeError("unexpected write"))
def logged(log):
    return (root/"logs"/log).read_text().splitlines()[3].split()[0]
assert m.hash_file(Path(m.__file__))==logged("gabel_map_part1.log")
assert m.hash_file(source)==logged("gabel_repeated_part1.log")
before=source.read_text().replace("((size,2,3),dtype='i4') for c,(*_,size)","((rec[3],2,3),dtype='i4') for c,rec")
assert hashlib.sha256(before.encode()).hexdigest()==logged("gabel_pooled_part1.log")
prior=target/"gabel_pooled_initial.py"
prior.write_text(before)
env={"__file__":str(prior),"__name__":"pooled_initial"}
exec(compile(before,str(prior),"exec"),env)
assert env["MAPPED"]==m.MAPPED==target
inputs=m.inputs()
row=inputs.iloc[4]
assert row.gsm=="GSM1464464"
registry=m.maps()
def stopped(function,error,line):
    try:
        function(row,registry)
    except error as problem:
        failure=traceback.extract_tb(problem.__traceback__)[-1]
        assert failure.lineno==line,failure
        print(row.gsm,failure.name,failure.lineno,type(problem).__name__,str(problem))
        return
    raise RuntimeError("Missing historical stop")
stopped(m.extract,AssertionError,73)
stopped(env["grouped"],TypeError,25)
assert not list(target.glob("*.npz")) and not list(target.glob("*.json"))
print("Both logged stops confirmed",logged("gabel_map_part1.log"),logged("gabel_pooled_part1.log"))
