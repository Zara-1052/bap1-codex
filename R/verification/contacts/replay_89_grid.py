# verification/contacts/replay_89_grid.py
# From research/R. Expose the values inside the archived scenario fit
# without changing the source or its inputs. All writes remain private.
import os
import sys
import shutil
import tempfile
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import scipy

root = Path.cwd().parent
study = root / "investigations/kinetics"
dest = Path("verification/contacts/iterations/89") / os.environ.get("BAP1_KINETIC_GRID","grid")
dest.mkdir(parents=True,exist_ok=False)
scratch = Path(tempfile.mkdtemp(dir=os.environ["TMPDIR"],prefix="return_grid_"))
os.environ.update(RESEARCH=str(root),WORK=str(root.parent/"work"),REPOS=str(root.parent/"repos"))
sys.path[:0] = [str(scratch),str(root/"code/core")]
for file in ("circulation.py","flows.py"):
    source = study / file
    print(source,hashlib.sha256(source.read_bytes()).hexdigest())
    shutil.copyfile(source,scratch / file)
import circulation as scenario
assert Path(scenario.__file__).parent == scratch
assert scenario.OUT == scratch/"results"
print("Versions",np.__version__,pd.__version__,scipy.__version__)
estimator=scenario.least_squares
fits=[]
def record(fun,x0,**kwargs):
    ans=estimator(fun,x0,**kwargs)
    fits.append([kind,name,speed,*np.exp(x0),*np.exp(ans.x),*ans.fun,ans.nfev,
                 ans.success and np.max(np.abs(ans.fun))<1.e-6])
    return ans
scenario.least_squares=record
data=scenario.read(study/"results/endpoints.tsv")
states=[]
for kind in ("gain","loss"):
    for name in scenario.NAMES:
        x=scenario.retrieve(data[(data.direction==kind)&(data.selection==name)])
        for speed in scenario.SPEEDS:
            fit=scenario.solve(x,kind,speed)
            g=scenario.generator(kind,fit["a"],fit["b"],speed)
            for step,t in enumerate(np.linspace(0.,1.,251)):
                y=scenario.evolve(g,t)@x[2]
                states.append([kind,name,speed,step,t,*y,y[0]-x[3,0]])
            print(kind,name,speed,fit["roots"],fit["status"])
columns=["direction","selection","unmeasured"]
scenario.write(pd.DataFrame(states,columns=columns+["step","time","U","M","H","gap_U"]),
               dest/"grid.tsv.gz",float_format="%.17g")
scenario.write(pd.DataFrame(fits,columns=columns+["initial_a","initial_b","a","b","residual_M","residual_H",
                                                "evaluations","accepted"]),
               dest/"starts.tsv",float_format="%.17g")
print(len(states),"grid states",len(fits),"attempts")
