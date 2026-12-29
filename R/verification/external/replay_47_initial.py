"""Repeat the logged assertion, name error and empty-set warning on the original inputs.
Run in the archived astra Python environment from research/R with -B.
Only the new verification directory receives output.
"""
import os
from pathlib import Path
from hashlib import sha256
import sys
import warnings
import traceback

base=Path.cwd().parent
src=base/"investigations/progression"
out=Path("verification/external/iterations/47_initial").absolute()
out.mkdir(exist_ok=True,parents=True)
os.environ.update(RESEARCH=str(base),WORK="/data2/codex/work",REPOS="/data2/codex/repos",
                  JOBLIB_MULTIPROCESSING="0",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
sys.path[:0]=[str(src),str(base/"code/core")]
import data
import numpy as np
import pandas as pd

# Require the original program hash before executing any reconstruction.
def initial(text,name,log):
    digest=sha256(text.encode()).hexdigest()
    assert digest in (base/"logs"/("progression_"+log+".log")).read_text()
    path=out/(name+".py")
    path.write_text(text)
    ns={"__name__":name,"__file__":str(path)}
    exec(compile(text,str(path),"exec"),ns)
    assert ns["HERE"]==src
    def redirect(df,path,**options):
        assert path.parent==data.TAB
        return data.write(df,out/path.name,**options)
    ns["write"]=redirect
    print(name,digest,flush=True)
    return ns

text=(src/"reversals.py").read_text().splitlines(keepends=True)
assertion="".join(text[:112]+["    assert np.all(s>0)\n"]+text[115:120]+
                  ["            tstat=(aligned-threshold)/s\n"]+text[123:])
case=initial(assertion,"reversals","reversal")
case["frequencies"](case["merge"]())
try:
    case["conjunction"]()
except AssertionError as err:
    trace=err.__traceback__
    while trace.tb_next:
        trace=trace.tb_next
    assert trace.tb_lineno==113
    q,s=trace.tb_frame.f_locals["q"],trace.tb_frame.f_locals["s"]
    print("Stopped on zero standard errors",np.sum(s==0,axis=0),
          "largest effect",abs(q[s==0]).max())
else:
    raise ValueError("Historical assertion did not fire")

text=(src/"switching.py").read_text().replace("LEGACY/","LEG/")
case=initial(text,"switching","switch")
try:
    case["build"]()
except NameError as err:
    assert err.name=="LEG"
    traceback.print_exc()
else:
    raise ValueError("Expected undefined name LEG")

text=(src/"curvature.py").read_text().replace(" if (d<0).any() else np.nan","").replace(
     " if (d>0).any() else np.nan","")
case=initial(text,"curvature","curvature")
with warnings.catch_warnings(record=True) as history:
    warnings.simplefilter("always")
    case["main"]()
print("Warning counts",pd.Series([str(e.message) for e in history]).value_counts())
for file in ("nonlinear.tsv","curve_summary.tsv"):
    x=data.read(out/file)
    y=data.read(data.TAB/file)
    pd.testing.assert_frame_equal(x,y,check_exact=True)
    print(file,len(x),"identical, missing",x.isna().sum().to_dict())
