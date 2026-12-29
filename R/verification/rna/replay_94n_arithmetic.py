"""Astra python -B verification/rna/replay_94n_arithmetic.py from research/R.
Replay the independent verification with its archived inputs. Preserve the
unrounded class estimates, power solver root and all logged displays."""
from pathlib import Path
import contextlib, os, io
import pandas as pd
import numpy as np
from statsmodels.stats.power import TTestPower
study=Path.cwd().parent/"reviews/opus_audit/norm_literature/verify"
out=Path.cwd()/"verification/rna/iterations/scale_review"/os.environ.get("SCALE_ARITHMETIC","arithmetic_final")
out.mkdir(parents=True,exist_ok=False)
f=study/"code/recompute_numbers.py"
s=f.read_text()
assert "to_csv" not in s and "open(" not in s and "subprocess" not in s
ns={}
capture=io.StringIO()
with contextlib.redirect_stdout(capture):
    exec(compile(s,str(f),"exec"),ns)
log=capture.getvalue()
(out/"recompute.log").write_text(log)
print(log)
d=ns["d"]
rows=[]
for name,key in ns["cols"].items():
    share=ns["share"][name]
    for scenario,x in ns["xs"].items():
        rows.append(dict(name=name,field=key,scenario=scenario,x=x,share=share,
                         break_even=-share,total=share+x))
pd.DataFrame(rows).to_csv(out/"class_effects.tsv",sep="\t",index=False)
effect=ns["d_needed"]
original=TTestPower().power(effect_size=effect,nobs=6,alpha=.05,alternative="two-sided")
from scipy.optimize import brentq
exact=brentq(lambda d:TTestPower().power(effect_size=d,nobs=6,alpha=.05,alternative="two-sided")-.8,
             .01,2,xtol=1e-13)
print("Original root",effect,"power",original,"converged root",exact)
pd.DataFrame([dict(effect=effect,power=original,converged=exact)]).to_csv(out/"paired.tsv",sep="\t",index=False)
assert log.splitlines()==(study/"logs/recompute_numbers.log").read_text().splitlines()[1:-1]
