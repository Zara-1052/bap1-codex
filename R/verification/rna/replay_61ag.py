"""From research/R   astra Python -B verification/rna/replay_61ag.py
Read-only instrumentation of the original reassignment function. Save all
permuted indices and profile digests for comparison to a fresh R calculation.
"""
from pathlib import Path
import os, sys, inspect, hashlib
import numpy as np
import pandas as pd
study = Path("../investigations/state_mixture").resolve()
work = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
os.environ.update(WORK=str(work),RESEARCH=str(study.parents[1]),SB=str(work/"retained/state_mixture"))
sys.dont_write_bytecode = True
sys.path.insert(0,str(study/"code"))
import precision as original
x=original.positions()
anchor=original.eligible(x,"main")[1]
profiles=original.fetch(x,anchor)
reference={k:p[anchor].reset_index(drop=True) for k,p in profiles.items()}
cells,matrix=original.inputs()
assignment=np.tile(np.arange(len(cells),dtype=np.int32)[:,None],(1,original.N+1))
source=inspect.getsource(original.reassign)
old="shuffled[b,:,j] = measured[rng.permutation(b)]"
assert source.count(old)==1
capture="""sample_indices = rng.permutation(b)
                assignment[u.index[b],j] = u.index[sample_indices]
                shuffled[b,:,j] = measured[sample_indices]"""
ns={**vars(original),"assignment":assignment}
exec(compile(source.replace(old,capture),"reassign_inputs","exec"),ns)
measured,qc=ns["reassign"](cells,matrix,reference)
np.savez_compressed("verification/rna/61ag_order.npz",assignment=assignment)
checks=[]
for (sex,state,rule),values in measured.items():
    checks.append(dict(sex=sex,state=state,rule=rule,n=values.size,
        sha256=hashlib.sha256(np.asarray(values,dtype="<f8").tobytes(order="F")).hexdigest()))
pd.DataFrame(checks).to_csv("verification/rna/61ag_profiles.tsv",sep="\t",index=False)
print(assignment.shape,len(checks),sum(q["n"] for q in checks))
