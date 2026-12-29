"""Temporal overlap weights averaged independently of pilot outcomes and density ratios."""
from pathlib import Path
import sys,os,hashlib,inspect
import numpy as np
import pandas as pd
root=Path('..').resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                   JOBLIB_MULTIPROCESSING="0")
study=root/'investigations/discordance'
code=study/'code'
tab=study/'results'
sys.path[:0]=[str(code),str(root/'code/core')]

import check_pilots as c
r,d,w=c.read_designs()
labels,mass=c.averaged(r,d,w)
dest=Path("verification/external/iterations/82/controls")
dest.mkdir(parents=True,exist_ok=True)
labels.to_csv(dest/'average_keys.tsv',sep='\t',index=False)
np.savez_compressed(dest/'average.npz',mass=mass.toarray(),row=r.index.to_numpy())
print(mass.shape,mass.nnz)
