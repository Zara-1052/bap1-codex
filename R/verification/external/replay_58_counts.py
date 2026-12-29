"""Check data at each observably different interface, using the unmodified read-only code."""
from pathlib import Path
import sys,os,hashlib
import numpy as np
import pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
       MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
study=root/"investigations/evoc_strands"
sys.path[:0]=[str(study),str(root/'code/core')]

import verify
frame,libraries,y=verify.extract(False)
percent,depth=verify.percentages(y)
out=Path("verification/external/iterations/58")
out.mkdir(parents=True,exist_ok=True)
def signature(a,kind):
    return hashlib.sha256(np.ascontiguousarray(a,dtype=kind).tobytes()).hexdigest()
rows=[]
for i,item in enumerate(libraries.itertuples()):
    z=y[:,i]
    values=percent[:,i]
    rows.append(dict(id=item.sample_id,merged=signature(z.sum(axis=1),'<i4'),
         counts=signature(z,'<i4'),depth=signature(depth[:,i],'<i4'),
         na=int((~np.isfinite(values)).sum()),percent=signature(np.nan_to_num(values,nan=-1),'<f8')))
pd.DataFrame(rows).to_csv(out/'replay_counts.tsv',sep='\t',index=False)
print('Compared',y.shape,percent.shape)
