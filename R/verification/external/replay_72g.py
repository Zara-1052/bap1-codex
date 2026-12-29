"""From research/R, astra interpreter. Only lowdepth's pure calculations."""
from pathlib import Path
import os,sys,hashlib
import numpy as np
root=Path("..").resolve()
os.environ.update(RESEARCH=str(root),WORK=os.getenv('BAP1_WORK','/data2/codex/work'),
                  REPOS=os.getenv('BAP1_REPOS','/data2/codex/repos'))
code=root/'investigations/tet_reference/code'
sys.path[:0]=[str(code),str(root/'code/core')]
dst=Path("verification/external/iterations/72_depth")
dst.mkdir(parents=True,exist_ok=True)
import lowdepth
print(hashlib.sha256((code/'lowdepth.py').read_bytes()).hexdigest(),flush=True)
surface=lowdepth.grid_mle()
np.savez_compressed(dst/'grid.npz',**{f'b{b}o{o}':x for (b,o),x in surface.items()})
x=lowdepth.collect()
x.to_parquet(dst/'regional.parquet',index=False)
print(x.shape,x.columns,flush=True)
