"""Capture only the per-site screen before modeling or selecting regions."""
from pathlib import Path
import sys,os,hashlib
import numpy as np
import pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
       MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
study=root/"investigations/masking"
sys.path[:0]=[str(study),str(root/'code/core')]

import rematch as source
dest=Path("verification/external/iterations/59/rematch")
dest.mkdir(parents=True,exist_ok=True)
for tag in ['ub_6','ub_3']:
    x=pd.read_parquet(source.geo.XFILE,columns=['chrom','start'],use_threads=False)
    source.raw_measures(x,tag)
    x.to_parquet(dest/f'{tag}_raw.parquet',index=False,compression='zstd')
    print(tag,x.shape)
