"""Capture all values before summary, with all writes inside a fresh path."""
from replay_29_panels import retained_panels,P,stage
from pathlib import Path
import os
import numpy as np
import pandas as pd
import inspect
scratch=retained_panels("normal_thresholds")
out=Path(os.environ["BAP1_NORMAL_REPLAY"])
out.mkdir(exist_ok=False)
import normal_thresholds as source
normal=source.summarize
def capture(name,group,n,x,*args):
    caller=inspect.currentframe().f_back.f_locals
    if name=="Fig9C":
        ids=np.arange(2,n+2).astype(str)
    else:
        ids=caller["d"].id.to_numpy()[caller["groups"][group]]
    pd.DataFrame(dict(id=ids,log2_change=x)).to_csv(out/f"{name}_{group}.tsv.gz",index=False,sep="\t",na_rep="NA")
    return normal(name,group,n,x,*args)
source.summarize=capture
source.main()

