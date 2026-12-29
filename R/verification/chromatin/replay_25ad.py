# Recreate the historical NumPy call stream from the original input
# tables solely as a verification oracle. No counts from this replay
# enter the independent R measurements or report tables.
import gzip
from pathlib import Path
import numpy as np
import pandas as pd

out = Path("verification/chromatin/25ad_draws.gz")
ref = Path("../reviews/opus_audit/ring1b_propagation/results")
counts = pd.read_parquet(ref / "kr_window_ring_counts.parquet")
sizes = pd.read_csv("../investigations/acquisition/results/counts_base.tsv",sep="\t").set_index("sample").unique
ids = [(f"Ring1Bctrl{n}",f"Ring1Bmut{n}") for n in range(1,5)]
c = [x[0] for x in ids[:3]]
m = [x[1] for x in ids[:3]]
def avg(samples):
    return pd.concat([counts[l]*1e6/sizes[l] for l in samples],axis=1).mean(axis=1)
effect = np.log2((avg(m)+.25)/(avg(c)+.25))
keep = counts[c+m].sum(axis=1)>=10
x = counts[keep]
level = pd.concat([x[l]*1e6/sizes[l] for l in c],axis=1).mean(axis=1).to_numpy()
ratio = 2**effect[keep].clip(-3,3).to_numpy()
rng = np.random.default_rng(1)
with gzip.open(out,"wb") as handle:
    for trial in range(5):
        for ctrl,mut in ids:
            a = rng.poisson(level*sizes[ctrl]/1e6)
            b = rng.poisson(level*ratio*sizes[mut]/1e6)
            handle.write(a.astype("<i4").tobytes())
            handle.write(b.astype("<i4").tobytes())
print("Replayed",keep.sum(),"window IDs and",keep.sum()*40,"deviates",np.__version__)

