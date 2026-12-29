"""From research/R with Astra Python -B.
The exhaustive matrix is an algebraic test, not evidence that any
particular strain bitmask was observed. The second check uses actual
retained maxima in each of 153,474 library-window records.
"""
import itertools
from pathlib import Path
import numpy as np,pandas as pd
study=Path("../reviews/opus_audit/snp_blocks")
dest=Path("verification/rna/iterations/67_donors_v2")
dest.mkdir(exist_ok=False)
env=dict(__name__="check")
exec(compile((study/"code/call_blocks.py").read_text(),"call_blocks.py","exec"),env)
strains=pd.read_table(study/"results/site_strain_summary.tsv").strain.tolist()
use=[i for i,s in enumerate(strains) if s not in env["EXCLUDE"]]
H=env["hypotheses"](len(strains),use)
inputs=np.array([sum(1<<j for j in group) for i in range(1,len(use)+1) for group in itertools.combinations(use,i)])
names=[k if k=="B6" else f"{k}:{strains[s]}" if t is None else f"het:{strains[s]}/{strains[t]}" for k,s,t in H]
out=env["dose_matrix"](inputs,H,len(strains))
np.savez_compressed(dest/"design.npz",mask=inputs,labels=names,values=out)
x=pd.read_table(study/"results/windows.tsv.gz")
x["pair_best"]=x.window_best.str.contains("/")
x["pair_selected"]=x.donor.fillna("").str.contains("/")
x["measured"]=x.shared_site_reads>=10
z=x.groupby(["state","measured"]).agg(observations=("lib","size"),pair_best=("pair_best","sum"),pair_selected=("pair_selected","sum")).reset_index()
z.to_csv(dest/"counts.tsv",sep="\t",index=False)
print(z.to_string(index=False))
print("Exhaustive candidate-state grid",out.shape)
