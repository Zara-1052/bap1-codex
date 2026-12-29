"""From research/R with Astra Python -B, after replay_67_ase.py.
Check the 67k6 all-candidate sensitivity against ase_check.py without
using strain membership where none is available. Keep both gene starts.
"""
import sys
from pathlib import Path
import shutil
import pandas as pd
import numpy as np

audit=Path("../reviews/opus_audit/snp_blocks")
inputs=Path("verification/rna/iterations/67_ase_final")
out=Path("verification/rna/iterations/67_candidate_alleles_final")
out.mkdir(exist_ok=False)
sites=pd.read_table(inputs/"candidates.tsv")
i=sites.pos0.to_numpy()-44000000
np.savez_compressed(out/"sites.npz",pos0=sites.pos0.to_numpy(),ci=np.zeros(len(i),dtype=np.int32),
                    refsus=np.zeros(len(i),bool),chrom=["chr8"])
dna=[f"ATACmut{j}" for j in range(2,7)]+[f"Ring1Bmut{j}" for j in range(1,5)]
columns={key:k for k,key in enumerate("ACGT")}
for lib in dna:
    with np.load(inputs/f"{lib}.npz") as d:
        k=np.searchsorted(d["pos"],i)
        use=np.flatnonzero(d["pos"][np.minimum(k,len(d["pos"])-1)]==i)
        x=d["counts"]
        r=x[sites.ref.map(columns).to_numpy()[use],k[use]]
        a=x[sites.alt.map(columns).to_numpy()[use],k[use]]
        np.savez_compressed(out/f"{lib}.npz",idx=use,ref=r,alt=a)
for j in range(1,8):
    shutil.copyfile(inputs/f"RNAseqLateMut{j}.npz",out/f"RNAseqLateMut{j}.npz")
for mode in ["historical","BED"]:
    target=out/mode
    target.mkdir()
    for name in ("windows.tsv.gz","genotype_associated_intervals.tsv","de_genes_in_interval_adult_core.tsv"):
        shutil.copyfile(audit/"results"/name,target/name)
    script=(audit/"code/ase_check.py").read_text().replace('float_format="%.4g"','float_format="%.17g"')
    if mode=="BED":
        script=script.replace("pos >= g.start - 1","pos >= g.start")
    env=dict(__name__="verify")
    exec(compile(script,"ase_check.py","exec"),env)
    env["main"](out/"sites.npz",out,target)
    env["main"](out/"sites.npz",out,target,44,69)
