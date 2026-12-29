"""Astra python -B verification/rna/replay_94n_background.py from research/R.
Read the original fragment Parquet and saved 50-bp labels. Export the matrices
and masks that were not saved alongside the original published offsets."""
import os, sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
pa.set_cpu_count(2)
pa.set_io_thread_count(1)
folder=Path.cwd()/"verification/rna/iterations/scale_review"
output=folder/os.environ.get("SCALE_REPLAY","background")
output.mkdir(parents=True,exist_ok=False)
study=Path.cwd().parent/"reviews/opus_audit/norm_literature/verify"
def record_input(name,labels,masks,counts):
    arrays={}
    for width,bins in counts.items():
        for ch,values in bins.items():
            arrays[f"w{width}_{ch}"]=values
    np.savez_compressed(output/f"{name}.npz",**arrays)
def record_masks(labels,masks):
    for width,sets in masks.items():
        np.savez_compressed(output/f"mask_{width}.npz",**sets)
def record_rle(width,M,pos,geo,sf):
    np.savez_compressed(output/f"rle_{width}.npz",counts=M,positive=pos,geo=geo,sf=sf)
def record_pooled(width,date,mo,co,keep):
    np.savez_compressed(output/f"pooled_{width}_{date}.npz",mo=mo,co=co,keep=keep)
summary=[]
def record_tmm(width,date,mut,ctrl,keep,m,a,sel,lo_m,hi_m,lo_a,hi_a):
    index=len(summary)+1
    summary.append(dict(index=index,width=width,date=date,mut=mut,ctrl=ctrl,positive=int(keep.sum()),
             selected=int(sel.sum()),lo_m=lo_m,hi_m=hi_m,lo_a=lo_a,hi_a=hi_a,factor=m[sel].mean()))
    np.savez_compressed(output/f"tmm{index}.npz",keep=keep,selected=sel,m=m,a=a)

script=study/"code/background_bins.py"
code=script.read_text()
code=code[:code.index('if __name__ == "__main__"')]
code=code.replace('    rows = []','    rows = []\n    record_masks(labels,masks)')
code=code.replace('        cb = library_bins(r.run_accession, widths, nbins)',
  '        cb = library_bins(r.run_accession, widths, nbins)\n        record_input(r.run_accession,labels,masks,cb)')
code=code.replace('        rle_log2 =','        record_rle(w,M,pos,geo,sf)\n        rle_log2 =')
code=code.replace('def tmm_factor(obs, ref,','def tmm_factor(width,date,mut,ctrl,obs,ref,')
code=code.replace('tm.append(tmm_factor(vecs','tm.append(tmm_factor(w,d,mn,cn,vecs')
code=code.replace('    return float(m[sel].mean())',
  '    record_tmm(width,date,mut,ctrl,keep,m,a,sel,lo_m,hi_m,lo_a,hi_a)\n    return float(m[sel].mean())')
code=code.replace('            med = float','            record_pooled(w,d,mo,co,keep)\n            med = float')
assert 'a.out' in code and 'script' not in code
ns=dict(record_input=record_input,record_masks=record_masks,record_rle=record_rle,
        record_tmm=record_tmm,record_pooled=record_pooled)
exec(compile(code,str(script),"exec"),ns)
sys.argv=[str(script),"--out",str(output/"background_bins.tsv")]
ns["main"]()
pd.DataFrame(summary).to_csv(output/"tmm.tsv",sep="\t",index=False)
assert len(summary)==20 and len(list(output.glob("SRR*.npz")))==12
print("Recovered all original arrays from retained fragment files")
