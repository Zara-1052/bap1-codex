"""Complete the original indexed pysam query on a controlled set of public BAMs.
Use Astra Python -B with the one-based sample index (1–8) and chunk (1–4).
The first counting study was stopped. This recovers a test, not its lost partial output.
"""
from pathlib import Path
import csv,sys,os,subprocess
import numpy as np
import pandas as pd
from datetime import datetime,timezone
study=Path("../reviews/opus_audit/diffbind_runs/code")
folder=Path("65_histones/01_runs/partitions")
out=Path("verification/rna/iterations/65_windows")
out.mkdir(exist_ok=True)
i,chunk=map(int,sys.argv[1:])
assert 1<=i<=8 and 1<=chunk<=4
samples=pd.read_table(folder/"samples.tsv")
s=samples.iloc[i-1]
windows=pd.read_table(folder/"windows.bed",header=None)
j=windows.sort_values([0,1,2]).index.to_numpy()
select=np.array_split(j,4)[chunk-1]
tag=s.id+f"_{chunk}"
bed=Path(os.environ['TMPDIR'])/f"65_read1_{tag}.bed"
windows.loc[select].to_csv(bed,header=False,index=False,sep="\t")
target=out/f"{tag}.tsv"
assert not target.exists()
print(datetime.now(timezone.utc),tag,"start",len(select),flush=True)
subprocess.run([sys.executable,"-B",str(study/"count_windows.py"),str(bed),str(target),s.bam],check=True)
measured=pd.read_table(target,header=None)
assert np.array_equal(measured.iloc[:,:3].to_numpy(),windows.loc[select].to_numpy())
print(datetime.now(timezone.utc),tag,"recovered",measured[3].sum())
