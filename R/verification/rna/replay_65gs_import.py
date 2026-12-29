"""Reproduce the original read_csv argument failure without writing to the source tree.
From research/R use python -B verification/rna/replay_65gs_import.py in astra.
"""
from pathlib import Path
import pandas as pd
log=Path("../reviews/opus_audit/gst_scale/logs/count_peaks_attempt1_failed.log").read_text()
source=Path("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt")
assert 'quote=""' in log and source.is_file()
try:
    pd.read_csv(source,sep="\t",quote="",low_memory=False)
except TypeError as err:
    assert str(err) in log
    print("Initial stop:",type(err).__name__,str(err))
else:
    raise AssertionError("Recorded error did not recur")
d=pd.read_csv(source,sep="\t",quoting=3,low_memory=False,usecols=["seqnames"])
inside=d.seqnames.isin([f"chr{i}" for i in range(1,20)])
print(len(d),"windows",int(inside.sum()),"autosomal",int((~inside).sum()),"omitted")
print(d.loc[~inside,"seqnames"].value_counts().to_string())
