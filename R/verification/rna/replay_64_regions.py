"""Astra Python -B from research/R. Isolate and trace the two random ATAC analyses.

The original left tables and a seed. The observed strings and random indices
are from a fresh run of the archived code, not stored historical assignments.
"""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd

study = Path("../reviews/opus_audit/atac_counts/code")
dest = Path("verification/rna/iterations/64_regions")
dest.mkdir(exist_ok=False)
mirror = np.random.default_rng(20261219)
checks = []
nulls = {}

def capture(values,axis):
    env = namespace
    length = env["size"]//1_000_000
    ids = mirror.choice(len(env["allf"]),size=values.shape,replace=True)
    assert np.array_equal(env["allf"][ids], values)
    signature = hashlib.sha256(np.asarray(ids,dtype="<i4").tobytes()).hexdigest()
    n = values.shape[1]
    checks.append((length,n,len(ids),ids.size,signature))
    medians = np.median(values,axis=axis)
    nulls[f"Mb{length}_n{n}"] = medians
    return medians

def code(program):
    text = (study/program).read_text()
    line = "R = Path(__file__).resolve().parents[1] / 'results'"
    assert text.count(line) == 1
    return text.replace(line,"R = destination")

s = code("regional_scan.py")
assert s.count("np.median(rng.choice(") == 1
s = s.replace("np.median(rng.choice(","capture(rng.choice(")
namespace = dict(destination=dest,capture=capture)
exec(compile(s,"regional_scan.py","exec"),namespace)
pd.DataFrame(checks,columns=["size_mb","n","draws","indices","sha256"]).to_csv(
    dest/"draws.tsv",sep="\t",index=False)
np.savez_compressed(dest/"nulls.npz",**nulls)
keys = ["Peak_Chr","Peak_Start","Peak_End","bin","sig","up","dn"]
namespace["d"][keys].to_csv(dest/"one_mb_assignments.tsv.gz",index=False,sep="\t")
print("Total indices checked",sum(record[3] for record in checks),flush=True)

namespace = dict(destination=dest)
exec(compile(code("mate_check.py"),"mate_check.py","exec"),namespace)
picked = pd.concat([pd.DataFrame(dict(set=name, rid=x.index.to_numpy())) for name,x in namespace["sets"].items()])
picked.to_csv(dest/"selected_peaks.tsv",sep="\t",index=False)
pd.DataFrame(namespace["regions"],columns=["set","chr","start","end"]).to_csv(dest/"regions.tsv",sep="\t",index=False)
print("Selected queries",len(namespace["regions"]))
