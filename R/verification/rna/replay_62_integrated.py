"""Run from research/R in astra with python -B verification/rna/replay_62_integrated.py.
Read the independent historical programs. Save observations without altering
their numbers. Both output roots are redirected before any invocation.
"""
from pathlib import Path
import hashlib, inspect, os, sys
import numpy as np
import pandas as pd

research = Path("..").resolve()
study = research/"reviews/integrated"
out = Path(os.environ.get("DNA_REPLAY", "verification/rna/iterations/62_integrated")).resolve()
out.mkdir(exist_ok=False, parents=True)
os.environ.update(RESEARCH=str(research), WORK=os.environ.get("BAP1_WORK", "/data2/codex/work"),
                  REPOS=os.environ.get("BAP1_REPOS", "/data2/codex/repos"), JOBLIB_MULTIPROCESSING="0")
sys.path[0:0] = [str(research/"code/core"), str(study)]
sys.dont_write_bytecode = True
import pool_checks as pools
pools.HERE = out
import sampling
assert sampling.HERE == out
for mod, log in [(pools, "pool_deletion"), (sampling, "sampling")]:
    path = Path(mod.__file__)
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    assert sha in (research/f"logs/integrated_{log}.log").read_text()
    print(path, sha, flush=True)

normal_read = pools.read
normal_write = pools.write
def write(data, path, **kwargs):
    assert path.parent == out
    data.to_csv(out/("raw_"+path.name), sep="\t", index=False, float_format="%.17g")
    normal_write(data, path, **kwargs)
    assert path.read_bytes() == (study/path.name).read_bytes(), path.name
    print("Identical archived file", path.name, flush=True)

def read(path, **kwargs):
    if path.name == "matched_reference_levels.tsv":
        path = study/path.name
    return normal_read(path, **kwargs)

pools.write = sampling.write = write
sampling.read = read
records, cross, raw = [], {}, {}
def capture(label, **values):
    for field, z in values.items():
        a = np.asarray(z)
        if a.dtype.kind in "biu":
            a = a.astype("<i4")
        else:
            a = a.astype("<f8")
            a[np.isnan(a)] = -9.22e30
            a[a == 0] = 0.
        digest = hashlib.sha256(a.tobytes(order="F")).hexdigest()
        records.append([label, field, a.size, digest])

def observe(stage, d):
    if stage == "grid":
        frame = d["frame"]
        capture("windows", chrom=frame.chr.to_numpy(), start=frame.start.to_numpy().astype(int),
                pooled=d["marks"], KR=d["K"] & ~d["L"], Ac=d["L"] & ~d["K"])
        for name, frame in zip(["T","H","M"],d["totals"]):
            for j in range(16):
                capture("windows", **{name+str(j):frame[:,j]})
        j, a, y, v, n, b, f, samples = d["data"]
        capture("background", window=j, pos=f.pos0.to_numpy().astype(int), nuc=n, em=b)
        cross["background_design"] = a
    elif stage == "raw":
        label = "rescreen"+str(1+len(raw))
        capture(label, gain=np.flatnonzero(d["a"]), selected=d["ix"], KR=d["case"],
                bins=d["k"], strata=d["b"], frequencies=d["freq"], mass=d["mass"], weights=d["w"],
                p12=d["early"], adult=d["adult"], test=d["test"])
        raw[label] = d["ix"]
    elif stage == "slopes":
        label = "rescreen"+str(len(raw))+"_"+str(d["depth"])
        capture(label, normal=d["normal"], screen=np.flatnonzero(d["mask"]), response=d["Z"])
        cross[label] = d["fit"]
    elif stage == "split":
        f = d["f"]
        capture("strand_panel", chrom=d["c"], pos=f.pos0.to_numpy().astype(int), tail=d["t"],
                background=d["b"], partition=d["split"], gain=f[["gain11","gain12","gain21","gain22"]].to_numpy(),
                evo_depth=d["n"], em_depth=d["deep"])
        cross["design"] = d["a"]
    elif stage == "fit":
        label = d["label"]+"_"+d["key"]+"_"+d["code"]
        capture(label, sites=np.flatnonzero(d["ok"]), response=d["resp"], evo=d["loc"], em=d["r"])
        cross[label] = d["coef"]

def probe(module, fn, changes):
    source = inspect.getsource(getattr(module, fn))
    for pattern, stage in changes:
        assert source.count(pattern) == 1
        indent = pattern[:len(pattern)-len(pattern.lstrip())]
        source = source.replace(pattern, indent+"observe('"+stage+"',locals())\n"+pattern)
    module.observe = observe
    exec(compile(source, "<observation in "+fn+">", "exec"), module.__dict__)

probe(pools, "run", [("    records=[]", "grid")])
probe(pools, "raw", [("    fields=['T','H','M']", "raw")])
probe(pools, "slopes", [("        out['n'+str(depth)]", "slopes")])
probe(sampling, "results", [("    masks={'target'", "split"),
                            ("            estimates.append(coef)", "fit")])
pools.run()
sampling.fixed_support()
# The first recorded attempt lacks the product import. Its exact source
# is absent. Recreate just this failure and preserve the successful run.
product = sampling.product
del sampling.product
try:
    sampling.results()
except NameError as exc:
    assert exc.name == "product"
    print("Recreated missing import", str(exc), flush=True)
else:
    raise RuntimeError("Expected the recorded missing import")
finally:
    sampling.product = product
sampling.results()
df = pd.DataFrame(records, columns=["comparison","field","n","sha256"])
assert len(df[df.comparison.eq("strand_panel")]) == 16
assert df.duplicated().sum() == 8
df.drop_duplicates().to_csv(out/"digests.tsv",sep="\t",index=False)
np.savez_compressed(out/"models.npz", **cross)
assert len(raw) == 40 and len(cross) == 2+80+272
print("Raw and printed files, input checks and coefficient matrices saved", out, flush=True)
