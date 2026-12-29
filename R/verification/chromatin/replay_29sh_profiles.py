# Preserve original arithmetic only for the independent verification.
# Run from research/R with the installed astra Python and no bytecode.
from pathlib import Path
import ast
import hashlib
import os
import numpy as np
import pandas as pd
from scipy.stats import t
import scipy.stats as st

study = Path("../investigations/polycomb")
work = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
public = work/"retained/polycomb/assay_controls"
out = Path("verification/chromatin/shipman_replay")
out.mkdir(parents=True, exist_ok=True)

def original(file, functions):
    path = study/file
    data = path.read_bytes()
    print("Original functions", path, hashlib.sha256(data).hexdigest(), functions)
    nodes = [d for d in ast.parse(data).body if isinstance(d, ast.FunctionDef) and d.name in functions]
    assert len(nodes) == len(functions)
    scope = dict(np=np, pd=pd, st=st, t=t)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"), scope)
    return scope

def save(name, **columns):
    target = out/(name+".npz")
    if target.exists():
        with np.load(target) as prev:
            assert set(prev.files)==set(columns)
            for key in prev.files:
                np.testing.assert_array_equal(prev[key], columns[key], err_msg=name+" "+key)
        return
    np.savez_compressed(target, **columns)

grid = pd.read_parquet(public/"regions.parquet", use_threads=False)
manifest = pd.read_csv(study/"results/shipman_sources.tsv",sep="\t")
marks = ["H3K27me3","H3K9me3"]
targets = ["H3K36me3","H3K36me2"]
tested = original("code/shipman_test.py", ["regions","weight_extremes","effects","summarize"])
def samples(group):
    rows = manifest[manifest.condition==group]
    return {k:v.sort_values("rep").gsm.to_list() for k,v in rows.groupby("mark")}

for region in ["intergenic","no_islands","all"]:
    x = grid[grid.valid & tested["regions"](region,grid)]
    for group in ["QuiKO","QKO","Parental"]:
        names = samples(group)
        values = {k:x[v].to_numpy(float) for k,v in names.items()}
        for index in marks:
            ctrl = next(k for k in marks if k!=index)
            other = values[ctrl].mean(axis=1)
            for j in range(2):
                signal = values[index][:,j]
                ident = f"{region}_{group}_{index}_{j+1}"
                low, high = np.quantile(signal,[.1,.9])
                d = dict(row0=x.index.to_numpy(), limits=np.array([low,high]),
                         high=signal>=high, low=signal<=low)
                f = pd.DataFrame(dict(chrom=x.chrom, genic=x.genic, local=x.start//2_000_000))
                for key,z,k in [("gc_bin",x.gc,10),("cpg_bin",x.n_cpg,5),("other",other,5)]:
                    code, edge = pd.qcut(z,k,labels=False,duplicates="drop",retbins=True)
                    f[key] = np.asarray(code)
                    d[key] = np.asarray(code)
                    d[key+"_edges"] = edge
                for method, g in [("unadjusted",[]),("gc",["chrom","gc_bin","cpg_bin","genic"]),
                           ("adjusted",["chrom","gc_bin","cpg_bin","genic","other"]),
                           ("nearby",["chrom","local","gc_bin","genic"])]:
                    w = tested["weight_extremes"](x,signal,other,method)
                    d[method+"_high"], d[method+"_low"] = w
                    d[method+"_stratum"] = f.groupby(g).ngroup().to_numpy() if g else np.zeros(len(f),dtype=int)
                    for target in targets:
                        val = values[target]
                        for label,v in [(target,val),(target+"_cap995",np.minimum(val,np.quantile(val,.995,axis=0)))]:
                            h,l,z,delete = tested["effects"](x,w,v)
                            d[method+"_"+label] = np.vstack((h,l,z,delete))
                save(ident, **d)
                print(ident,len(x),flush=True)

