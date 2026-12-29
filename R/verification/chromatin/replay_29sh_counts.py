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
import json

bits = np.dtype(dict(names=["left","span","ch","mapq","fwd_r1"],
    formats=["<u4","<u2","u1","u1","u1"], offsets=[0,4,6,7,8],itemsize=12))
auto = [f"chr{j}" for j in range(1,20)]
lengths = pd.read_csv(str(work/"reference_data/mm10.fa.fai"),sep="\t",header=None,index_col=0)[1].to_dict()
args = dict(json=json,TAB=study/"results",PUBLIC=public,TARGET=1500000,DT=bits,AUTO=auto,LENGTHS=lengths,
    WIDTH=10000,read=lambda f:pd.read_csv(f,sep="\t"),
    hash_file=lambda path:hashlib.sha256(path.read_bytes()).hexdigest())

r1 = original("code/shipman_recount.py",["rates"])
check = original("code/shipman_both.py",["counts","genomic"])
control = original("code/shipman_controls.py",["counts"])
r1.update(args,write=lambda x,path:None)
check.update(args)
control.update(args, FLAGS={"proper":0,"mq3":3,"mq30":30})
raw = r1["rates"](manifest,grid)
hard, _ = check["counts"](grid,public)
full, _ = check["counts"](grid,public/"full",available=True)
alternative = control["counts"](grid)
values = {}
for kind,panel in [("hard",hard),("full",full)]:
    for (rule,name,j),x in panel.items():
        if kind=="hard":
            np.testing.assert_array_equal(x,raw[rule,name,j])
            if rule!="dedup": np.testing.assert_array_equal(x,alternative[rule,name][:,j-1])
        values[f"{kind}_{rule}_{name}_{j}"] = x
for (rule,name),v in alternative.items():
    if rule=="proper":
        for i in range(3): values[f"hard_{rule}_{name}_{i+1}"] = v[:,i]
save("observed_counts", **values)
print("source vectors",len(values))

# The earlier single-precision assignment remains separate. Its first
# comparison failure was in the later public subset check.
rows = []
source = samples("QuiKO")
for region in ["intergenic","no_islands","all"]:
    d = grid[grid.valid & tested["regions"](region,grid)]
    for selector in marks:
        other = next(name for name in marks if name!=selector)
        matched = d[source[other]].mean(axis=1).to_numpy()
        for idx,gsm in enumerate(source[selector],1):
            signal = d[gsm].to_numpy()
            raw = dict(assignment=signal,control=matched,quintile=pd.qcut(matched,5,labels=False,duplicates="drop"))
            for method in ["adjusted","nearby","gc","unadjusted"]:
                w = tested["weight_extremes"](d,signal,matched,method)
                raw[method+"_high"], raw[method+"_low"] = w
                for flag in ("mq30","mq3","dedup"):
                    keys = [(flag,mark,j) for mark in ("input","H3K36me3") for j in (1,2,3)]
                    y = np.column_stack([hard[k][d.index] for k in keys])
                    h,l,coef,omitted = tested["effects"](d,w,y)
                    delta = coef[3:].mean()-coef[:3].mean()
                    rows.append(dict(region=region,selector=selector,rep=idx,match=method,filter=flag,
                                   earlier=delta))
            save("float32_"+region+"_"+selector+"_"+str(idx),**raw)
outcomes = pd.DataFrame(rows)
outcomes.to_csv(out/"earlier_contrasts.tsv",sep="\t",index=False)
registered = pd.read_csv(study/"results/shipman_input_effects.tsv",sep="\t")
paired = outcomes.merge(registered[registered.IP=="resampled"],on=["region","selector","rep","match","filter"],
                        validate="1:1",sort=False)
print(paired[~np.isclose(paired.earlier,paired.effect,atol=1e-8,rtol=1e-7)].iloc[0].to_string())

