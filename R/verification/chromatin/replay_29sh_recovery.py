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

import traceback
current = original("code/shipman_controls.py",["background","brain","match","thresholds","counts"])
current.update(args, EXTERNAL=work/"retained/polycomb/matlik",FLAGS={"proper":0,"mq3":3,"mq30":30})
rejected = original("earlier/shipman_controls_float32.py",["background"])
brain = current["brain"](grid)
print("Retained brain inputs",list(brain),flush=True)
try:
    rejected["background"](brain.to_numpy(),grid)
except AssertionError:
    traceback.print_exc()
else:
    raise RuntimeError("Single-precision failure was not reproduced")
# Preserve the failing call above. For downstream consequences only,
# keep the earlier accumulator but collect the residuals after failure.
text = (study/"earlier/shipman_controls_float32.py").read_text()
legacy_node = next(node for node in ast.parse(text).body if isinstance(node,ast.FunctionDef)
                   and node.name=="background")
legacy = ast.get_source_segment(text,legacy_node)
old_assert = "np.testing.assert_allclose(h[pos[i]],y[choose].mean(axis=0),atol=1e-7)"
assert legacy.count(old_assert)==1
comparison = legacy.replace(old_assert,"tests.append((chrom, i, h[pos[i]],y[choose].mean(axis=0)))")
scope = dict(np=np,tests=[])
exec(compile(comparison,"post_failure_accumulator","exec"),scope)
bg = current["background"](brain.to_numpy(),grid)
previous = scope["background"](brain.to_numpy(),grid)
print("Average grid dimensions",brain.shape,"legacy minimum flank",np.nanmin(previous),flush=True)
x = grid[grid.valid & grid.intergenic_far].copy().reset_index()
loc = x["index"].to_numpy()
y = brain.to_numpy()[loc]
visibility = (y / np.median(y,axis=0)).mean(axis=1)
save("brain",raw=brain.to_numpy(),flanks=bg,earlier=previous,visibility=visibility,rows=loc)
all_data = current["counts"](grid)
signals = {f"{g}_{k}":grid[ids].to_numpy(float) for g in ("Parental","QuiKO") for k,ids in samples(g).items()}
center = {k:sig[loc] for k,sig in signals.items()}
for key,v in all_data.items(): center["_".join(key)] = v[loc]
center["unrelated_input"] = y
broad = {"unrelated_input":bg[loc]}
for key in ["QuiKO_H3K27me3","QuiKO_H3K36me3","Parental_H3K36me3"]:
    broad[key] = current["background"](signals[key],grid)[loc]
for key in ("input","H3K36me3"):
    broad["mq3_"+key] = current["background"](all_data["mq3",key],grid)[loc]
available = np.isfinite(np.column_stack(list(broad.values()))).all(axis=1)
save("flank_profiles",ok=available,**broad)
for selector in marks:
    alt = next(name for name in marks if name!=selector)
    other = center["QuiKO_"+alt].mean(axis=1)
    for index in (0,1):
        label = f"{selector}_{index+1}"
        assign = center["QuiKO_"+selector][:,index]
        select = current["match"](x,assign,other)
        high,low = select(available)
        save("flanks_"+label,high=high,low=low)
        for flag in ("proper","mq3","mq30"):
            control = center[flag+"_input"]
            for held in range(3):
                fields = {}
                for method,keep,extra in current["thresholds"](np.delete(control,held,axis=1),visibility):
                    a,b = select(keep,extra)
                    fields[method+"_keep"]=keep
                    fields[method+"_high"]=a
                    fields[method+"_low"]=b
                    if extra is not None: fields[method+"_extra"]=extra
                save(f"recovery_{label}_{flag}_{held+1}",**fields)
        print(label,"all recovery rules captured",flush=True)

