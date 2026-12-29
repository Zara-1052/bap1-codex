"""Isolated comparator for the archived optional branches of valleys/fragments.py.

The lab ubiquitin and two full-assembly arms were present in the programs.
Only base and me1 had archived output. Load only the named functions and
constant literals. No original module is imported or run as a script.
"""
import ast
from pathlib import Path
from functools import lru_cache
from itertools import combinations, product
import hashlib
import numpy as np
import pandas as pd
from scipy.stats import t

src = Path("../investigations")
TAB = src / "valleys/results"
dest = Path("verification/external/44n_replay")
dest.mkdir(exist_ok=True)
RAW = dest
hash_file = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

def select(path, functions, constants=()):
    tree = ast.parse(path.read_text())
    nodes = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in functions:
            nodes.append(node)
        if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", "") in constants:
            globals()[node.targets[0].id] = ast.literal_eval(node.value)
    assert len(nodes)==len(functions)
    print(path,hash_file(path),functions,flush=True)
    exec(compile(ast.Module(nodes,type_ignores=[]), str(path), "exec"),globals())

select(src/"fragments/recount.py", ["count_intervals"],["HALF"])
select(src/"development/code/external_contrasts.py", ["interval","test","weights"])
select(src/"valleys/read_support.py", ["read_matrix","sets","library_contrasts"],["FILTER","WIN","WEIGHT"])
anchors = pd.read_csv(src/"ring_dna/results/anchors.tsv.gz",sep="\t",usecols=["panel","row","chrom","center"])
files = pd.read_csv("44_valleys/tables/additional_fragments.tsv",sep="\t")
for rec in files[files.present].itertuples():
    frag = pd.read_parquet(rec.file,columns=["ch","left","span","mapq"],use_threads=False)
    counts = []
    totals = []
    for k in range(1,20):
        idx = anchors.index[anchors.chrom.eq("chr"+str(k))]
        data, n = count_intervals(frag.loc[frag.ch.eq(k)],anchors.center.to_numpy()[idx],3172+k)
        counts.append(pd.DataFrame(data,index=idx))
        totals.append(n)
    depth = pd.DataFrame(totals).sum()
    np.testing.assert_array_equal(depth[FILTER],files.loc[rec.Index,FILTER].to_numpy(float))
    y = pd.concat([anchors,pd.concat(counts).sort_index()],axis=1)
    path = dest/f"{rec.sample}_{rec.assembly}.parquet"
    y.to_parquet(path,compression="zstd",index=False)
    files.loc[rec.Index,"product"] = hash_file(path)
    print(path, len(y), flush=True)

x = pd.read_parquet("/data2/codex/work/retained/ring_dna/properties.parquet",
                    columns=["panel","row","chrom","center","ring_direction"],use_threads=False)
ass = pd.read_parquet(TAB/"fate_assignments.parquet",use_threads=False)
for family, df in files[files.complete_set].groupby("set"):
    y = read_matrix(x,df)
    results = library_contrasts(x,df,y,ass)
    for name,data in zip(["splits","libraries","effects"], results):
        data.to_parquet(dest/f"{family}_{name}.parquet",index=False,compression="zstd")
        print(family,name,len(data),flush=True)
