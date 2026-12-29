"""Verify historical SciPy stopping decisions, separately from R fitting.

Run with the astra Python from research/R. The comparison starts with
archived DNA measurements and original arrays. It cannot establish the
raw DNA reconstruction. No archived code executes in the source directory.
"""
import ast
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys
from time import monotonic
import tempfile

import numpy as np
import pandas as pd
import scipy
import pyarrow as pa

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
R = Path.cwd().parent
ROOT = R/"investigations"
P = ROOT/"polycomb/results"
B = P/"rebalance"
I = ROOT/"inside_genes/results"
A = ROOT/"acquisition/results"
RNA = ROOT/"rna/tables"
original = ROOT/"four_dna"
review = Path("verification/dna/replay_49")
ARMS = ["lowM_lowK","lowM_highK","highM_lowK","highM_highK"]
COLS = [f"{k}{j}" for j in range(16) for k in "TMH"]
jobs = ["genes_original","main_original","main_dna","main_squares",
        "genes_dna","genes_squares","sides_dna","sides_squares",
        "remote_dna","remote_squares","remote_tri","remote_rna","body_dna",
        "solo_dna","nearby_dna"]

def digest(file):
    with open(file,"rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def copied(source,functions=None,constants=()):
    target = T/source.name
    shutil.copyfile(source,target)
    tree = ast.parse(target.read_bytes())
    if functions is not None:
        tree.body = [f for f in tree.body if
            (isinstance(f,ast.FunctionDef) and f.name in functions) or
            (isinstance(f,ast.Assign) and isinstance(f.targets[0],ast.Name) and f.targets[0].id in constants)]
        assert len(tree.body)==len(functions)+len(constants)
    print(source,digest(target),flush=True)
    exec(compile(tree,str(target),"exec"),globals())

def replay(task):
    global T
    T = Path(tempfile.mkdtemp(prefix=f"four_{task}_",dir=os.environ["TMPDIR"]))
    print("SciPy",scipy.__version__,"pandas",pd.__version__,"NumPy",np.__version__)
    copied(P.parent/"code/cross_design.py")
    copied(original/"inputs.py",["read","save","roster"])
    copied(original/"match.py",["data","measurements","expression","design","partition","adjustment","fit"],
           ["ANALYSES","GENE_COMMON","TRAIN","HELD"])
    assert task in jobs
    shutil.copyfile(original/"results/tile.parquet",T/"tile.parquet")
    case,model=task.split("_")
    if case in ("solo","nearby"):
        fit("sides",model,subset=case)
    else:
        fit(case,model)
    fields = ["rotation","split","fold","train","without_S8","error","n_terms","rank",
              "iterations","converged","status","message","bfgs_success","bfgs_status","bfgs_message","n_refine"]
    a=read(T/f"{task}_fits.tsv.gz")
    b=read(original/"results"/f"{task}_fits.tsv.gz")
    compare=[]
    for f in fields:
        different=~(a[f].eq(b[f])|(a[f].isna()&b[f].isna()))
        compare.append(dict(name=task,field=f,n=len(a),different=int(different.sum())))
    a.to_csv(review/f"{task}.tsv.gz",sep="\t",index=False,na_rep="NA",float_format="%.13g")
    pd.DataFrame(compare).to_csv(review/f"{task}_summary.tsv",sep="\t",index=False)
    print("Replayed",len(a),"fits",sum(s["different"] for s in compare),"diagnostic differences",flush=True)
    return 0

def run_task(task):
    with (review/f"{task}.log").open("w") as log:
        child = subprocess.run([sys.executable,"-B",__file__,task],stdout=log,stderr=subprocess.STDOUT)
    print(task,"exit",child.returncode,flush=True)
    return child.returncode

if __name__=="__main__":
    review.mkdir(exist_ok=True)
    if len(sys.argv)>1:
        sys.exit(replay(sys.argv[1]))
    selected=os.environ.get("BAP1_REPLAY_49","").split() or jobs
    with ThreadPoolExecutor(int(os.environ.get("BAP1_REPLAY_WORKERS","3"))) as pool:
        outcomes=list(pool.map(run_task,selected))
    if any(outcomes):
        raise SystemExit("One or more replays failed. See the individual logs.")
    table=pd.concat([pd.read_csv(review/f"{job}_summary.tsv",sep="\t") for job in jobs])
    print(table.groupby("field")[["n","different"]].sum())
    table.to_csv(review/"summary.tsv",sep="\t",index=False)
    assert not table.different.any()
