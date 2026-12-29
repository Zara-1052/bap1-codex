"""Capture numerical assay inputs from the archived definitions, without writes to the study.
Run from research/R with the astra interpreter, PYTHONDONTWRITEBYTECODE=1 and private TMPDIR.
Only the read-only assemble and profile functions are called, never the source run() entry point.
"""
from pathlib import Path
import sys, os
import numpy as np
root = Path("..").resolve()
destination = Path("verification/rna/reference_19e")
destination.mkdir(exist_ok=False)
os.environ.update(RESEARCH=str(root),WORK=str(root.parent/"work"),REPOS=str(root.parent/"repos"))
sys.dont_write_bytecode = True
sys.path[0:0] = [str(root/"investigations/long_genes"),str(root/"code/core")]
from evidence import assemble
from signatures import EXPRESSION, NORMAL, STATES
for label in ("lab100","lab25"):
    genes,assays = assemble(label)
    matrices = {}
    for key,assay in assays.items():
        for field in ("design","matrix","beta","base","change","mean","valid"):
            matrices[key+"__"+field] = getattr(assay,field)
    matrices["genes"] = genes[EXPRESSION+NORMAL+STATES].to_numpy(float)
    np.savez_compressed(destination/(label+".npz"),**matrices)
    (destination/(label+"_ids.txt")).write_text("\n".join(genes.gid)+"\n")
    print(label,len(genes),len(assays),len(matrices),flush=True)
