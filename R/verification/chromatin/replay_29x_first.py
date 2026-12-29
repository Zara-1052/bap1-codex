"""Revisit the first assignment using just the corrected row join. Earlier and refined four-arm fits. Supply a fresh BAP1_CROSS_REPLAY.
Only original read-only sources and fixed measurements enter these
optimizer checks. R reconstructs cohorts and weights independently.
"""
from replay_29_panels import retained_panels,W,P,stage
from pathlib import Path
import os,traceback,inspect,importlib
import pandas as pd
import numpy as np
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
out=Path(os.environ["BAP1_CROSS_REPLAY"])
out=out/"first"
assert out.is_dir()
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts gene_sets_masks mask_intervals "
    "cross_design cross_groups cross_outcomes flat_groups")
def replace(module,old,new):
    path=scratch/(module+".py")
    body=path.read_text()
    assert body.count(old)==1
    path.write_text(body.replace(old,new))
replace("fragment_quant","DEST.mkdir(exist_ok=True)","assert DEST.is_dir()")
replace("mask_intervals","from mask_compare import STORE, verify_indices",
        "import os\nSTORE=Path(os.environ['PCWORK'])/'mask_pairs'")
path=scratch/"gene_sets_masks.py"
path.write_text("\n".join(s for s in path.read_text().splitlines() if s.startswith("LOCI=")))
folder=out
import common
read_os=common.read
def write(table,path,**kwargs):
    name=folder/Path(path).name
    assert not name.is_file()
    table.to_csv(name,index=False,sep="\t",na_rep="NA",**kwargs)
    print("isolated",name.name,table.shape,flush=True)
def read(path,**kwargs):
    name=folder/Path(path).name
    if name.is_file(): path=name
    return read_os(path,**kwargs)
common.read=read
common.write=write

# Earlier weights and the corrected source outcome code isolate
# the effect of fixing the inherited row indices without changing
# the numerical solver. Previous outputs cannot be overwritten.
import cross_outcomes
cross_outcomes.run("primary")

