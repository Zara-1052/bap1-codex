"""Isolated paper-candidate profiles with the additional ub readouts.
Run from research/R in astra, using BAP1_MP_REPLAY, BAP1_MP_STEP=paper
and the existing BAP1_UB_REPLAY. Use generated site rows and the
historical held predictions to check outputs independently.
"""
from pathlib import Path
import hashlib
import inspect
import os
import subprocess
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, W, P, R

out = Path(os.environ["BAP1_MP_REPLAY"])
stage = os.environ["BAP1_MP_STEP"]
ub = Path(os.environ["BAP1_UB_REPLAY"])
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
out.mkdir(exist_ok=True)
results = out/(stage+os.environ.get("BAP1_MP_SUFFIX",""))
results.mkdir(exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts me1_sides gene_sets_masks "
    "me1_fingerprint me1_forecast me1_condition condition_counts me1_within me1_blocks "
    "window_rna window_rna_test cross_design methyl_groups methyl_readouts methyl_age "
    "specificity_panel specificity k36_sensitivity methyl_tri gene_timing substrate within_mask "
    "paper_examples paper_profile")


def replace(module,subs):
    path = scratch/(module+".py")
    src = path.read_text()
    for a,b in subs:
        assert src.count(a)==1,(module,a)
        src = src.replace(a,b)
    path.write_text(src)


replace("fragment_quant",[("DEST.mkdir(exist_ok=True)","assert DEST.is_dir()")])
replace("specificity_panel",[("FOLDER.mkdir(exist_ok=True)","assert FOLDER.is_dir()")])
replace("me1_blocks",[("from mask_intervals import Hidden,get_mask","")])
replace("gene_timing",[("from laas_windows import trap_scores","")])
replace("within_mask",[("from mask_quantify import PANEL,SCOPES,LABELS,MODES,position,source",""),
    ("from mask_effects import matrix",""),("from within_influence import assignments","")])
path = scratch/"gene_sets_masks.py"
path.write_text("\n".join(s for s in path.read_text().splitlines() if s.startswith("LOCI=")))

import common
read_input = common.read


def read(path,**kwargs):
    key = Path(path).name
    if (results/key).is_file():
        path = results/key
    elif "_ub_" in key and key.startswith(("coding_","gene_fragment_","side_")):
        path = ub/key
    return read_input(path,**kwargs)


def write(tbl,path,**kwargs):
    target = results/Path(path).name
    if target.name=="methyl_disjoint_genes.tsv" and target.is_file():
        assert target.read_text()==tbl.to_csv(None,sep="\t",na_rep="NA",index=False,**kwargs)
        return
    assert not target.exists() and target.name.startswith("paper_")
    tbl.to_csv(target,sep="\t",na_rep="NA",index=False,**kwargs)
    print("isolated",target.name,tbl.shape,flush=True)


common.read = read
common.write = write
import fragment_quant as fq
previous = fq.DEST


class LocalCounts:
    def __truediv__(self,filename):
        if (previous/filename).is_file():
            return previous/filename
        return ub/"raw_counts"/filename


fq.DEST = LocalCounts()


import paper_examples as loci
import paper_profile
# Keep the native per-track measurements supplied in the original
# normalized source. Recompute every site-level comparison from them.
loci.generate()
for mark in ("me1","adult","early","ac","normal","ub"):
    loci.readouts(mark)
paper_profile.run("initial")
paper_profile.run("all")

