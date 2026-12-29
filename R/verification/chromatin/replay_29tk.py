"""Fresh replay of the middle and extended panels. Requires private
BAP1_UB_REPLAY from 29c19 and BAP1_MP_REPLAY from 29mp04, set
BAP1_TRI_REPLAY to a new directory. Run BAP1_TRI_STEP initial and all.
"""
from pathlib import Path
import hashlib
import inspect
import os
import subprocess
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, W, P, R

out=Path(os.environ["BAP1_TRI_REPLAY"])
prior=Path(os.environ["BAP1_MP_REPLAY"])/"all"
stage = os.environ["BAP1_TRI_STEP"]
ub = Path(os.environ["BAP1_UB_REPLAY"])
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
out.mkdir(exist_ok=True)
results = out/(stage+os.environ.get("BAP1_TRI_SUFFIX",""))
results.mkdir(exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts me1_sides gene_sets_masks "
    "me1_fingerprint me1_forecast me1_condition condition_counts me1_within me1_blocks "
    "window_rna window_rna_test  "
    "specificity_panel gene_timing "
    "coding_joint me1_predictors me1_prediction tri_positions tri_prediction tri_within within_orientation within_influence within_mask within_contribution side_contribution")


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
replace("me1_predictors",[("from mask_intervals import Hidden,get_mask","")])
replace("within_mask",[("from mask_quantify import PANEL,SCOPES,LABELS,MODES,position,source",""),
    ("from mask_effects import matrix","")])
path = scratch/"gene_sets_masks.py"
path.write_text("\n".join(s for s in path.read_text().splitlines() if s.startswith("LOCI=")))

import common
read_input = common.read



def read(path,**kwargs):
    key = Path(path).name
    if (results/key).is_file():
        path = results/key
    elif stage=="all" and (prior/key).is_file():
        path=prior/key
    elif "_ub_" in key and key.startswith(("coding_","me1_blocks_","side_")):
        path = ub/key
    return read_input(path,**kwargs)


def write(tbl,path,**kwargs):
    target = results/Path(path).name
    assert not target.exists() and target.name.startswith(("tri_","within_orientation_"))
    tbl.to_csv(target,sep="\t",na_rep="NA",index=False,**kwargs)
    print("isolated",target.name,tbl.shape,flush=True)


common.read = read
common.write = write
import me1_within
import me1_predictors as features
import me1_prediction as prediction

import tri_prediction as tri
import tri_within as within
import within_orientation as orient
if stage=="all":
    orient.run(stage)
records=[]
original=tri.held
def capture(u,fields,y,w,chrom):
    context=inspect.currentframe().f_back.f_locals
    key=context["key"]
    name=context["name"]
    fit=original(u,fields,y,w,chrom)
    i=len(records)
    records.append(dict(index=i,**key,model=name,predictors=",".join(fields)))
    fit[0].astype("<f8").tofile(results/f"{i}.pred")
    if name=="core":
        frame=context["d"]
        frame[["id","chrom"]+(["block"] if "block" in frame else [])].assign(
          observed=y,weight=w,baseline=fit[1]).to_csv(results/f"{i}.tsv.gz",sep="\t",index=False)
    return fit
tri.held=capture
tri.run(stage)
pd.DataFrame(records).to_csv(results/"predictions.tsv",sep="\t",index=False)
fits=[]
original_fit=within.balanced
def capture_fit(d,h,l,x):
    ctx=inspect.currentframe().f_back.f_locals
    key=ctx["tag"]
    i=len(fits)
    w,info=original_fit(d,h,l,x)
    fits.append(dict(index=i,**key,n=len(h),terms=",".join(x.columns)))
    np.stack([h,l]).astype("<i4").tofile(results/f"{i}.pair")
    w[h,0].astype("<f8").tofile(results/f"{i}.mass")
    return w,info
within.balanced=capture_fit
within.run(stage)
pd.DataFrame(fits).to_csv(results/"fit_indices.tsv",sep="\t",index=False)

