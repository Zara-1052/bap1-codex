"""Fresh prediction diagnostics using the released gene measurements.
Set BAP1_UB_REPLAY to the 29c19 extension. Use private BAP1_MP_REPLAY
and TMPDIR, then run BAP1_MP_STEP=initial, ub, normal and all in turn.
Only the all stage refits the full optional orientation controls.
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
    "window_rna window_rna_test  "
    "specificity_panel gene_timing "
    "coding_joint me1_predictors me1_prediction")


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
path = scratch/"gene_sets_masks.py"
path.write_text("\n".join(s for s in path.read_text().splitlines() if s.startswith("LOCI=")))

import common
read_input = common.read



def read(path,**kwargs):
    key = Path(path).name
    if (results/key).is_file():
        path = results/key
    elif "_ub_" in key and key.startswith(("coding_","me1_blocks_","side_")):
        path = ub/key
    return read_input(path,**kwargs)


def write(tbl,path,**kwargs):
    target = results/Path(path).name
    assert not target.exists() and target.name.startswith("me1_")
    tbl.to_csv(target,sep="\t",na_rep="NA",index=False,**kwargs)
    print("isolated",target.name,tbl.shape,flush=True)


common.read = read
common.write = write
import me1_within
import me1_predictors as features
import me1_prediction as prediction

if stage=="all":
    me1_within.run(stage)
elif stage!="initial":
    panel = me1_within.inputs("map30",stage)[0]
    panel["first"] = panel.ordinal.eq(1)
    panel["last"] = panel.ordinal.eq(panel.n_full)
    write(panel,f"me1_within_{stage}_data.tsv.gz")
features.build(stage)
prediction.DRAWS.astype("<i4").tofile(results/"draws.bin")
record = []
actual = prediction.held

def held(data,fields,y,w,g):
    context = inspect.currentframe().f_back.f_locals
    key = context["key"]
    label = context["label"]
    fit = actual(data,fields,y,w,g)
    i = len(record)
    record.append(dict(index=i,**key,model=label,n=len(y),predictors=",".join(fields)))
    fit[0].astype("<f8").tofile(results/f"{i}.pred")
    if label=="me1":
        fit[1].astype("<f8").tofile(results/f"{i}.null")
        q = context["d"]
        q[["chrom","id"]+(["block"] if "block" in q else [])].assign(
            observed=y,weight=w).to_csv(results/f"{i}.tsv.gz",sep="\t",index=False)
    return fit

prediction.held = held
prediction.run(stage)
pd.DataFrame(record).to_csv(results/"predictions.tsv",sep="\t",index=False)

def replay_R(older=False):
    path = P/("earlier/me1_verify/me1_verify_initial.R" if older else "code/me1_verify.R")
    print(path, hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    text = path.read_text()
    key = "read.delim(file.path(root,x),check.names=FALSE)"
    assert text.count(key)==1 and text.count("write.table(")==2
    text = text.replace(key,"""{
      file <- file.path(root,x)
      if (!file.exists(file) && grepl("_ub_",x,fixed=TRUE)) file <- file.path(Sys.getenv("BAP1_UB_REPLAY"),x)
      if (!file.exists(file)) file <- file.path(Sys.getenv("MP_SOURCE"),x)
      read.delim(file,check.names=FALSE)
    }""")
    copy = scratch/path.name
    copy.write_text(text)
    dest = results/("earlier" if older else "current")
    dest.mkdir()
    # root is a fresh scratch folder. The read helper selects generated
    # source tables from results while leaving legacy files read-only.
    src = copy.read_text().replace("file <- file.path(root,x)",
          "file <- file.path(Sys.getenv('MP_INPUT'),x)")
    copy.write_text(src)
    (dest/"results").mkdir()
    call = subprocess.run([W/"environments/mariner_env/bin/Rscript",copy,stage],capture_output=True,text=True,
         env={**os.environ,"PC":str(dest),"MP_INPUT":str(results),"MP_SOURCE":str(P/"results")})
    print(call.stdout,call.stderr,flush=True)
    if older:
        assert call.returncode and "undefined columns selected" in call.stderr
    else:
        assert call.returncode==0

if stage=="initial":
    replay_R(True)
if stage in ("initial","all"):
    replay_R()

