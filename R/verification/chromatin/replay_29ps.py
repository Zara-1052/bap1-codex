"""Obtain missing normal and all positional comparison references.
Use a new BAP1_POSITION_REPLAY, the earlier isolated 29c19, 29ms,
29mp04 and 29tk03 roots and a private TMPDIR. The initial branch
already has retained tables, hence no new run of that branch.
"""
from pathlib import Path
import hashlib
import inspect
import os
import subprocess
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, W, P, R

out=Path(os.environ["BAP1_POSITION_REPLAY"])
ori=Path(os.environ["BAP1_TRI_REPLAY"])/"all"
marker=Path(os.environ["BAP1_MARKER_REPLAY"])/"counts"
prior=Path(os.environ["BAP1_MP_REPLAY"])/"all"
stage = os.environ["BAP1_POSITION_STEP"]
ub = Path(os.environ["BAP1_UB_REPLAY"])
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
out.mkdir(exist_ok=True)
results = out/(stage+os.environ.get("BAP1_POSITION_SUFFIX",""))
results.mkdir(exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts me1_sides gene_sets_masks "
    "me1_fingerprint me1_forecast me1_condition condition_counts me1_within me1_blocks "
    "window_rna window_rna_test  "
    "specificity_panel gene_timing "
    "coding_joint me1_predictors me1_prediction tri_positions tri_prediction tri_within within_orientation within_influence within_mask within_contribution side_contribution "
    "within_adjusted pair_shares position_marks")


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
    elif (ori/key).is_file():
        path=ori/key
    elif (marker/key).is_file():
        path=marker/key
    elif stage=="all" and (prior/key).is_file():
        path=prior/key
    elif "_ub_" in key and key.startswith(("coding_","me1_blocks_","side_")):
        path = ub/key
    return read_input(path,**kwargs)


def write(tbl,path,**kwargs):
    target = results/Path(path).name
    assert not target.exists() and target.name.startswith(("pair_shares_","within_adjusted_","position_marks_"))
    tbl.to_csv(target,sep="\t",na_rep="NA",index=False,**kwargs)
    print("isolated",target.name,tbl.shape,flush=True)


common.read = read
common.write = write
import position_marks
import within_adjusted
import pair_shares
if stage=="all":
    within_adjusted.run("all")
    pair_shares.run("all")
    # Redirect the verifier's input resolution and all output files.
    script=P/"code/pair_verify.R"
    print(script,hashlib.sha256(script.read_bytes()).hexdigest(),flush=True)
    code=script.read_text()
    target='read.delim(file.path(root,path),check.names=FALSE)'
    assert code.count(target)==1 and code.count("write.table(")==1
    code=code.replace(target,"""{
       basedirs <- c(root,Sys.getenv("POSITION_PRIOR"),Sys.getenv("BAP1_UB_REPLAY"),
                     Sys.getenv("POSITION_SOURCE"))
       options <- file.path(basedirs,path)
       file <- options[file.exists(options)][1L]
       stopifnot(!is.na(file))
       read.delim(file,check.names=FALSE)
    }""")
    code=code.replace('root <- file.path(Sys.getenv("PC"),"results")',
                      'root <- Sys.getenv("POSITION_CHECK")')
    assert 'file.path(Sys.getenv("PC"),"results")' not in code
    copy=results/script.name
    copy.write_text(code)
    process=subprocess.run([W/"environments/mariner_env/bin/Rscript",copy,"all"],capture_output=True,text=True,
       env={**os.environ,"POSITION_PRIOR":str(ori),"POSITION_SOURCE":str(P/"results"),"POSITION_CHECK":str(results)})
    print(process.stdout,process.stderr,flush=True)
    assert not process.returncode
if stage in ("all","normal"):
    position_marks.run(stage)
else:
    raise ValueError(stage)

