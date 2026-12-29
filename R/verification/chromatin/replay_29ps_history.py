"""Run only the two archived failures in private copies. Their
in-memory, pre-failure estimates were not written in the original
study. Set BAP1_POSITION_REPLAY and an existing private TMPDIR."""
from pathlib import Path
import hashlib
import inspect
import os
import subprocess
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, W, P, R

results=Path(os.environ["BAP1_POSITION_REPLAY"])/("earlier"+os.environ.get("BAP1_POSITION_SUFFIX",""))
results.mkdir(exist_ok=False)
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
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
import traceback,types
for step,name in enumerate(("position_scales.py","with_names.py")):
    path=P/"earlier/position_scales"/name
    source=path.read_bytes()
    print(path,hashlib.sha256(source).hexdigest(),flush=True)
    module=types.ModuleType("attempt")
    exec(compile(source,str(path),"exec"),module.__dict__)
    try:
        module.run()
    except (TypeError,AssertionError) as why:
        traceback.print_exc()
        frame=why.__traceback__
        while frame.tb_next: frame=frame.tb_next
        ctx=frame.tb_frame.f_locals
        print("last attempt",ctx["method"],ctx["info"],ctx["n"],len(ctx["h"]),flush=True)
        if step==0:
            assert type(why)==TypeError and "multiple values for keyword argument 'selected'" in str(why)
            first=pd.DataFrame([dict(**ctx["info"],**ctx["a"],
                      selected_gap=ctx["w"][ctx["h"],0]@(ctx["chosen"][ctx["h"]]-ctx["chosen"][ctx["l"]]))])
            first.to_csv(results/"first.tsv",sep="\t",index=False)
        else:
            assert type(why)==AssertionError and len(ctx["h"])!=ctx["n"]
            print("lost genes",set(ctx["x"].id)-set(ctx["x"].id.to_numpy()[ctx["h"]]),flush=True)
            for k in ("stats","support","records","weights_out"):
                q=pd.concat(ctx[k],ignore_index=True) if k in ("records","weights_out") else pd.DataFrame(ctx[k])
                q.to_csv(results/(k+".tsv.gz"),sep="\t",na_rep="NA",index=False)
                print(k,q.shape,flush=True)
    else: raise RuntimeError("Missing earlier error")

