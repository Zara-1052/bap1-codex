"""Run in astra Python with BAP1_CONTEXT_REPLAY pointing to a fresh
private directory and BAP1_UB_REPLAY to the retained 29c19 recount.
Only reads the measured study inputs. Keep full-resolution ranks, fits
and extra diagnostics in the isolated comparison directory.
"""
from pathlib import Path
import hashlib
import inspect
import os
import subprocess
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, W, P, R

out = Path(os.environ["BAP1_CONTEXT_REPLAY"])
ub = Path(os.environ["BAP1_UB_REPLAY"])
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
results = out
results.mkdir(exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts me1_sides gene_sets_masks "
    "me1_fingerprint me1_forecast me1_condition condition_counts me1_within me1_blocks "
    "window_rna window_rna_test cross_design methyl_groups methyl_readouts methyl_age "
    "specificity_panel specificity k36_sensitivity methyl_tri gene_timing substrate within_mask "
    "methyl_disjoint methyl_disjoint_test methyl_flank_counts methyl_export laas_predict methyl_tri_checks coding_joint propensity cross_groups k36_overlap mask_intervals")


def replace(module,subs):
    path = scratch/(module+".py")
    src = path.read_text()
    for a,b in subs:
        assert src.count(a)==1,(module,a)
        src = src.replace(a,b)
    path.write_text(src)


replace("fragment_quant",[("DEST.mkdir(exist_ok=True)","assert DEST.is_dir()")])
replace("specificity_panel",[("FOLDER.mkdir(exist_ok=True)","assert FOLDER.is_dir()")])
replace("mask_intervals",[("from mask_compare import STORE, verify_indices",
        "import os\nSTORE=Path(os.environ['PCWORK'])/'mask_pairs'")])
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
    assert not target.exists() and target.name.startswith(("k36_overlap_","propensity_"))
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

import k36_overlap as overlap
from cross_design import balance
import propensity
from scipy.stats import rankdata

records=[]
def capture(x,groups,*args,**kwargs):
    keys=inspect.currentframe().f_back.f_locals["info"]
    index=len(records)
    records.append(dict(index=index,n=len(x),**keys))
    stem=results/str(index)
    np.asarray(x.index,dtype="<i4").tofile(stem.with_suffix(".index"))
    np.asarray(groups,dtype="i1").tofile(stem.with_suffix(".group"))
    fit=balance(x,groups,*args,**kwargs)
    fit.weights.sum(1).astype("<f8").tofile(stem.with_suffix(".weight"))
    return fit

joint=overlap.joint
def capture_joint(group,measure,age,key,matrix):
    stem=results/f"{group}_{measure}_{age}.rank"
    rankdata(matrix,axis=0).astype("<f8").tofile(stem)
    return joint(group,measure,age,key,matrix)

overlap.joint=capture_joint
overlap.balance=capture
overlap.run()
pd.DataFrame(records).to_csv(results/"captured.tsv",index=False,sep="\t")
# Keep all AUC orderings and top-tail masks separately from decimal files.
for stage in ("normal","ub"):
    raw=(scratch/"propensity.py").read_text()
    anchor="                included=(top&tied).sum()"
    assert raw.count(anchor)==1
    raw=raw.replace(anchor,"""                base=destination/f"{stage}_{source}_{tag}_{name}"
                score.astype("<f8").tofile(base.with_suffix(".score"))
                top.astype("i1").tofile(base.with_suffix(".top"))
                tied.astype("i1").tofile(base.with_suffix(".tied"))
                if source=="all" and tag=="mutant" and name=="sequence":
                    draw.astype("<i4").tofile(base.with_suffix(".draws"))
"""+anchor)
    propensity.destination=results
    exec(compile(raw,"propensity.py","exec"),propensity.__dict__)
    propensity.main(stage)

