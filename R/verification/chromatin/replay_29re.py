"""Isolate the three-mark experiment, including its optional H2AK119ub branch.

Use a fresh private BAP1_RESIDUE_REPLAY and completed BAP1_UB_REPLAY.
Run BAP1_RESIDUE_STEP in this order: states, genes, then rotations and
increment, and audit. Analysis outputs never appear in the archived directories.
"""
from pathlib import Path
import hashlib
import inspect
import os
import subprocess
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, W, P, R

out = Path(os.environ["BAP1_RESIDUE_REPLAY"])
stage = os.environ["BAP1_RESIDUE_STEP"]
ub = Path(os.environ["BAP1_UB_REPLAY"])
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
if stage=="states":
    out.mkdir(parents=True,exist_ok=False)
    (out/"results").mkdir()
results = out/"results"
assert results.is_dir()
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts me1_sides gene_sets_masks "
    "me1_fingerprint me1_forecast me1_condition condition_counts me1_within me1_blocks "
    "window_rna window_rna_test cross_design methyl_groups methyl_readouts methyl_age "
    "specificity_panel specificity k36_sensitivity methyl_tri gene_timing substrate within_mask "
    "residue_states residue_genes residue_rotations residue_increment")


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
replace("methyl_tri",[("from laas_predict import align as public_profile",""),
    ("from methyl_disjoint import source,specification,nominate,ARM,HALVES,OPPOSITE",
       "from me1_within import HALVES,OPPOSITE"),
    ("from methyl_disjoint_test import setup,readout,chromosome_draws","")])
path = scratch/"gene_sets_masks.py"
path.write_text("\n".join(s for s in path.read_text().splitlines() if s.startswith("LOCI=")))

import common
read_input = common.read


def read(path,**kwargs):
    key = Path(path).name
    if key.startswith("residue_"):
        path = results/key
    elif "_ub_" in key and key.startswith(("coding_","gene_fragment_")):
        path = ub/key
    return read_input(path,**kwargs)


def write(tbl,path,**kwargs):
    if stage=="audit":
        return
    target = results/Path(path).name
    assert not target.exists() and target.name.startswith("residue_")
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
import residue_states as sites
import residue_genes as genes
from branches import weigh as fit


def checked_R(name,phase):
    source = P/"code"/name
    path = scratch/name
    print(source,hashlib.sha256(source.read_bytes()).hexdigest(),flush=True)
    source = source.read_text()
    command = "file.path(root,f)"
    assert source.count(command)==1
    local = "if (startsWith(f,'residue_')) file.path(root,f) else file.path(Sys.getenv('ARCHIVED_PC'),'results',f)"
    if phase=="ub":
        local = "if (grepl('_ub_',f,fixed=TRUE) && !startsWith(f,'residue_')) file.path(Sys.getenv('BAP1_UB_REPLAY'),f) else " + local
    path.write_text(source.replace(command,local))
    subprocess.run([W/"environments/mariner_env/bin/Rscript",path,phase],
          env={**os.environ,"PC":str(out),"ARCHIVED_PC":str(P),"RESEARCH":str(R)},check=True)


if stage=="states":
    original = sites.assignments

    def assignments(*args):
        records = []
        for ids,values,fields in original(*args):
            records.append(dict(**ids,terms=",".join(fields)))
            yield ids,values,fields
        assert len(records)==144
        pd.DataFrame(records).to_csv(out/(phase+"_terms.tsv"),sep="\t",index=False)

    def overlap(d,h,l,variables):
        w,e = native(d,h,l,variables)
        ctx = inspect.currentframe().f_back.f_locals
        row = ctx["meta"]
        name = f'{phase}_{row["cut"]}_{row["split"]}_{row["rotation"]}'
        index = np.flatnonzero(h|l)
        np.column_stack([index+1,h[index],w[index]]).T.astype("<f8").tofile(out/(name+".bin"))
        return w,e

    native = sites.overlap
    sites.assignments = assignments
    sites.overlap = overlap
    for phase in ["initial","ub"]:
        sites.run(phase)
        checked_R("residue_check.R",phase)
elif stage=="genes":
    for phase in ["initial","ub"]:
        genes.main(phase)
        checked_R("residue_gene_check.R",phase)
elif stage=="rotations":
    import residue_rotations
    residue_rotations.main()
elif stage=="increment":
    import residue_increment
    residue_increment.main()
elif stage=="audit":
    import residue_rotations as rotations
    capture = out/"individual"
    capture.mkdir(exist_ok=False)
    records = []
    native = rotations.fit

    def fit_gene(x,group,reference,rule,fields):
        parent = inspect.currentframe().f_back.f_locals
        row = dict(step=study,index=len(records),method=rule,n=len(x),
                   split=parent["tag0"]["split"] if study=="rotations" else parent["tag"]["split"],
                   population=parent["scope"] if study=="rotations" else "all",
                   control=parent["label"] if study=="rotations" else parent["mark"])
        try:
            w,values = native(x,group,reference,rule,fields)
        except (rotations.BalanceFailure,rotations.PerfectSeparationWarning):
            records.append(dict(**row,success=False))
            raise
        records.append(dict(**row,success=True))
        w.T.astype("<f8").tofile(capture/f"{row['index']}.bin")
        return w,values

    rotations.fit = fit_gene
    import residue_increment
    study = "rotations"
    rotations.main()
    study = "increment"
    residue_increment.main()
    pd.DataFrame(records).to_csv(capture/"models.tsv",sep="\t",index=False)
else:
    raise ValueError(stage)
