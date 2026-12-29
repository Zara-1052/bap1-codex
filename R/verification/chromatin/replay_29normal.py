"""Replay unsaved intermediate measurements, both versions of parmar_check
and the exact quarter assignments. Use a fresh BAP1_NORMAL_CHECK in a
private TMPDIR and astra Python. All source writes remain isolated.
"""
from pathlib import Path
import hashlib
import inspect
import os
import subprocess
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, W, P, R

os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts me1_sides gene_sets_masks "
    "me1_fingerprint me1_forecast me1_condition condition_counts me1_within me1_blocks "
    "window_rna window_rna_test cross_design methyl_groups methyl_readouts methyl_age "
    "specificity_panel specificity k36_sensitivity methyl_tri gene_timing substrate within_mask "
    "methyl_disjoint methyl_disjoint_test methyl_flank_counts methyl_export laas_predict methyl_tri_checks "
    "coding_joint normal_course normal_matched parmar_check")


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
import types
from scipy.stats import rankdata

root = Path(os.environ["BAP1_NORMAL_CHECK"])
root.mkdir(exist_ok=False)
captured = {}
def save(table,path,**kwargs):
    label=path.name
    assert label not in captured
    captured[label]=table.copy()
    print("kept in memory",label,table.shape,flush=True)
common.write=save
import parmar_check as latest
import normal_course as course
import normal_matched as matched

# The earlier program had no worksheet value counts. Confirm
# agreement of all other rows before keeping fold diagnostics.
original=P/"earlier/residue_sources/parmar_check.py"
print(original,hashlib.sha256(original.read_bytes()).hexdigest())
old=types.ModuleType("previous")
exec(compile(original.read_text(),str(original),"exec"),old.__dict__)
old.main()
before=captured.copy()
captured.clear()
reference=latest.association
folds=[]
ranked=set()
def capture_association(x,y,chrom):
    context=inspect.currentframe().f_back.f_locals
    value,parts=reference(x,y,chrom)
    for name,signal in [(context["x"],x),(context["y"],y)]:
        stem=f'{context["population"]}_{name}'
        if stem not in ranked:
            rankdata(signal).astype("<f8").tofile(root/(stem+".ranks"))
            ranked.add(stem)
    for row in parts:
        folds.append(dict(pop=context["population"],first=context["x"],second=context["y"],**row))
    return value,parts
latest.association=capture_association
latest.main()
for label,table in before.items():
    pd.testing.assert_frame_equal(table,captured[label],check_exact=True)
    print("same before value overlap",label,table.shape,flush=True)
pd.DataFrame(folds).to_csv(root/"folds.tsv.gz",sep="\t",index=False)
captured.clear()
original_table=course.table
original_source=course.sources
original_cov=course.covariances

def sources(scope):
    d,data,meta=original_source(scope)
    for assay,(n,v) in data.items():
        assert np.array_equal(n,n.astype("<i4"))
        n.astype("<i4").tofile(root/(scope+"_"+assay+".counts"))
        v.astype("<f8").tofile(root/(scope+"_"+assay+".rate"))
    return d,data,meta
def table(scope,mode,raw):
    d,w,x,s=original_table(scope,mode,raw)
    if mode=="density":
        cols=[key for key in ["id","chrom","block","landmark","center"] if key in d]
        d[cols].assign(weight=w).to_csv(root/(scope+".tsv.gz"),sep="\t",index=False)
    for name,matrix in x.items():
        matrix.astype("<f8").tofile(root/f"{scope}_{mode}_{name}.levels")
    return d,w,x,s
def covariances(d,w,values):
    for key,matrix in original_cov(d,w,values):
        context=inspect.currentframe().f_back.f_locals
        if not context["reverse"]:
            path=root/f'{context["which"]}_{context["mode"]}_{key}.cov'
            matrix.astype("<f8").tofile(path)
        yield key,matrix

course.table=table
course.sources=sources
course.covariances=covariances
course.run()
# Retain the full case vector and unstandardized covariate matrix
# in each attempted model, even if common support fails later.
original_weight=matched.weigh
attempts=[]
def weigh(case,data,*args,**kwargs):
    context=inspect.currentframe().f_back.f_locals
    i=len(attempts)
    attempts.append(dict(index=i,**context["tag"],fields=",".join(data.columns)))
    np.flatnonzero(context["use"]).astype("<i4").tofile(root/f"{i}.index")
    case.astype("i1").tofile(root/f"{i}.case")
    data.to_numpy(dtype="<f8").tofile(root/f"{i}.design")
    fit=original_weight(case,data,*args,**kwargs)
    np.column_stack(fit[:2]).astype("<f8").tofile(root/f"{i}.weights")
    return fit
matched.weigh=weigh
matched.run()
pd.DataFrame(attempts).to_csv(root/"attempts.tsv",sep="\t",index=False)

