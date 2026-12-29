"""Replay study-specific optimizer traces, per-rotation memberships and
the extended H2AK119ub comparison against fresh isolated sources.
Set BAP1_FOUR_REPLAY to a private directory and BAP1_UB_REPLAY to the
completed 29c19 extension. Run astra Python at the project root with
BAP1_FOUR_STEP set in turn to direct, median, zero, counts, and
tri_main, tri_genes, history and draws. Use one thread per BLAS library.
"""
from pathlib import Path
import hashlib
import inspect
import os
import subprocess
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, W, P, R

out = Path(os.environ["BAP1_FOUR_REPLAY"])
stage = os.environ["BAP1_FOUR_STEP"]
ub = Path(os.environ["BAP1_UB_REPLAY"])
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
out.mkdir(exist_ok=True)
results = out/(stage+os.environ.get("BAP1_FOUR_SUFFIX",""))
results.mkdir(exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts me1_sides gene_sets_masks "
    "me1_fingerprint me1_forecast me1_condition condition_counts me1_within me1_blocks "
    "window_rna window_rna_test cross_design methyl_groups methyl_readouts methyl_age "
    "specificity_panel specificity k36_sensitivity methyl_tri gene_timing substrate within_mask "
    "methyl_disjoint methyl_disjoint_test methyl_flank_counts methyl_export laas_predict methyl_tri_checks")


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
    if key.startswith("methyl_disjoint_direct_") or key.startswith("methyl_tri_") and (results/key).is_file():
        path = results/key
    elif "_ub_" in key and key.startswith(("coding_","gene_fragment_","side_")):
        path = ub/key
    return read_input(path,**kwargs)


def write(tbl,path,**kwargs):
    target = results/Path(path).name
    if target.name=="methyl_disjoint_genes.tsv" and target.is_file():
        assert target.read_text()==tbl.to_csv(None,sep="\t",na_rep="NA",index=False,**kwargs)
        return
    assert not target.exists() and target.name.startswith(("methyl_","flank_"))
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

import methyl_groups as groups
import methyl_disjoint as disjoint
import methyl_disjoint_test as test
import methyl_tri as tri
from cross_design import balance

# One signed label and one positive probability per observation recover
# every numerical weight including the three zeros in its row.
track = []
def capture(x,group,*args,**kwargs):
    fit = balance(x,group,*args,**kwargs)
    where = inspect.currentframe().f_back.f_locals
    if stage in ("median","zero"):
        keys = where["stamp"]
    elif stage=="direct":
        keys = where["info"]
    else:
        keys = where["metadata"]
    index = len(track)
    track.append(dict(index=index,n=len(x),**keys))
    stem = results/str(index)
    np.asarray(group,dtype="i1").tofile(stem.with_suffix(".group"))
    fit.weights.sum(1).astype("<f8").tofile(stem.with_suffix(".weight"))
    return fit


if stage=="direct":
    disjoint.balance = capture
    disjoint.run(stage)
    test.run(stage)
elif stage in ("median","zero"):
    groups.balance = capture
    groups.run(stage)
elif stage=="counts":
    import methyl_flank_counts as flank
    # Only the retained input lookup uses the original path. Intercept
    # the parquet write, round-trip validation and receipt inside scratch.
    path = scratch/"methyl_flank_counts.py"
    src = path.read_text().replace("OUT/names[0]","isolated/names[0]").replace("OUT/n)","isolated/n)")
    exec(compile(src,str(path),"exec"),flank.__dict__)
    flank.isolated = results
    flank.run("ub")
elif stage=="draws":
    from side_evidence import chromosome_draws
    d = pd.read_parquet(P/"results/rebalance/d.parquet",columns=["chrom","landmark"])
    observed = d.chrom.to_numpy()
    labels, first = np.unique(observed,return_index=True)
    one = np.zeros((len(d),len(labels)))
    one[first,np.arange(len(labels))] = 1.
    rows = chromosome_draws(observed)(one)
    assert rows.shape==(3000,19)
    pd.DataFrame(rows.astype(int),columns=labels).to_csv(results/"draws.tsv",sep="\t",index=False)
elif stage=="history":
    import traceback
    import types
    def original(name):
        path = P/"earlier"/name
        data = path.read_bytes()
        print(path,hashlib.sha256(data).hexdigest(),flush=True)
        target = scratch/("old_"+path.name)
        target.write_bytes(data)
        return target
    def load_before(name):
        target = original(name)
        module = types.ModuleType(target.stem)
        exec(compile(target.read_text(),str(target),"exec"),module.__dict__)
        return module
    older = load_before("methyl_disjoint/methyl_disjoint_test.py")
    try:
        older.run("main")
        raise RuntimeError("Incorrect signal arity accepted")
    except ValueError as exc:
        traceback.print_exc()
        assert "too many values to unpack (expected 3)" in str(exc)
    adjusted = load_before("tri_identity/methyl_tri.py")
    for cohort in ("main","genes"):
        try:
            adjusted.assess(cohort,"public")
            raise RuntimeError("Identical weights yielded a fit")
        except AssertionError as exc:
            cause = traceback.extract_tb(exc.__traceback__)[-1]
            traceback.print_exc()
            assert "v>0" in cause.line and "me1_within" in cause.filename
    old_r = original("methyl_validate/first.R")
    src = old_r.read_text()
    assert src.count('file.path(root,"results","methyl_validation.tsv")')==1
    old_r.write_text(src.replace('file.path(root,"results","methyl_validation.tsv")',
                                 'file.path(Sys.getenv("TMPDIR"),"unused_old_validation.tsv")'))
    process = subprocess.run([W/"environments/mariner_env/bin/Rscript",old_r],
          env={**os.environ,"PC":str(P),"TMPDIR":str(scratch)},capture_output=True,text=True)
    print(process.stdout,process.stderr,flush=True)
    assert process.returncode and "!anyNA(i) is not TRUE" in process.stderr
    print("Observed the three-field failure, two zero variances and the missing RNA bin keys.")
elif stage.startswith("tri_"):
    # The first fit per split is a diagnostic primary fit rather than
    # one of the eight sensitivity fits. Intercept only the latter call.
    path = scratch/"methyl_tri.py"
    src = path.read_text()
    assert src.count("f=balance(z[active]")==1
    src = src.replace("f=balance(z[active]","f=capture(z[active]")
    exec(compile(src,str(path),"exec"),tri.__dict__)
    tri.capture = capture
    for mode in ("library","public","component"):
        tri.fit(stage.split("_")[1],mode)
else:
    raise ValueError(stage)
if track:
    pd.DataFrame(track).to_csv(results/"captured.tsv",sep="\t",index=False)
    print(stage,len(track),"captured",flush=True)

