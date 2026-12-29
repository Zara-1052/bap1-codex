"""Verification only. Reproduce two historical stops and the archived and unreported fits.

Run with Astra Python -B and one of stops, former, current, parts, former_ub, counts,
extension. Former_ub and the last two stages use the UB replay of 29c (BAP1_UB_REPLAY)
and must run in that order. Each stage has a new directory. Files read by
the original are retained inputs or the specified isolated UB extension.
"""
from pathlib import Path
import os, sys, traceback, importlib.util, inspect, hashlib
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path("verification/chromatin").resolve()))
from replay_29_panels import retained_panels, stage, W, P
step=sys.argv[1]
assert step in ("stops","former","current","parts","former_ub","counts","extension")
root=Path(os.environ.get("MARKER_REPLAY","verification/rna/iterations/29_marker")).resolve()
out=root/(step+os.environ.get('MARKER_REPLAY_TAG',''))
out.mkdir(exist_ok=False, parents=True)
if step in ("counts","extension","former_ub"):
    ub=Path(os.environ["BAP1_UB_REPLAY"])
    assert (ub/"coding_ub_counts.tsv.gz").is_file()
os.environ["MARINER"]=str(W/"environments/mariner_env")
tmp=retained_panels("genes_link external_response joint regional_grid regional_measures "
 "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
 "side_inference side_counts coding_counts coding_contrasts me1_sides gene_fragments me1_blocks "
 "gene_sets gene_sets_masks peak_support mask_intervals marker_regions marker_readouts marker_parts "
 "me1_within marker_part_tests marker_distribution")
# Loading the full mask preparation chain creates two directories. This
# check only reads the archived segment mask. Supply its parent directly.
mask=tmp/"mask_intervals.py"
old="from mask_compare import STORE, verify_indices"
assert mask.read_text().count(old)==1
mask.write_text(mask.read_text().replace(old,"from helpers import RET\nSTORE=RET/'mask_pairs'"))
import common
read0=common.read
def inputs(path,**kwargs):
    name=Path(path).name
    if name.startswith("coding_ub_"):
        assert step in ("counts","extension","former_ub")
        path=ub/name
    if name.startswith("marker_parts_ub_"):
        assert step=="extension"
        path=root/"counts"/name
    if name=="marker_checked_all_means.tsv":
        assert step=="extension"
        path=out/name
    return read0(path,**kwargs)

def save(table,path,**kwargs):
    file=out/Path(path).name
    assert not file.exists() and file.name.startswith("marker_")
    table.to_csv(file,sep="\t",index=False,na_rep="NA",**kwargs)
    print("saved",file.name,table.shape,flush=True)
common.read=inputs
common.write=save

def earlier(rel, log, original):
    file=P/"earlier"/rel
    digest=hashlib.sha256(file.read_bytes()).hexdigest()
    assert f"{digest}  {P}/code/{original}.py" in (P/"logs"/log).read_text()
    print("matched original",rel,log,digest)
    spec=importlib.util.spec_from_file_location("old_"+original,file)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

import branches, side_evidence
weigh0=branches.weigh
draw0=side_evidence.chromosome_draws
attempts=[]
real_fit=branches.sm.GLM.fit

def fit(self,*args,**kwargs):
    result=real_fit(self,*args,**kwargs)
    attempts[-1].update(iterations=result.fit_history["iteration"],converged=result.converged,
                        rank=int(result.df_model+1))
    return result
branches.sm.GLM.fit=fit

def weigh(target,design):
    i=len(attempts)+1
    record=dict(index=i,n=len(target),first=sum(target),width=len(design.columns))
    attempts.append(record)
    np.savez_compressed(out/f"design_{i:02}.npz",y=np.asarray(target,dtype="i4"),
       x=design.to_numpy(dtype=float),names=np.array(design.columns.tolist(),dtype="U"))
    try:
        a,b,c=weigh0(target,design)
    except branches.BalanceFailure as exc:
        record["error"]=str(exc)
        raise
    return a,b,c
branches.weigh=weigh
ordered=[]

def draws(chrom):
    fn=draw0(chrom)
    selection=inspect.getclosurevars(fn).nonlocals
    w=selection["w"]
    assert w.shape==(3000,19)
    if not ordered:
        pd.DataFrame(w,columns=np.unique(chrom)).to_csv(out/"chromosomes.tsv",sep="\t",index=False)
    h=lambda x:hashlib.sha256(np.asarray(x,dtype="<i4").tobytes()).hexdigest()
    ordered.append(dict(n=len(chrom),codes=h(selection["codes"]),sample=h(w)))
    return fn
side_evidence.chromosome_draws=draws

def capture_sample_design(module, function):
    original=getattr(module,function)
    def wrapped(meta):
        model=original(meta)
        x=inspect.getclosurevars(model).nonlocals["x"]
        name="samples_"+function+"_"+meta.key.iloc[0]+".tsv"
        file=out/name
        if not file.exists():
            pd.DataFrame(x,index=meta.key).to_csv(file,sep="\t")
        return model
    setattr(module,function,wrapped)

if step=="stops":
    failed=earlier("marker_first/marker_readouts.py","me1_fig_calls.log","marker_readouts")
    try:
        failed.main("calls")
    except AssertionError as exc:
        assert exc.args[0][0]=="adult" and exc.args[0][1].empty
        (out/"first_calls.txt").write_text(traceback.format_exc())
        print("Reproduced absent adult exact support")
    else:
        raise AssertionError("The first call audit did not stop")
    failed=earlier("marker_parts/marker_parts_first.py","marker_split_geo.log","marker_parts")
    try:
        failed.regions()
    except AttributeError as exc:
        assert "gene_bp" in str(exc)
        (out/"first_regions.txt").write_text(traceback.format_exc())
        print("Reproduced missing part width")
    else:
        raise AssertionError("The first partition did not stop")
elif step=="counts":
    import marker_parts
    marker_parts.count("ub")
else:
    if step in ("former","current","extension","former_ub"):
        if step in ("former","former_ub"):
            readouts=earlier("marker_first/marker_readouts_first_fit.py","me1_harmonized_first.log","marker_readouts")
        else:
            import marker_readouts as readouts
        capture_sample_design(readouts,"sample_design")
        readouts.main("all" if step in ("extension","former_ub") else "initial")
    if step in ("parts","extension"):
        import marker_part_tests as tests
        capture_sample_design(tests,"design")
        mode="all" if step=="extension" else "initial"
        tests.run(mode)
        import marker_distribution
        marker_distribution.run(mode)
    pd.DataFrame(attempts).to_csv(out/"fits.tsv",sep="\t",index=False,na_rep="NA")
    pd.DataFrame(ordered).to_csv(out/"ordered_chromosomes.tsv",sep="\t",index=False)
    print("fit attempts",len(attempts),"ordered chromosome samples",len(ordered))
print(step,"complete")
