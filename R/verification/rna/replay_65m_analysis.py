"""From research/R in astra, python -B verification/rna/replay_65m_analysis.py.
Capture exact upstream arrays, fitted probabilities and graph inputs from
both original readers. Replace every writer and leave source files intact.
"""
from pathlib import Path
import sys,os,types,hashlib,io
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf

root=Path("../reviews/opus_audit/meth_result4").resolve()
out=Path(os.environ.get("METH4_REPLAY","verification/rna/iterations/65_context")).resolve()/"analysis"
out.mkdir(parents=True,exist_ok=False)
os.environ["MPLCONFIGDIR"]=str(Path(os.environ["TMPDIR"])/"mpl")
sys.dont_write_bytecode=True
draws,orientation,weights={}, {}, {}
counter=0
original_save=pd.DataFrame.to_csv
def put(frame,path,*args,**kw):
    path=Path(path)
    assert path.parent in (root/"results",root/"verify/results",out)
    ref=root/("verify/results" if path.name.startswith('v') else "results")/path.name
    value=frame.reset_index() if kw.get("index",True) else frame.reset_index(drop=True)
    value.to_parquet(out/(path.name+".parquet"),index=False,compression="zstd")
    text=original_save(frame,None,*args,**kw)
    import gzip
    previous=(gzip.open(ref,"rt").read() if path.suffix==".gz" else ref.read_text())
    print("Print comparison",path.name,len(value),text==previous,flush=True)
    if text!=previous:
        (out/(path.name+".reprinted")).write_text(text)
pd.DataFrame.to_csv=put

def scores(name,s,frac,load,n):
    orientation[name]=s
    orientation[name+"_variance"]=frac
    orientation[name+"_loading"]=load[:3]
    orientation[name+"_n"]=n
def glm(label,fit):
    name=label.replace("+","_")
    # Preserve every design row and fitted probability before text rounding.
    weights[name+"_fitted"]=fit.fittedvalues.to_numpy()
    weights[name+"_coef"]=fit.params.to_numpy()
    weights[name+"_outcome"]=fit.model.endog.astype(np.int8)
    weights[name+"_design"]=fit.model.exog
    print(name,fit.nobs,fit.fit_history["iteration"],flush=True)
def assess(d):
    x=d["x"]
    name="_".join([d["ctx"],d["m"],d["cls"],str(int(d["centered"]))])
    draws[name+"_ranks"]=d["order"]
    draws[name+"_count_ranks"]=d["order2"]
def run(relative,name,edits=()):
    path=root/relative
    code=path.read_text()
    print(relative,hashlib.sha256(code.encode()).hexdigest(),flush=True)
    mod=types.ModuleType(name)
    mod.__file__=str(path)
    mod.__dict__.update(tap=scores,glm_save=glm,check_ranks=assess,out=out)
    sys.modules[name]=mod
    code=code.replace('FIG = HERE / "figures"','FIG = out / "figures"')
    code=code.replace('HERE / "results", HERE / "figures"','HERE / "results", out / "figures"')
    code=code.replace(str(root/"verify/results"),str(out))
    code=code.replace('sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/meth_result4/verify/code")','')
    for a,b in edits:
        assert code.count(a)==1,a
        code=code.replace(a,b)
    exec(compile(code,"<isolated "+relative+">","exec"),mod.__dict__)
    return mod

try:
    # The initial quote keyword failed before any measurements.
    pd.read_csv(io.StringIO(""),quote=3)
except TypeError as exc:
    print("First count attempt reproduced",str(exc),flush=True)
else:
    raise AssertionError
a=run("code/analysis.py","analysis4",[
    ('            d["fit"] = fit.predict(d)','            glm_save(m+"_"+outcome+"_"+spec,fit)\n            d["fit"] = fit.predict(d)'),
    ('                for i in range(35):','                check_ranks(locals())\n                for i in range(35):'),
    ('        sc, var, Vt, nf = lab_pca(mat)','        sc, var, Vt, nf = lab_pca(mat)\n        tap(m+"_"+subset,sc,var,Vt,nf)'),
    ('            sc, var, Vt, nf = lab_pca(x)','            sc, var, Vt, nf = lab_pca(x)\n            tap(ctx+"_"+cls+"_"+m,sc,var,Vt,nf)')])
s=run("code/sex_details.py","details4")
s.allr.to_parquet(out/"ols.parquet",compression="zstd",index=False)
b=run("verify/code/v1_bed_checks.py","bed4")
glm("v1_info",b.m2)
glm("v1_baseline",b.m)
b.allf.to_parquet(out/"v1_design.parquet",compression="zstd",index=False)
v=run("verify/code/v2_pca_relabel.py","v2_pca_relabel",[
    ('        ve, sc, n, Vt = lab_pca(df[sel], cols)','        ve, sc, n, Vt = lab_pca(df[sel], cols)\n        tap("v2_"+mark+"_"+label,sc,ve,Vt,n)')])
run("verify/code/v3_orthogonal.py","orthogonal4")
run("verify/code/v9_cre_block.py","linked4")
fig=run("code/figure.py","graph4")
for j,axis in enumerate(fig.ax.ravel()):
    for i,p in enumerate(axis.patches): draws[f"bar_{j}_{i}"]=np.array([p.get_x(),p.get_width(),p.get_height()])
    for i,line in enumerate(axis.lines): draws[f"line_{j}_{i}"]=line.get_xydata()
    for i,point in enumerate(axis.collections): draws[f"dot_{j}_{i}"]=np.asarray(point.get_offsets())
np.savez_compressed(out/"orientation.npz",**orientation)
np.savez_compressed(out/"weights.npz",**weights)
np.savez_compressed(out/"graph.npz",**draws)
print("Stored unrounded intermediates for all ten GLMs and both PCA orders",out)
