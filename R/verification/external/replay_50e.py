"""Check each published row of the earlier atlas comparison, separately
from the R analysis. Run with astra Python -B from research/R.
"""
import os,io,contextlib,sys,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import importlib.util
os.environ["MPLBACKEND"]="Agg"
base=Path.cwd()
mariner=Path(os.environ.get("BAP1_REPOS","/data2/codex/repos"))/"mariner_hi-c"
script=mariner/"biomodal/non_cg_analysis/comparison/atlas_comparison.py"
archive=base.parent/"investigations/assay_qc"
assert script.read_bytes()==(archive/"previous_atlas_comparison.py").read_bytes()
assert (script.parent/"conversion_confound.png").read_bytes()==(archive/"previous_regression.png").read_bytes()
report=(script.parent/"comparison.txt").read_text().splitlines()
assert report[295:322]==(archive/"previous_output_excerpt.txt").read_text().splitlines()
result=base/"verification/external/iterations/50e"
result.mkdir(exist_ok=True,parents=True)
spec=importlib.util.spec_from_file_location("atlas_historical",script)
s=importlib.util.module_from_spec(spec)
spec.loader.exec_module(s)
print("Historical source",hashlib.sha256(script.read_bytes()).hexdigest())
# In this checkout the saved program sits one directory below the
# earlier execution location. Preserve that fact before mapping paths.
print("Existing default Summary path",s.EVOC_SUMMARY_CSV.exists(),s.EVOC_SUMMARY_CSV)
s.SCRIPT_DIR=result
s.EVOC_SUMMARY_CSV=mariner/"biomodal/upstream/duet-1.5.0_evoC_Bap1_run_6bp/reports/evoC_Bap1_run_duet-evoC_Summary.csv"
captured=io.StringIO()
with contextlib.redirect_stdout(captured):
    s.main()
text=captured.getvalue().splitlines()
(result/"comparison.txt").write_text(captured.getvalue())
assert report[:-1]==text[:-1] and "Saved " in report[-1] and "Saved " in text[-1]
print("Reconciled all",len(text)-1,"report lines excluding output location")
stats=s.load_atlas(s.ATLAS_CSV)
libraries=s.load_evoc(s.EVOC_SUMMARY_CSV)
dest=base/"50_assay_controls/historical"
read=lambda k:pd.read_csv(dest/f"atlas_{k}.tsv",sep="\t")
audit=[]
def compare(label,first,second,fields,tol=1.e-11):
    for k in fields:
        a=first[k].to_numpy()
        b=second[k].to_numpy()
        exact=k in ("n","Subclass","rank","sample","condition","historical","context")
        if exact:
            np.testing.assert_array_equal(a,b)
            err=0
        else:
            err=np.max(np.abs(a-b))
            np.testing.assert_allclose(a,b,atol=tol,rtol=0)
        audit.append(dict(table=label,field=k,rows=len(a),max_abs=err,abs_limit=0 if exact else tol))
keys=["mCH","mCG","mCCC"]
rows=pd.DataFrame([dict(Subclass=sub,n=len(v["mCH"]),historical=s.is_cerebellar(sub),
       **{k:100*s.mean(v[k]) for k in keys}) for sub,v in stats.items()]).sort_values("mCH",kind="stable")
rows["rank"]=np.arange(1,len(rows)+1)
compare("subclass",read("selection"),rows,rows.columns)
current=pd.DataFrame(libraries)
compare("library",read("libraries"),current.sort_values("FP"),current.columns)
means=current.groupby("condition",as_index=False).mean(numeric_only=True)
compare("mean",read("means"),means,means.columns)
def gap(k):
    return means[k].iloc[1]-means[k].iloc[0]
fits=[];lines=[]
for k in ["CHH","CHG"]:
    m,b,r,r2=s.linreg(list(current.FP),list(current[k]))
    fits.append(dict(context=k,slope=m,intercept=b,r=r,r2=r2,n=8,dFP=gap("FP"),observed=gap(k),implied=m*gap("FP")))
    grid=np.linspace(current.FP.min()-.01,current.FP.max()+.01,100)
    lines.append(pd.DataFrame(dict(context=k,FP=grid,predicted=b+m*grid)))
compare("fits",read("regression"),pd.DataFrame(fits),fits[0].keys())
compare("lines",read("lines"),pd.concat(lines),lines[0].columns)
labels=read("selection")
removed=labels[labels.historical & ~labels.exact_token]
print("Dropped under token correction",removed[["Subclass","in_CB","n"]])
assert len(removed)==1 and removed.in_CB.iloc[0]==0
print("Extra CBX labels",labels[labels.include_cbx & ~labels.exact_token][["Subclass","in_CB","n"]])
level=rows[rows.Subclass=="CB Granule Glut"].iloc[0]
floor=pd.DataFrame(dict(measured=[level.mCH,means.CHH.iloc[0]],measured_CG=[level.mCG,means.CG.iloc[0]],
                   background=[level.mCCC,means.FP.iloc[0]]))
floor["difference"]=(floor.measured-floor.background).clip(lower=0)
compare("floor",read("floor"),floor,floor.columns)
pd.DataFrame(audit).to_csv(result.parent.parent/"50e.tsv",sep="\t",index=False)
print(len(audit),"checked fields")
