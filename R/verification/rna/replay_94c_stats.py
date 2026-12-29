"""Astra python -B verification/rna/replay_94c_stats.py from research/R.
Use the isolated workbook and ChIPseeker replay. Recover full designs and
the original omission sequences, including missing comparisons."""
from pathlib import Path
import sys,os
import numpy as np
import pandas as pd
root=Path.cwd()
source=root.parent/"reviews/opus_audit/chipseeker/code/stats.py"
folder=root/"verification/rna/iterations/chipseeker"
input_root=folder/os.environ.get("ANNOTATION_REPLAY","review")
out=folder/os.environ.get("ANNOTATION_MODEL_REPLAY","models_checked")
out.mkdir(exist_ok=False)
(out/"design").mkdir()
profile=[]
def capture_fit(label,geometry,tss,response,formula,d,fit):
    index=len(profile)+1
    sample=fit.model
    info=dict(index=index,label=label,geometry=geometry,tss=tss,outcome=response,model=formula,
              rows=len(d),converged=fit.mle_retvals["converged"],iterations=fit.mle_retvals["iterations"])
    profile.append(info)
    print("Captured",info,flush=True)
    np.savez_compressed(out/"design"/f"{index}.npz",uid=d.uid.to_numpy(),x=sample.exog,
             y=sample.endog,chrom=pd.factorize(d.chr)[0],beta=fit.params.to_numpy(),
             covariance=fit.cov_params().to_numpy(),probability=np.asarray(fit.predict()))
groups=[]
def record(key,bins,category,name,table,fun):
    total=sum(table.values())
    row=dict(zip(["gen","label","geometry","tss","chromset"],key),bins=bins,category=category,
             statistic=name)
    row.update({ch:fun(total-values) for ch,values in table.items()})
    groups.append(row)
def observe(d):
    d[["uid","tss","fine","coarse","promoter_any","distal"]].to_parquet(out/"feature_labels.parquet",index=False)
code=source.read_text().replace('Path("/data2/codex/work/scratch/opus_audit/chipseeker")','input_root')
code=code.replace('Path(__file__).resolve().parents[1] / "results"','output_root')
assert "__file__" not in code and "scratch/opus" not in code
code=code.replace("    return r, m","    observe(m)\n    return r, m")
code=code.replace("                est, se, lo, hi = jack(tab, f)",
  "                record(key,bincol,c,nm,tab,f)\n                est, se, lo, hi = jack(tab, f)")
code=code.replace("            mean, _, lo, hi = jack(by,", """
            record(key,bincol,c,"mean_Fold",by,lambda t:t[0]/t[1])
            record(key,bincol,c,"frac_Fold_negative",by,lambda t:t[2]/t[1])
            mean, _, lo, hi = jack(by,""")
code=code.replace("                except Exception as e:","                    capture_fit(lab,geo,tss,y,formula,g,f)\n                except Exception as e:")
ns=dict(__name__="__main__",output_root=out,input_root=input_root,record=record,observe=observe,capture_fit=capture_fit)
exec(compile(code,str(source),"exec"),ns)
pd.DataFrame(groups).to_csv(out/"deleted.tsv.gz",sep="\t",index=False)
pd.DataFrame(profile).to_csv(out/"designs.tsv",sep="\t",index=False)
assert len(profile)==len(list((out/"design").glob("*.npz")))==112
print(len(groups),"sets of omissions and",len(profile),"binomial models",flush=True)
