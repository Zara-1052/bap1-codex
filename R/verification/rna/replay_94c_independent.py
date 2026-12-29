"""Astra python -B verification/rna/replay_94c_independent.py from research/R.
Read the private independent workbook replay and redirect the three secondary
checker programs. Expose estimates before rounding, genomic deletions and
the complete design, fit and chromosome assignments for four logistic fits."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

root=Path.cwd()
base=root.parent/"reviews/opus_audit/chipseeker"
inputs=root/"verification/rna/iterations/chipseeker"/os.environ.get("VERIFIER_REPLAY","verifier")
out=inputs/os.environ.get("INDEPENDENT_REPLAY","statistics")
out.mkdir(exist_ok=False)
def observe(label,d):
    z=d[["seqnames","start","end","cls","cat","prom1","prom3","lw"]].copy()
    z["row"]=d.index
    z.to_parquet(out/f"{label}.parquet",index=False)
def capture(name,est,th):
    i=1+len(series)
    assert len(th)==20
    record=dict(test=name,index=i,est=est)
    record.update(dict(zip([f"chr{k}" for k in range(1,20)]+["chrX"],th)))
    series.append(record)
fits=[]
def capture_model(label,formula,d,fit):
    index=len(fits)+1
    info=dict(index=index,label=label,model=formula,rows=len(d),
              converged=fit.mle_retvals["converged"],iterations=fit.mle_retvals["iterations"])
    fits.append(info)
    np.savez_compressed(out/f"fit{index}.npz",x=fit.model.exog,y=fit.model.endog,
             chrom=pd.factorize(d.seqnames)[0],beta=fit.params.to_numpy(),
             covariance=fit.cov_params().to_numpy(),probability=np.asarray(fit.predict()))
for version in ["stats","extra","tss3k"]:
    script=base/"verify/code"/f"verify_{version}.py"
    code=script.read_text().replace("/data2/codex/work/scratch/opus_audit/chipseeker_verify",str(inputs))
    code=code.replace("/data2/codex/research/reviews/opus_audit/chipseeker/verify/results",str(out))
    assert "scratch/opus" not in code and not any(x in code for x in [".unlink(","rmtree(","subprocess."])
    if version=="stats":
        code=code.replace("    g = len(th)",'    capture("stat",est,th)\n    g = len(th)')
    elif version=="extra":
        code=code.replace("    g = len(th)",'    capture("extra",est,th)\n    g = len(th)')
        code=code.replace('    return x[x.seqnames.isin(CHR)]','    if not chrom_filter: observe(lab,x)\n    return x[x.seqnames.isin(CHR)]')
        code=code.replace('        for t in ["cls[T.up]"','        capture_model(lab,f,d,m)\n        for t in ["cls[T.up]"')
        code=code.replace('rec(4, "adult_ATAC", "rows flagged','np.save(out/"bad.npy",bad.to_numpy())\nrec(4, "adult_ATAC", "rows flagged')
    else:
        code=code.replace("g = len(th)","capture('tss3k',e,th); g = len(th)")
    series=[]
    print(version,flush=True)
    ns=dict(__name__="__main__",observe=observe,capture=capture,capture_model=capture_model,out=out)
    exec(compile(code,str(script),"exec"),ns)
    pd.DataFrame(series).to_csv(out/f"{version}_omissions.tsv",sep="\t",index=False)
    print("Verified",len(series),"full and omitted series",flush=True)
    assert len(series)==dict(stats=46,extra=8,tss3k=4)[version]
pd.DataFrame(fits).to_csv(out/"fits.tsv",sep="\t",index=False)
assert len(fits)==4
