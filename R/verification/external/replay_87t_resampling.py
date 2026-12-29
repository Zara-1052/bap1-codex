# Run from research/R under astra. Inputs from the archived count audit.
# Capture unrounded results and all sampled-index hashes before reduction.
# Every output is redirected to a fresh project verification directory.
from pathlib import Path
import hashlib, sys
import numpy as np
import pandas as pd
audit=Path("../reviews/opus_audit/astra_timing").resolve()
code=audit/"code"
out=Path("verification/external/iterations/87t/resampling2")
out.mkdir(parents=True,exist_ok=False)
sys.path.insert(0,str(code))
records=[]
def run_version(name,changes):
    src=code/(name+".py")
    print(src,hashlib.sha256(src.read_bytes()).hexdigest())
    body=src.read_text()
    for key,value in changes.items():
        assert body.count(key)==(2 if key in ['vals, libs, rng, scheme)','spec, rng)'] else 1),key
        body=body.replace(key,value)
    # Only the historical, six-digit compression inputs are supplied here.
    local=dict(__name__="audit_"+name,__file__=str(src),drawlog=drawlog,folder=out,hashlib=hashlib)
    exec(compile(body,str(src),"exec"),local)
    return local
def drawlog(label,hashes,x):
    print(label,x.shape)
    np.save(out/(label+".npy"),x)
    records.append((label,hashes.hexdigest(),len(x)))
    print(label,hashes.hexdigest(),len(x))
    pd.DataFrame(records,columns=["series","hash","n"]).to_csv(out/"draws.tsv",sep="\t",index=False)
est=run_version("estimate",{
    "float_format='%.6g'":"float_format='%.17g'",
    "bt = lib_bootstrap":"hashes=hashlib.sha256()\n                bt = lib_bootstrap",
    "vals, libs, rng, scheme)":"vals, libs, rng, scheme, hashes)",
    "y = vals[idx]":"hashes.update(idx.astype('<i4').tobytes())\n        y = vals[idx]",
    "adj = 'unadjusted' if":"drawlog(name+'_'+est+'_'+scheme,hashes,bt)\n                adj = 'unadjusted' if",
    "spec, rng)":"spec, rng, hashes)",
    "v = np.bincount":"hashes.update(pick.astype('<i4').tobytes())\n            v = np.bincount",
    "for bi in range(B_SITE):":"hashes=hashlib.sha256()\n            for bi in range(B_SITE):",
    "chroms = sorted":"drawlog(name+'_'+est+'_sites',hashes,sb)\n            chroms = sorted",
    "jk = np.array(jk)":"jk = np.array(jk)\n            np.save(folder/(name+'_'+est+'_chr.npy'),jk)"})
est["run"](audit/"results/counts",out)
comp=run_version("compression",{
    "res / 'compression.tsv'":"folder / 'compression.tsv'",
    "float_format='%.6g'":"float_format='%.17g'",
    "for i in range(B):":"hashes=hashlib.sha256()\n        for i in range(B):",
    "kb = kappa":"hashes.update(idx.astype('<i4').tobytes())\n            kb = kappa",
    "d = boot[:, 0]":"drawlog(name+'_compression',hashes,boot)\n        d = boot[:, 0]"})
comp["main"](audit/"results")
pd.DataFrame(records,columns=["series","hash","n"]).to_csv(out/"draws.tsv",sep="\t",index=False)
