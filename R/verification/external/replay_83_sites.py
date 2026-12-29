"""Retain the original within-interval pairing decisions before chromosome aggregation."""
from pathlib import Path
import sys,os,hashlib,inspect
import numpy as np
import pandas as pd
root=Path('..').resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                   JOBLIB_MULTIPROCESSING="0")
study=root/'investigations/discordance'
code=study/'code'
tab=study/'results'
sys.path[:0]=[str(code),str(root/'code/core')]

import within_control as original
dest=Path("verification/external/iterations/83")
dest.mkdir(exist_ok=True,parents=True)
def digest(x,dtype):
    return hashlib.sha256(np.ascontiguousarray(x,dtype=dtype).tobytes()).hexdigest()
rows=[]
def capture(idx,loc,w,pos,labels,values,use):
    # Retain population IDs, strata and raw per-dyad masses in observation order.
    rows.append(dict(chrom=chrom,fold=fold,pair=pair,strata=scheme,side=['x','y'][len(rows)%2],
       n=len(w),sites=digest(loc[use],'<i4'),rows=digest(pos,'<i4'),
       cell=digest(idx[use]%100000,'<i4'),weight=digest(w,'<f8')))
def match(n,r0,i0,r1,i1,stratum,m):
    return fit(n,r0,i0,r1,i1,stratum,m)
text=inspect.getsource(original.match)
assert text.count("        z=np.bincount(pos,w")==1
text=text.replace("        z=np.bincount(pos,w","        capture(idx,loc,w,pos,stratum,m,use)\n        z=np.bincount(pos,w")
ns=dict(vars(original),capture=capture)
exec(compile(text,'match_reference.py','exec'),ns)
fit=ns['match']
def identify(j,name,s):
    global fold,pair,scheme
    fold=j;pair=name;scheme=s
def validate(chrom,x):
    saved=pd.read_parquet(original.DEST/(chrom+'.parquet'),use_threads=False)
    pd.testing.assert_frame_equal(saved,x,check_exact=True)
    pd.DataFrame([r for r in rows if r['chrom']==chrom]).to_csv(dest/(chrom+'.tsv'),sep='\t',index=False)
text=inspect.getsource(original.extract)
text=text.replace('                mass,(a,b)=match(','''                identify(j,z1+'_'+z2,sel)
                mass,(a,b)=match(''')
text=text.replace("d.to_parquet(DEST/(c+'.parquet'),compression='zstd',index=False)","validate(c,d)")
assert 'to_parquet' not in text
ns=dict(vars(original),match=match,identify=identify,validate=validate)
exec(compile(text,'extract_reference.py','exec'),ns)
for chrom in original.AUTO:ns['extract'](chrom)
pd.DataFrame(rows).to_csv(dest/'paired.tsv',sep='\t',index=False)
print(len(rows),'band contributions',sum(x['n'] for x in rows))
