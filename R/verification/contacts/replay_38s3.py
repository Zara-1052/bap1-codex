"""Evaluate only the read-only gene block preserved in checks.md."""
from pathlib import Path
import hashlib,sys
import numpy as np
import pandas as pd
path=Path("../reviews/synthesis_reading/checks.md")
text=path.read_bytes()
assert hashlib.sha256(text).hexdigest()=="cd286dee484844b27475505ef765ee12019c6e6fa67f08d6c38af1636d13c1a7"
print(sys.version,np.__version__,pd.__version__,path,hashlib.sha256(text).hexdigest())
code=text.decode().split('<<'+"'PY'\n",1)[1].split("\nrna = ",1)[0]
assert code.count('Path("research/reviews")')==1
code=code.replace('Path("research/reviews")','Path("../reviews")')
code=code.replace('    print(f, m,','    observed.append((f,m,x.mean()-y.mean(),*ttest_ind(x,y,equal_var=False).confidence_interval()))\n    print(f, m,')
observed=[]
unit=dict(observed=observed)
exec(compile(code,str(path),"exec"),unit)
out=Path("verification/contacts")
pd.DataFrame(observed,columns=["female","male","estimate","lo","hi"]).to_csv(out/"38s3_intervals.tsv",index=False,sep="\t")
sites, flags, subset = unit['d'], unit['ok'], unit['ids']
keep=sites.loc[(sites.test=="all")&(sites.arm=="inside"),"gene"].sort_values().to_numpy()[flags]
pd.DataFrame(dict(gene=keep,opposed=unit["opposed"],both_shares_lower=unit["loss"],
                  F_inside=100*unit["share"][0],F_rest=100*unit["share"][1])).to_csv(out/"38s3_signs.tsv.gz",index=False,sep="\t")
groups=[]
for test in ["all","ATAC","outside_ATAC","same_genes"]:
    if test=="same_genes":
        ids=subset.to_numpy()
        r=unit["rates"]("all","H",ids)
    else:
        ids=sites.loc[(sites.test==test)&(sites.arm=="inside"),"gene"].sort_values().to_numpy()
        r=unit["rates"](test,"H")
    a,b=unit["change"](r).mean(axis=2)
    groups.append(pd.DataFrame(dict(selection=test,gene=ids,inside=a,rest=b,gap=a-b)))
pd.concat(groups).to_csv(out/"38s3_arms.tsv.gz",index=False,sep="\t")
