"""From research/R with Astra Python -B.
Test the surviving me1 per-library counts through the original pooling code.
Check historical textual output separately from full-precision replays.
"""
from pathlib import Path
import pandas as pd
import numpy as np
import ast
import sys

audit=Path("../reviews/opus_audit/snp_blocks")
study=audit/"verify"
dest=Path("verification/rna/iterations/67_background")
dest.mkdir(exist_ok=False)
# Keep all strain-private counts. Read fractions only as outputs.
x=pd.read_table(study/"results/me1_strain.tsv",usecols=["lib","sites","alt","reads"])
source=(study/"code/me1_strain.py").read_text()
script=source[source.index('R = pd.DataFrame(rows);'):]
script=script.replace('x["pct"] = 100 * x.alt / x.reads','''x["pct"] = 100 * x.alt / x.reads
    pooled.append(x.reset_index().assign(group=g))''')
script=script.replace('float_format="%.5g"','float_format="%.17g"')
env=dict(sys=sys,pd=pd,rows=x.to_dict("records"),pooled=[])
sys.argv=["me1_strain.py","unused",str(dest/"profile.tsv")]
exec(compile(script,"me1_strain.py","exec"),env)
pd.concat(env["pooled"]).to_csv(dest/"pooled.tsv",sep="\t",index=False,float_format="%.17g")
reports=[]
for line in (study/"logs/me1_strain.log").read_text().splitlines():
    if " pooled % alt: " not in line:continue
    group,content=line.split(" pooled % alt: ")
    frac,depth=content.split(" reads: ")
    for name,value in ast.literal_eval(frac).items():
        reports.append((group,name,value,ast.literal_eval(depth)[name]))
pd.DataFrame(reports,columns=["group","sites","pct","reads"]).to_csv(dest/"printed.tsv",sep="\t",index=False)
# The first 2 Mb B6-like test is also applied to the surviving k6
# aggregates in R. Repeat that alternative with pandas.
w=pd.read_table(study/"results/genome_window_calls.tsv.gz")
roster=pd.read_table(audit/"results/libraries.tsv")
w=w[w.lib.isin(roster[roster.depth=="subsampled"].lib)]
t=w.groupby(["lib","chrom",w.mb//2])[["a","nn"]].sum().reset_index().rename(columns={"mb":"bin"})
t["alt"]=t.a/t.nn
t["measured"]=t.nn>=15
t["b6"]=t.measured & (t.alt<.15)
t.to_csv(dest/"k6.tsv",sep="\t",index=False,float_format="%.17g")
# Check the upper-tail statistic using the independently determined
# integer multiplicities compatible with each reported mean and maximum.
d=pd.read_table(study/"results/me1_background.tsv")
rows=[]
for z in d.itertuples():
    sites=z.distinct_alt_sites_b6win
    for i in range(sites+1):
        x2=z.b6win_alt-sites-2*i
        x1=sites-x2-i
        if min(x1,x2)<0:continue
        arr=np.repeat(np.array([3,2,1]),[i,x2,x1])
        if arr.max()!=z.max_alt_at_one_site:continue
        top=max(1,int(np.ceil(.01*sites)))
        share=arr[:top].sum()/arr.sum()
        rows.append((z.lib,x1,x2,i,top,share,round(share,12),float(f"{share:.5g}")==z.top1pct_site_share_of_alt))
pd.DataFrame(rows,columns=["lib","one","two","three","top_sites","share","decimal","matches"]).drop(columns="decimal").to_csv(dest/"bounds.tsv",sep="\t",index=False,float_format="%.17g")
print("Finished",len(rows),"site multiplicity alternatives")
