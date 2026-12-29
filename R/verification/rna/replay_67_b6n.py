"""From research/R with Astra Python -B.
Apply b6n_check.py to the seven retained coordinates and original counts.
The B6N mask is conditional on inclusion in the original file for these
coordinates. No other site, absent strain or missing library is fabricated.
"""
from pathlib import Path
import numpy as np, pandas as pd

study=Path("../reviews/opus_audit/snp_blocks")
ref=study/"results"
out=Path("verification/rna/iterations/67_b6n")
out.mkdir(exist_ok=False)
sites=pd.read_table(ref/"b6n_sites_near_bap1.tsv")
points=np.sort(sites.pos.unique())
libraries=pd.read_table(ref/"libraries.tsv")
strains=list(pd.read_table(ref/"site_strain_summary.tsv").strain)
np.savez_compressed(out/"positions.npz",chrom=["chr14"],ci=np.zeros(len(points),int),pos0=points-1,
    strains=strains,labN=np.zeros(len(points),bool),mask=np.full(len(points),1<<strains.index("C57BL_6NJ"),dtype=np.uint16))
for lib in libraries.lib:
    subset=sites[sites.lib==lib]
    np.savez_compressed(out/f"{lib}.npz",idx=np.searchsorted(points,subset.pos),alt=subset.alt,ref=subset.ref)
script=(study/"code/b6n_check.py").read_text().replace('float_format="%.4g"','float_format="%.17g"')
env=dict(__name__="isolated")
exec(compile(script,"b6n_check.py","exec"),env)
env["main"](out/"positions.npz",ref/"libraries.tsv",out,out)
# Additional chromosome summaries were given only in prose. Evaluate
# the specified grouping on original four-digit capped-bin totals.
x=pd.read_table(ref/"b6n_private_sites_by_10mb.tsv.gz").merge(libraries[["lib","genotype"]],on="lib",validate="many_to_one")
t=x.groupby(["chrom","genotype"])[["a","n"]].sum().reset_index()
t["fraction"]=t.a/t.n
t.to_csv(out/"chromosomes.tsv",sep="\t",index=False,float_format="%.17g")
print(t[t.genotype.isin(["mut","ctrl"]) & (t.chrom!="chrX")].fraction.describe())
t=x[(x.chrom=="chr8") & x.bin.isin([4,5,6])].groupby("genotype")[["a","n"]].sum().reset_index()
t["fraction"]=t.a/t.n
t.to_csv(out/"linked.tsv",sep="\t",index=False,float_format="%.17g")
W=pd.read_table(ref/"windows.tsv.gz")
W=W[(W.chrom=="chr14")&W.mb.between(26,36)].copy()
W.loc[W.shared_site_reads<10,"dose"]=np.nan
p=W.groupby("mb").agg(libraries=("lib","size"),all_depth=("reads_all_sites","sum"),
                         all_alt=("alt_all_sites","sum"),shared_depth=("shared_site_reads","sum"),
                         measured=("dose","count"),b6=("dose",lambda x:(x==0).sum()),
                         non_b6=("dose",lambda x:(x>0).sum())).reset_index()
p.to_csv(out/"coverage.tsv",sep="\t",index=False,float_format="%.17g")
print(p)
