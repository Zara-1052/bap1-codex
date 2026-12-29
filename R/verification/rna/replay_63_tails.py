"""From research/R with Astra python -B after replay_63_null.py.
Capture original tail tests on all RING1B null records, on the 20
ATAC replicates receiving exact tests, and on all unthinned odds.
"""
from pathlib import Path
import pandas as pd
from scipy.stats import fisher_exact
src=Path("../reviews/opus_audit/genotype_sweep_chromatin/verify")
out=Path("verification/rna/iterations/63_null")
atac=pd.read_table(out/"atac_null.tsv")
flanks=atac.pivot(index="locus",columns="library",values="flankB")
samples=pd.read_table(out/"draws.tsv")
samples["b"]=flanks.ATAC_mut1.values[samples.locus]
samples["e"]=flanks[[f"ATAC_mut{i}" for i in range(2,7)]].sum(axis=1).values[samples.locus]
samples["odds"]=((samples.a+.5)/(samples.b+.5))/((samples.c+.5)/(samples.e+.5))
def upper(a,b,c,d):
    return fisher_exact([[a,b],[c,d]],alternative="greater").pvalue
samples["p_greater"]=[upper(r.a,r.b,r.c,r.e) if r.rep<20 else None for r in samples.itertuples()]
samples.to_csv(out/"thinned.tsv.gz",index=False,sep="\t",float_format="%.17g")
source=(src/"v_atac_null_analyze.py").read_text().replace('float_format="%.4g"','float_format="%.17g"')
import sys
sys.argv=["captured",str(out/"atac_null.tsv"),str(out/"atac_summary.tsv")]
exec(compile(source,"v_atac_null_analyze.py","exec"),{"__name__":"__main__"})
source=(src/"v_ring1b_null_analyze.py").read_text()
source=source.replace("/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin_verify/",str(out)+"/")
source=source.replace("    for lab, k in [",'''    subset=pd.DataFrame({"locus":a.index, "a":a,"b":b,"c":c,"e":e,"p":[fisher_exact([[a[i], b[i]], [c[i], e[i]]], alternative="greater")[1] for i in a.index]})
    subset["odds"]=((a+.5)/(b+.5))/((c+.5)/(e+.5))
    subset.to_csv("verification/rna/iterations/63_null/"+("i6.tsv" if len(B)==1 else "i6_i10.tsv"),sep="\\t",index=False,float_format="%.17g")
    for lab, k in [''')
exec(compile(source,"v_ring1b_null_analyze.py","exec"),{})
