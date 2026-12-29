"""From research/R with Astra Python -B. Inspect original intermediate
designs, omitted libraries and histogram membership on retained data.
"""
import numpy as np
import pandas as pd
from pathlib import Path
import sys
from scipy.optimize import nnls
study=Path("../reviews/opus_audit/snp_blocks")
out=Path("verification/rna/iterations/67_atac")
out.mkdir(exist_ok=False)
# First compare actual values as consumed by the old parser.
ratios=pd.read_table("../investigations/fragments/results/ATAC_ratios.tsv.gz")
keys=["numerator","denominator","method","metric"]
values=ratios.pivot(index=keys,columns="sample",values="value").reset_index()
values.to_csv(out/"values.tsv",index=False,sep="\t",float_format="%.17g")
script=(study/"verify/code/atac_structure.py").read_text()
script=script.replace('pd.read_csv("results/atac_sensitivity_recomputed.tsv.gz"', 'pd.read_csv(study/"verify/results/atac_sensitivity_recomputed.tsv.gz"')
script=script.replace("X = pd.read_csv",'''pp.to_csv(out/"pairs.tsv",sep="\\t",float_format="%.17g")
X = pd.read_csv''')
script=script.replace('        if abs(d)', '''        all_cases.append((*k,s,d,2*sd/np.sqrt(len(cc)),(v[s]-cc.mean())/d,abs(d)>2*sd/np.sqrt(len(cc))))
        if abs(d)''')
script=script.replace('R.to_csv("results/atac_loo_positions.tsv"','R.to_csv(out/"positions.tsv"')
env=dict(study=study,out=out,all_cases=[])
exec(compile(script,"atac_structure.py","exec"),env)
pd.DataFrame(env["all_cases"],columns=keys+["lib","delta","threshold","pos","selected"]).to_csv(
    out/"support.tsv",sep="\t",index=False,float_format="%.17g")

# Retain exactly the matrix and window positions consumed by nnls.
sys.argv=["mixture_atacmut1.py",str(study/"results/windows.tsv.gz"),str(out/"nnls.tsv")]
script=(study/"code/mixture_atacmut1.py").read_text()
script=script.replace("    w, res = nnls",'''    if target==full[0]:
        A.loc[ok,full].to_csv(out/"matrix.tsv",sep="\\t",float_format="%.17g")
        N[full].to_csv(out/"coverage.tsv",sep="\\t",float_format="%.17g")
    w, res = nnls''')
script=script.replace("    r2 =",'''    predicted[target]=X@w
    r2 =''')
env=dict(out=out,predicted={})
exec(compile(script,"mixture_atacmut1.py","exec"),env)
pd.DataFrame(env["predicted"]).to_csv(out/"predictions.tsv",sep="\t",index=False,float_format="%.17g")
# The fresh pileup sums are absent. Reuse the genome-wide verifier's
# independent four-digit input fields to check the ATAC code conditionally.
script=(study/"verify/code/atac_mixture.py").read_text()
body=script[script.index("libs ="):]
body=body[:body.index("    d = pd.read_csv")]+'''    g=source[source.lib==lib][["chrom","mb","a","nn","nq"]].copy()
'''+body[body.index('    g["r"] ='):]
body=body.replace('float_format="%.4g"','float_format="%.17g"')
source=pd.read_table(study/"verify/results/genome_window_calls.tsv.gz")
exec(compile(body,"atac_mixture.py","exec"),dict(source=source,np=np,pd=pd,out=str(out/"atac")))
