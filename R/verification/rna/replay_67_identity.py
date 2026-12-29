"""From research/R with Astra Python -B.
Replay identity_ll.py and retain its exact reference-window memberships.
Keep the released ratio input separate from recalculating ratios.
"""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
study=Path("../reviews/opus_audit/snp_blocks/verify")
root=Path("verification/rna/iterations/67_identity")
root.mkdir(exist_ok=False)
text=(study/"code/identity_ll.py").read_text()
text=text.replace('float_format="%.2f"','float_format="%.17g"').replace('T.to_csv(f"{R}/identity_ll.tsv"', 'T.to_csv(out/"identity_ll.tsv"')
text=text.replace('        contra = int','''        details=pd.DataFrame(dict(query=q,ref=r,state=s,ref_fraction=qbar,p=p,alt=a,reads=n,log_probability=binom.logpmf(a,n,p)))
        details["contradiction"]=(((s=="B6")&(qq.r>=.4))|((s!="B6")&(qq.r<.15))).where(qq.nn>=20,False)
        details["measured"]=qq.nn>=20
        observed.append(details.reset_index())
        contra = int''')
for version in ("published","recalculated"):
    out=root/version
    out.mkdir()
    if version=="published":
        source=study/"results"
    else:
        x=pd.read_table("verification/rna/iterations/67_genome/historical/genome_window_calls.tsv.gz")
        x.to_csv(out/"genome_window_calls.tsv.gz",sep="\t",index=False,float_format="%.4g")
        source=out
    sys.argv=["identity_ll.py",str(source)]
    env=dict(__name__="__main__",out=out,observed=[])
    exec(compile(text,"identity_ll.py","exec"),env)
    support=pd.concat(env["observed"])
    support.to_csv(out/"terms.tsv.gz",sep="\t",index=False,float_format="%.17g")
    # Compare restricted log likelihoods on all-reference intersections
    # and separately on the RNA reference intersection.
    ranked=[]
    for query,p in support.groupby("query"):
        for label,s in [("all",p),("RNA",p[p.ref.str.startswith("RNAseq")])]:
            for scope in ("common","available"):
                terms=s.pivot(index=["chrom","mb"],columns="ref",values="log_probability")
                if scope=="common": terms=terms.dropna()
                for r in terms.columns:
                    z=terms[r].dropna()
                    ranked.append((query,r,label,scope,len(z),z.sum(),z.mean()))
    pd.DataFrame(ranked,columns=["query","ref","panel","scope","windows","loglik","mean_ll"]).to_csv(
        out/"panels.tsv",sep="\t",index=False,float_format="%.17g")
    print(version,"reference-window terms",len(support),flush=True)
