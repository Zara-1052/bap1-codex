"""Astra Python -B from research/R. Capture the two original coverage-matrix verifier tests."""
from pathlib import Path
import pandas as pd
src=Path("../reviews/opus_audit/coverage_matrix/verify")
out=Path("verification/rna/iterations/65_adult/verify_bams")
out.mkdir(exist_ok=False)
for case in ("seacr_class_verify","seacr_3col_boundaries"):
    file=src/(case+".py")
    code=file.read_text().replace("threads=2","threads=1")
    captured=[]
    if case=="seacr_class_verify":
        code=code.replace("for p in sample:","for i,p in enumerate(sample):")
        line="tally[k][\"pos\"] += int(ib > ia and cov[ia:ib].min() == cov.max())"
        assert line in code
        code=code.replace(line,line+"""
                ix=np.flatnonzero(cov==cov.max())
                captured.append(dict(sheet=sheet,sid=sid,draw=i,chrom=chrom,start=s,end=e,variant=k,
                    auc=auc,mx=mx,rs=ra,re=rb,pairs=len(frs),height=cov.max(),area=cov.sum(),
                    complete=(ib>ia and cov[ia:ib].min()==cov.max()),
                    endpoints=(s+ix[0]==ra and s+ix[-1]+1==rb),
                    any_max=(ib>ia and cov[ia:ib].max()==cov.max()),
                    first=s+ix[0],last=s+ix[-1]+1))""")
    else:
        code=code.replace("for c, s, e in sample:","for i,(c,s,e) in enumerate(sample):")
        assert "hits[k] += int(ok)" in code
        code=code.replace("hits[k] += int(ok)","""hits[k] += int(ok)
                captured.append(dict(library=lib,draw=i,chrom=c,start=s,end=e,variant=k,
                    pairs=len(f),left_out=cov_at(f,s-1),left_in=cov_at(f,s),
                    right_in=cov_at(f,e-1),right_out=cov_at(f,e),boundary=ok))""")
    ns=dict(__name__="reference",captured=captured)
    assert "to_csv" not in code and "__file__" not in code
    exec(compile(code,str(file),"exec"),ns)
    ns["main"]()
    d=pd.DataFrame(captured)
    d.to_csv(out/(case+".tsv.gz"),sep="\t",index=False)
    print("Saved",case,len(d))
