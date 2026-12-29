"""Astra Python -B from research/R. Capture the 2026-12-19 sample and maxima."""
from pathlib import Path
import pandas as pd
s=Path("../reviews/opus_audit/coverage_matrix/seacr_class_test.py")
out=Path("verification/rna/iterations/65_adult/direct_bams")
out.mkdir(exist_ok=False)
code=s.read_text().replace("threads=2","threads=1")
assert "for p in sample:" in code
code=code.replace("for p in sample:","for i,p in enumerate(sample):")
code=code.replace("eq_all += int(a == round(mx))",
    "rows.append((sheet,sid,i,chrom,s,e,mx,a,sm))\n            eq_all += int(a == round(mx))")
assert "to_csv(" not in code and "open(" in code
rows=[]
ns=dict(__name__="coverage",rows=rows)
exec(compile(code,str(s),"exec"),ns)
ns["main"]()
d=pd.DataFrame(rows,columns=["sheet","sid","draw","chrom","start","end","mx","all","lt120"])
assert len(d)==1200
d.to_csv(out/"sample.tsv",sep="\t",index=False)
