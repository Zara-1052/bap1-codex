"""Astra python -B verification/rna/replay_94c_verifier.py from research/R.
Re-extract the verifier's two independent workbook subsets and the remaining tables."""
from pathlib import Path
import os,pandas as pd
root=Path.cwd()
base=root.parent/"reviews/opus_audit/chipseeker/verify"
out=root/"verification/rna/iterations/chipseeker"/os.environ.get("VERIFIER_REPLAY","verifier")
out.mkdir(exist_ok=False,parents=True)
(out/"results").mkdir()
f=base/"code/extract_workbooks.py"
code=f.read_text().replace("/data2/codex/work/scratch/opus_audit/chipseeker_verify",str(out))
assert "scratch/opus" not in code
exec(compile(code,str(f),"exec"),dict(__name__="verification"))
for label in ["adult_H2AK119ub","adult_ATAC"]:
    data=pd.read_parquet(out/"inputs"/(label+".parquet"))
    data.to_csv(out/"inputs"/(label+".tsv.gz"),index=False,sep="\t")
