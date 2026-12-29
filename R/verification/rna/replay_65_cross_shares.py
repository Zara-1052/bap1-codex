"""Recover the two original denominator calculations from isolated count files."""
from pathlib import Path
import os,sys
study=Path("../reviews/opus_audit/crossmark_diffbind")
base=Path("verification/rna/iterations/65_cross")
os.environ["MPLCONFIGDIR"]=str(Path(os.environ["TMPDIR"])/"histone65_mpl")
audit=base/"audit"
review=base/"review"
assert not (audit/"results/class_shares.tsv").exists() and not (review/"class_shares_verify.tsv").exists()
s=study/"code/class_shares.py"
code=s.read_text().replace("HERE = Path(__file__).resolve().parents[1]","HERE = destination")
code=code.replace('SCR = Path("/data2/codex/work/scratch/opus_audit/crossmark_diffbind")','SCR = destination/"scratch"')
assert "__file__" not in code and "/data2/codex/work/scratch/" not in code
ns=dict(destination=audit,__name__="audit")
exec(compile(code,str(s),"exec"),ns)
ns["main"]()
s=study/"verify/code/shares.py"
sys.argv=[str(s),str(review),str(review)]
exec(compile(s.read_text(),str(s),"exec"),dict(__name__="__main__"))
