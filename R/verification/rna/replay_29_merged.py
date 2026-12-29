"""Capture the original Bioframe review assignments in a fresh destination."""
import hashlib,os,sys,tempfile,runpy,shutil
from pathlib import Path
root=Path.cwd().parent
source=root/"reviews/merged_genes/check.py"
digest=hashlib.sha256(source.read_bytes()).hexdigest()
assert digest in (root/"logs/me1_merged_recheck.log").read_text()
os.environ.update(RESEARCH=str(root),WORK=os.environ.get("BAP1_WORK","/data2/codex/work"),
                  REPOS=os.environ.get("BAP1_REPOS","/data2/codex/repos"))
sys.path.insert(0,str(root/"code/core"))
scratch=Path(tempfile.mkdtemp(prefix="merged_",dir=os.environ["TMPDIR"]))
copy=scratch/"check.py"
shutil.copyfile(source,copy)
assert copy.read_bytes()==source.read_bytes()
out=Path(os.environ.get("MERGED_REPLAY","verification/rna/iterations/29_merged"))
out.mkdir(exist_ok=False,parents=True)
# check.py writes only beside its own __file__, now the isolated copy.
result=runpy.run_path(str(copy))
assert (scratch/"checked.tsv").read_bytes()==(source.parent/"checked.tsv").read_bytes()
for key,name in [("a","assignments"),("u","unions"),("z","reported"),("d","non_mito")]:
    x=result[key]
    x=x.drop(columns="cluster")
    x.to_csv(out/(name+".tsv.gz"),sep="\t",index=False,na_rep="NA")
    print(name,x.shape)
print("review source",digest,"four-row export byte identical")
