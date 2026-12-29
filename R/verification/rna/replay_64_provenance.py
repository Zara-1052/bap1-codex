"""Astra Python -B from research/R. Recreate BED and annotation checks in isolation."""
from pathlib import Path
import gzip
import os
import shutil
import subprocess
import pandas as pd

study = Path("../reviews/opus_audit/atac_counts")
source = study / "code"
dest = Path("verification/rna/iterations/64_provenance")
scratch = Path(os.environ["TMPDIR"])/"provenance_64"
dest.mkdir(exist_ok=False)
scratch.mkdir(exist_ok=False)
# Sources write relative to their old file locations and to a
# common working directory. Intercept both before running them.
def fixed(name):
    code = (source/name).read_text()
    code = code.replace("Path(__file__).resolve().parents[1] / 'results'","destination")
    code = code.replace("Path('/data2/codex/work/scratch/opus_audit/atac_counts/provenance')","work")
    assert "__file__" not in code and "/data2/codex/work/scratch/" not in code
    return code.replace("sort -k","sort --parallel=1 -k")

def launch(code,name):
    ns = dict(__name__="__main__",destination=dest,work=scratch)
    exec(compile(code,name,"exec"),ns)
    return ns

code = fixed("provenance.py")
code = code.replace("    cons = []","    merged.to_csv(destination/'extent.tsv.gz',sep='\\t',index=False)\n    cons = []")
launch(code,"provenance.py")
code = fixed("consensus_rules.py")
marker = "for nm, d in cands.items():"
capture = """for i, trial in enumerate(cands.values()):
    trial.to_csv(destination/f"candidate_{i}.tsv.gz",index=False,header=False,sep="\\t")
"""
assert marker in code
ns = launch(code.replace(marker,capture+marker),"consensus_rules.py")
for f in ("ctrl2_rebuilt_subtracted.bed","diffbind_like_minOverlap2.bed",
          "methods_ctrl_all.bed","methods_ctrl_no_ctrl2.bed","methods_mut_all.bed"):
    with open(scratch/f,"rb") as raw, gzip.open(dest/(f+".gz"),"wb") as compressed:
        shutil.copyfileobj(raw,compressed)
# Check the laboratory rule with a new independent bedtools sweep.
s = (study/"verify/code/v20_consensus_rule.sh").read_text()
s = s.replace("/data2/codex/work/scratch/opus_audit/atac_counts_verify/rule",str(scratch/"rule"))
assert "/data2/codex/work/scratch/" not in s
s = s.replace("sort -","sort --parallel=1 -")
subprocess.run(["bash","-c",s],check=True)
for f in ("ctrl.bed","mut.bed","union.bed","dropped.txt"):
    with open(scratch/"rule"/f,"rb") as raw, gzip.open(dest/(f+".gz"),"wb") as compressed:
        shutil.copyfileobj(raw,compressed)
code = fixed("annotation_s6d.py")
marker = "    t = pd.crosstab(d.grp, d.cls)"
capture = """    if run.startswith("fullpeak"):
        cols = ["Peak_Chr","Peak_Start","Peak_End","annotation","cls","grp"]
        d[cols].to_csv(destination/"fullpeak.tsv.gz",index=False,sep="\\t")
    else:
        cols = ["seqnames","start","end","annotation","cls","grp"]
        d[cols].to_csv(destination/"summit.tsv.gz",index=False,sep="\\t")
"""
assert marker in code
launch(code.replace(marker,capture+marker),"annotation_s6d.py")
print("Full annotation rows and BED memberships recovered.")
