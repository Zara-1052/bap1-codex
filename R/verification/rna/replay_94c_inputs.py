"""Astra python -B verification/rna/replay_94c_inputs.py from research/R.
Capture every worksheet, every source row and the two historical
failure points. Rebuild the exact regions TSV sent to ChIPseeker.
"""
from pathlib import Path
import os,sys
import pandas as pd
import numpy as np
root=Path.cwd()
base=root.parent/"reviews/opus_audit/chipseeker"
scripts=base/"code"
sys.path.insert(0,str(scripts))
import extract
out=root/"verification/rna/iterations/chipseeker"/os.environ.get("ANNOTATION_REPLAY","review")
out.mkdir(exist_ok=False,parents=True)
(out/"results").mkdir()
(out/"sheets").mkdir()
read=extract.read_sheet
names=iter(extract.WORKBOOKS)
current=None
def capture(sheet):
    global current
    if sheet.title=="Output":current=next(names)
    result=read(sheet)
    if sheet.title!="Output":
        result.dropna(how="all").to_parquet(out/"sheets"/(current+"_"+sheet.title+".parquet"),index=False)
    return result
extract.read_sheet=capture
main=extract.main(out/"inputs")
main.to_csv(out/"results/inputs_inventory.tsv",sep="\t",index=False)
def redirected(stem):
    code=(scripts/(stem+".py")).read_text()
    code=code.replace("/data2/codex/work/scratch/opus_audit/chipseeker",str(out))
    code=code.replace('Path(__file__).resolve().parents[1] / "results"','destination / "results"')
    assert "__file__" not in code and "scratch/opus" not in code
    return code
def run(stem,code):
    exec(compile(code,stem+".py","exec"),dict(__name__="replay",destination=out))
qc=redirected("summit_qc")
try:
    run("summit_qc",qc.replace("win_width","width"))
    raise RuntimeError("Original duplicate-column stop absent")
except TypeError as err:
    print("Reproduced first QC stop",repr(err),flush=True)
run("summit_qc",qc)
regions=redirected("make_regions")
test=regions.replace("assert (r.end >= r.start).all()","assert (r.start >= 1).all() and (r.end >= r.start).all()")
try:
    run("make_regions",test)
    raise RuntimeError("Initial invalid-start stop absent")
except AssertionError as err:
    print("Reproduced invalid-start assertion",repr(err),flush=True)
run("make_regions",regions)
print("Built",out,flush=True)
