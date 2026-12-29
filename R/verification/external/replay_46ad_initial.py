"""Verify the earlier coordinate type failure from the exact logged source."""
import ast
import hashlib
from pathlib import Path
import bioframe as bf
import pandas as pd
import numpy as np

R=Path.cwd().parent
UB=Path("/data2/codex/repos/mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
RING=next(Path("/data2/rs_256/workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep").glob("*diffbind_results_ap.txt"))
AC=Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed")
AUTO=[f"chr{j}" for j in range(1,20)]
COLUMNS=["chrom","start","end"]
GROUPS=["both_active","both_other","ub_active","ub_other"]
def bed(path):
    return pd.read_csv(path,sep="\t",header=None,usecols=[0,1,2],names=COLUMNS)
LOCATIONS=[bed(Path("/data2/codex/repos/mariner_hi-c")/name) for name in
           ["tads/cre_artifact_blacklist.bed","abc/reference/mm10_merged_blacklist.bed"]]
current=(R/"reviews/ring_dna/direct.py").read_text()
early=current.replace("    assert u.Summit_Start.notna().all() and u.Summit_Start.mod(1).eq(0).all()\n","")
early=early.replace("u.Summit_Start.astype(int)+199","u.Summit_Start+199")
checksum=hashlib.sha256(early.encode()).hexdigest()
assert checksum in (R/"logs/ring_tabix_check.log").read_text()
dest=Path("verification/external/iterations/ring_source/direct.py")
dest.write_text(early)
print(checksum)
def functions(src):
    tree=ast.parse(src)
    tree.body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ("peaks","clear","eligible")]
    exec(compile(tree,str(dest),"exec"),globals())
functions(early)
try:
    eligible()
    raise AssertionError("The earlier run no longer stops")
except TypeError as exc:
    assert "Invalid column dtypes" in str(exc)
    print(exc)
functions(current)
data=eligible()
print(data.groupby("group").size())
data.to_csv(dest.with_name("candidates.tsv"),sep="\t",index=False)
