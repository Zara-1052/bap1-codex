"""Verify the initial Parmar label rejection using the logged source digest."""
import ast
import hashlib
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd

R=Path.cwd().parent
META=Path("/data2/codex/work/retained/polycomb/parmar")
source=R/"investigations/acquisition/normal_h3k4.py"
current=source.read_text()
prior=current.replace("name+('.bed' if stage=='P12' else '.bw')","at['modification']").replace("run_label=r.get('alias'),","")
digest=hashlib.sha256(prior.encode()).hexdigest()
assert digest in (R/"logs/acq_normal_roster.log").read_text()
copy=Path("verification/external/iterations/45ad_first_alias")
copy.mkdir(exist_ok=True)
(copy/"normal_h3k4.py").write_text(prior)
print("Original program",digest)
def read(path):
    return pd.read_csv(path,sep="\t")
def execute(code):
    tree=ast.parse(code)
    tree.body=[f for f in tree.body if isinstance(f,ast.FunctionDef) and f.name=="panel"]
    exec(compile(tree,str(copy/"normal_h3k4.py"),"exec"),globals())
    return panel("H3K4me3")
try:
    execute(prior)
except AssertionError as exc:
    frame=exc.__traceback__
    while frame.tb_next:
        frame=frame.tb_next
    assert frame.tb_lineno==40
    run=frame.tb_frame.f_locals
    print("Alias mismatch",run["run"],run["r"].get("alias"),run["at"]["modification"])
else:
    raise ValueError("Expected historical assertion")
corrected=execute(current)
assert len(corrected)==4
