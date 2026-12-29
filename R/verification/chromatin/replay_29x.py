"""Earlier and refined four-arm fits. Supply a fresh BAP1_CROSS_REPLAY.
Only original read-only sources and fixed measurements enter these
optimizer checks. R reconstructs cohorts and weights independently.
"""
from replay_29_panels import retained_panels,W,P,stage
from pathlib import Path
import os,traceback,inspect,importlib
import pandas as pd
import numpy as np
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
out=Path(os.environ["BAP1_CROSS_REPLAY"])
out.mkdir(exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts gene_sets_masks mask_intervals "
    "cross_design cross_groups cross_outcomes flat_groups")
def replace(module,old,new):
    path=scratch/(module+".py")
    body=path.read_text()
    assert body.count(old)==1
    path.write_text(body.replace(old,new))
replace("fragment_quant","DEST.mkdir(exist_ok=True)","assert DEST.is_dir()")
replace("mask_intervals","from mask_compare import STORE, verify_indices",
        "import os\nSTORE=Path(os.environ['PCWORK'])/'mask_pairs'")
path=scratch/"gene_sets_masks.py"
path.write_text("\n".join(s for s in path.read_text().splitlines() if s.startswith("LOCI=")))
folder=out
import common
read_os=common.read
def write(table,path,**kwargs):
    name=folder/Path(path).name
    assert not name.is_file()
    table.to_csv(name,index=False,sep="\t",na_rep="NA",**kwargs)
    print("isolated",name.name,table.shape,flush=True)
def read(path,**kwargs):
    name=folder/Path(path).name
    if name.is_file(): path=name
    return read_os(path,**kwargs)
common.read=read
common.write=write

def capture(y,g,*args,**kwargs):
    ctx=inspect.currentframe().f_back.f_locals
    stamp=ctx["identity"] if "identity" in ctx else ctx["context"]
    row=dict(index=len(records),**stamp)
    records.append(row)
    stem=folder/str(row["index"])
    y.index.to_numpy().astype("<i4").tofile(stem.with_suffix(".position"))
    np.asarray(g,dtype="i1").tofile(stem.with_suffix(".group"))
    fitted=design.balance(y,g,*args,**kwargs)
    fitted.weights.sum(1).astype("<f8").tofile(stem.with_suffix(".weight"))
    return fitted

import cross_design as design
import cross_groups as groups
import flat_groups as flat
import cross_outcomes as outcomes
for label in ("refined","flat","first"):
    folder=out/label
    folder.mkdir()
    records=[]
    if label=="first":
        stage("cross_design cross_groups cross_outcomes",P/"earlier/cross_first")
        for mod in (design,groups,outcomes): importlib.reload(mod)
    if label=="flat":
        flat.balance=capture
        for name in ["all",*map(str,range(8))]:
            flat.run(name)
    else:
        groups.balance=capture
        for panel in (groups.LABELS if label=="refined" else ["primary"]):
            groups.one(panel)
    pd.DataFrame(records).to_csv(folder/"weights.tsv",index=False,sep="\t")
    if label=="first":
        try:
            outcomes.run("primary")
        except AssertionError:
            traceback.print_exc()
            print("Earlier unreset-index failure reproduced.",flush=True)
        else:
            raise ValueError("Original failure missing")

