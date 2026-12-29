"""Isolated verification branches for H3K27me1 and individual count matching.

With BAP1_MARKER_REPLAY set to a private destination use BAP1_MARKER_STEP
grids, forecast and counts. The last stage uses the independent H2AK119ub
archives produced by replay_29ub.py. Originals remain inputs only.
"""
import os
import inspect
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, W

step = os.environ["BAP1_MARKER_STEP"]
root = Path(os.environ["BAP1_MARKER_REPLAY"])
out = root/step
out.mkdir(exist_ok=False,parents=True)
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts me1_sides gene_sets_masks "
    "me1_fingerprint me1_forecast me1_condition condition_counts")
f = scratch/"fragment_quant.py"
src = f.read_text()
assert src.count("DEST.mkdir(exist_ok=True)")==1
f.write_text(src.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
f = scratch/"gene_sets_masks.py"
f.write_text("\n".join(line for line in f.read_text().splitlines() if line.startswith("LOCI=")))
import common
reader = common.read


def read(path, **kwargs):
    if Path(path).name in ("side_ub_counts.tsv.gz","side_ub_depth.tsv"):
        path = Path(os.environ["BAP1_UB_REPLAY"])/Path(path).name
    return reader(path, **kwargs)


def write(table, path, **kwargs):
    dest = out / Path(path).name
    assert not dest.exists()
    table.to_csv(dest,sep="\t",index=False,na_rep="NA",**kwargs)
    print("Saved verification output",dest.name,table.shape,flush=True)


common.read = read
common.write = write
import fragment_quant as fq
import me1_fingerprint as native
import me1_forecast as forecast
import me1_condition as condition
import condition_counts as counts
import side_response
from branches import weigh
from coding_counts import roster
from anchors import LENGTHS
initial = fq.DEST


class Counts:
    def __truediv__(self, key):
        if (initial/key).is_file():
            return initial/key
        return Path(os.environ["BAP1_UB_REPLAY"])/"raw_counts"/key


fq.DEST = Counts()
fits = []


def capture(target, design):
    frame = inspect.currentframe().f_back
    a = frame.f_locals
    kw = {}
    if frame.f_code.co_name == "balance":
        kw = frame.f_back.f_locals["common"]
        site = a["selected"]
    elif frame.f_code.co_name == "solve":
        site = a["selected"]
        if step == "forecast":
            kw = dict(source=label,split=a["number"],match=a["tag"])
        else:
            kw = dict(source=label,split=a["number"],match=a["tag"],region="center")
    else:
        assert frame.f_code.co_name=="assign"
        site = a["d"][a["use"]]
        kw = dict(source=label,split=a["j"],match=frame.f_back.f_locals["spec"],region=a["r"])
    seq = len(fits)
    fits.append(dict(**kw,family=frame.f_code.co_name,index=seq,n=len(site),columns=",".join(design.columns)))
    hi, lo, diag = weigh(target,design)
    position = site.landmark.str.replace("ub_","",regex=False).astype(int)
    mat = np.column_stack([position,np.asarray(target).astype(int),hi,lo])
    mat.T.astype("<f8").tofile(out/f"{seq}.bin")
    return hi,lo,diag


if step == "grids":
    s = roster("me1")
    fragments = native.fragments(s)
    hashes = []
    for (key,chrom), v in fragments.items():
        for mode in ("all","map30"):
            cells = native.count50(v,mode,LENGTHS[chrom])
            sha = hashlib.sha256(cells.astype("<i4").tobytes()).hexdigest()
            hashes.append(dict(candidate=key,chrom=chrom,mode=mode,n=len(cells),sha256=sha))
    pd.DataFrame(hashes).to_csv(out/"counts.tsv",index=False,sep="\t")
    print("Checked",sum(x["n"] for x in hashes),"bins")
elif step=="forecast":
    forecast.weigh = capture
    condition.weigh = capture
    for label in ("me1","normal"):
        forecast.analyze(label)
        condition.run(label)
elif step=="counts":
    condition.weigh = capture
    side_response.weigh = capture
    for label in ("ac","dual","triple"):
        counts.run(label)
else:
    raise ValueError(step)
if fits:
    pd.DataFrame(fits).to_csv(out/"fits.tsv",sep="\t",index=False)
    print("Recorded fits",len(fits),"assignments",sum(x["n"] for x in fits))

