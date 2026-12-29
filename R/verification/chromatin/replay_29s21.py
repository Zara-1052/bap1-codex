"""Verify every reselected summit or orientation, including unreported assignments."""
import os
from pathlib import Path
import numpy as np
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_SIDE_LABELS"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response label_controls")
f = scratch / "fragment_quant.py"
source = f.read_text()
assert source.count("DEST.mkdir(exist_ok=True)") == 1
f.write_text(source.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
import label_controls as lc

h36, h27 = lc.panels()
d = lc.age.broader()
m = lc.k36matrix(d,"k36me2",add4=True).reshape(len(d),12)
x, raw, marks = lc.side.prepare(lc.matched("primary"))
for tag, (labels, coefficients) in dict(K36=h36, **h27).items():
    labels.to_csv(out / f"{tag}.tsv", sep="\t", index=False)
    coefficients.T.astype("<f8").tofile(out / f"{tag}.bin")
for scale in ["plot", "map30"]:
    panels = lc.central_signals(d,scale)
    for stage, values in panels.items():
        values.T.astype("<f8").tofile(out/f"{scale}_{stage}.bin")
for band in ["center", *lc.side.REGIONS]:
    if band == "center":
        rows = d
        iterator = lc.center_weights(d,m,h36[1])
    else:
        rows = x
        iterator = lc.side_weights(x,band,marks[band],h36[1])
    rows[["landmark","chrom","center"]].to_csv(out / f"{band}.tsv",sep="\t",index=False)
    count = 0
    with (out / f"{band}.bin").open("wb") as f:
        for i, weights, details in iterator:
            selected = np.flatnonzero(weights.sum(axis=1) > 0)
            assert len(selected) == details["selected"]
            count += len(selected)
            np.column_stack((selected+1,weights[selected])).T.astype("<f8").tofile(f)
    print("Replayed",band,count,flush=True)

