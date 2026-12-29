"""Restore every originally selected arm before six-pair averaging.

Run from research/R with astra Python and a fresh BAP1_TIMING_REPLAY
directory under private TMPDIR. The write function in the isolated
source copy cannot modify the original study.
"""
import inspect
from pathlib import Path
import os

from replay_29_panels import retained_panels
import numpy as np
import pandas as pd

out = Path(os.environ["BAP1_TIMING_REPLAY"])
out.mkdir(parents=True, exist_ok=False)
retained_panels("genes_link external_response joint events k36_six age_scores")
import age_scores
from branches import weigh as fit

records = []


def capture(y, design):
    frame = inspect.currentframe().f_back.f_locals
    site = frame["x"]
    q = frame["y"]
    selected = np.flatnonzero(frame["keep"])
    assert list(q.landmark) == list(site.landmark.iloc[selected])
    meta = frame["key"]
    hi, lo, checked = fit(y, design)
    fields = ",".join(design.columns)
    key = len(records)
    records.append(dict(index=key, n=len(q), columns=fields, **meta))
    if meta["split"] == 0 and meta["rule"] == "base":
        site[["landmark", "chrom", "center", "rna_held", "rna_baseline"]].to_csv(
            out / (meta["population"] + ".tsv"), index=False, sep="\t", na_rep="NA")
    a = np.column_stack((selected + 1, y, hi, lo))
    a.T.astype("<f8").tofile(out / f"{key}.bin")
    return hi, lo, checked


age_scores.weigh = capture
age_scores.main()
pd.DataFrame(records).to_csv(out / "designs.tsv", sep="\t", index=False)
print(len(records), "rotations and", sum(r["n"] for r in records), "selected sites")
