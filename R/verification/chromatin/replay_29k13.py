"""Recover memberships and numerical inputs omitted from the 29k13–16 releases.

Run with astra Python, then check_29k13_16.R with the same new BAP1_K36_REPLAY
location in the private working directory. Only verification consumes the traces.
"""
import inspect
import os
from pathlib import Path

from replay_29_panels import retained_panels, P, scratch
import pandas as pd
import numpy as np

out = Path(os.environ["BAP1_K36_REPLAY"])
out.mkdir(parents=True, exist_ok=False)
retained_panels("count_validation")
for name in ["k36split", "count_validation"]:
    early = (P / "logs" / (name + "_training.py.txt")).read_text()
    latest = (scratch / (name + ".py")).read_text()
    assert latest.replace("except (PerfectSeparationWarning,BalanceFailure)",
                          "except PerfectSeparationWarning") == early
    # Run the archived training release as well as the final release used
    # on held-out chromosomes. The sole change catches an additional error.
    (scratch / ("initial_" + name + ".py")).write_text(early)

import k36split as split
import count_validation as scale
import initial_k36split as initial_split
import initial_count_validation as initial_scale
from branches import weigh as fit

records = []


def capture(target, design):
    frame = inspect.currentframe().f_back.f_locals
    run = frame.get("ix", -1)
    score = frame.get("score", frame["mark"])
    context = frame["q"]
    positions = source.index[source.landmark.isin(context.landmark)]
    assert list(source.loc[positions, "landmark"]) == list(context.landmark)
    index = len(records)
    record = dict(index=index, scope=scope, run=run, score=score, mode=frame["mode"],
                  fields=",".join(design.columns), n=len(positions))
    records.append(record)
    values = design.to_numpy(dtype=float)
    moments = np.vstack((values.mean(axis=0), (values**2).mean(axis=0),
                          (values * np.linspace(0, 1, len(values))[:, None]).mean(axis=0)))
    try:
        result = fit(target, design)
    except (split.PerfectSeparationWarning, split.BalanceFailure) as error:
        record["reason"] = str(error)
        result = (np.zeros(len(positions)), np.zeros(len(positions)))
        raise
    finally:
        rows = np.column_stack((positions + 1, target, result[0], result[1]))
        with (out / f"{index}.bin").open("wb") as stream:
            rows.T.astype("<f8").tofile(stream)
            moments.astype("<f8").tofile(stream)
    return result


for scope in ("training", "holdout", "all"):
    source = split.test_frame(scope)
    source[["landmark"]].to_csv(out / (scope + ".tsv"), index=False)
    a = initial_split if scope == "training" else split
    b = initial_scale if scope == "training" else scale
    a.weigh = b.weigh = capture
    m = {k: a.k36matrix(source, k) for k in a.SPLIT_MARKS}
    rna = a.rnamatrix(source)
    for mark, other in [a.SPLIT_MARKS, a.SPLIT_MARKS[::-1]]:
        a.weights_for(source, mark, m[mark], m[other], rna, ["loc", "expression", "region"])
        print("verified inputs", scope, mark, len(records), flush=True)
    b.training_scale(scope)
pd.DataFrame(records).to_csv(out / "comparisons.tsv", index=False, sep="\t", na_rep="NA")
print("captured", len(records), "comparisons with", sum(r["n"] for r in records), "selected sites")
