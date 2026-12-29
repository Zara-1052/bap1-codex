"""Verification-only record of the source six-pair assignment in each rotation.

With TMPDIR private and BAP1_SIX_REPLAY a new scratch path, use astra Python
from research/R. Captures only numerical inputs and outputs of the historical
logistic solver. The main calculation uses 29k18, never these restored weights.
"""
import inspect
import os
from pathlib import Path

import numpy as np
import pandas as pd
from replay_29_panels import retained_panels

retained_panels("genes_link external_response joint events k36_six")
import k36_six as six
from branches import weigh as fit

out = Path(os.environ["BAP1_SIX_REPLAY"])
out.mkdir(parents=True, exist_ok=False)
records = []


def capture(target, design):
    frame = inspect.currentframe().f_back
    local = frame.f_locals
    if frame.f_code is six.mkweights.__code__:
        ids = local["sub"].landmark
        scope = frame.f_back.f_locals["scope"]
        label = local["label"]
    else:
        assert frame.f_code is six.evaluate.__code__
        ids = local["q"].landmark
        scope = local["scope"]
        label = dict(selection=local["label"], mark="joint_" + local["rule"], step=0)
    source = local["d"].landmark
    positions = np.flatnonzero(source.isin(ids))
    assert list(source.iloc[positions]) == list(ids)
    i = len(records)
    record = dict(index=i, scope=scope, rows=len(positions), **label)
    records.append(record)
    try:
        result = fit(target, design)
    except (six.PerfectSeparationWarning, six.BalanceFailure) as error:
        record["reason"] = str(error)
        result = (np.zeros(len(ids)), np.zeros(len(ids)))
        raise
    finally:
        x = np.column_stack((positions + 1, target, result[0], result[1]))
        x.T.astype("<f8").tofile(out / f"{i}.bin")
    return result


six.weigh = capture
six.main()
pd.DataFrame(records).to_csv(out / "comparisons.tsv", index=False, sep="\t", na_rep="NA")
print("captured", len(records), "comparisons,", sum(r["rows"] for r in records), "selected sites")
